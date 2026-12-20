// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): Init, Run,
// accessors, LoadRoutes.
  // Loads the initial routes (local ids); customers missing from them are
  // inserted greedily. Returns false if that fails.
  bool Init(const std::vector<std::vector<int>>& initial) {
    std::vector<std::vector<int>> pinned;  // [dot14] locked visits first
    if (locks_) {
      pinned = initial;
      PinRoutes(&pinned);
    }
    std::vector<std::vector<int>> pa_routes;  // [dot20 pdalt]
    if (pa_any_) [[unlikely]] {
      pa_routes = initial;
      PaFilterRoutes(&pa_routes);
    }
    const auto& routes = locks_ ? pinned : pa_any_ ? pa_routes : initial;
    // [patch] With a limit on the routes the greedy completion may fail for
    // some insertion orders: retry a few times. [dot12] Same with breaks (a
    // blink can skip the only feasible insertion of a visit; with gaps too).
    const int attempts =
        ext_ || brk_ || d_.has_mtw || res_on_ ? 20 : 1;  // [dot12] mtw [d22b]
    bool ok = false;
    // [dot16] Pairs with an interbreak rule: if every attempt fails, a second
    // round checks the rule for each pair insertion (PairRouteOk).
    const int rounds = brk_ && d_.has_pd ? 2 : 1;
    for (int round = 0; round < rounds && !ok; ++round) {
      bd_pair_ = round == 1;
      for (int attempt = 0; attempt < attempts && !ok; ++attempt) {
        // [patch inc] Every other attempt inserts the visits grouped by type,
        // most constrained types first (see SortRemoved).
        type_order_ = inc_ && attempt % 2 == 1;
        ok = LoadRoutes(routes) &&  // [d22b] prefer routes that fit
             (!res_on_ || attempt + 1 == attempts || ResInit());
      }
    }
    type_order_ = false;
    bd_pair_ = false;
    if (!ok && !d_.grp.empty()) {  // [dot17] optional groups that cannot fit
      grp_init_drop_ = true;       // whole (e.g. windows): left out at first
      ok = LoadRoutes(routes);
      grp_init_drop_ = false;
    }
    if (!ok || (locks_ && !LocksKept())) return false;
    touched_.clear();
    std::fill(is_touched_.begin(), is_touched_.end(), 0);
    cost_ = 0;
    for (int v = 0; v < d_.num_vehicles; ++v) {
      RebuildArcs(v);
      UpdatePositions(v);
      rcost_[v] = RouteCost(v);
      if (tc_) rcost_[v] += ExactTimeCost(v);  // [patch soft] [dot12]
      cost_ += rcost_[v];
    }
    // [patch] Optional visits left out.
    unserved_.clear();
    pen_ = 0;
    std::fill(unserved_flag_.begin(), unserved_flag_.end(), 0);
    for (int c = 1; c <= d_.m; ++c) {
      if (route_of_[c] >= 0) continue;
      if (pa_any_ && PaDormant(c)) [[unlikely]] continue;  // [dot20 pdalt]
      if (rl_on_ && d_.rl.Is(c)) [[unlikely]] continue;  // [d22c]
      if (d_.penalty[c] < 0) return false;
      unserved_flag_[c] = 1;
      unserved_.push_back(c);
      pen_ += d_.penalty[c];
    }
    if (dj_any_ && !DjInitPen()) return false;  // [dot20]
    cost_ += pen_;
    span_ = SpanCost();  // [patch bal]
    cost_ += span_;
    RebuildActive();
    if (res_on_ && !ResStart()) return false;  // [d22b]
    best_cost_ = cost_;
    best_seq_ = seq_;
    return true;
  }

  // [dot13] `poll` (may be empty) is called every 256 iterations with the
  // best cost and the number of iterations; the search stops when it returns
  // false (progress reports, cancellation, solution limit: see RunFastIls).
  void Run(absl::Duration time_limit,
           const std::function<bool(int64_t, int64_t)>& poll) {
    const absl::Time start = absl::Now();
    double temperature = cfg_.t0;
    const double ratio = cfg_.tf / cfg_.t0;
    while (true) {
      if ((iterations_ & 255) == 0) {
        const absl::Time now = absl::Now();
        const double progress = absl::FDivDuration(now - start, time_limit);
        if (progress >= 1.0) break;
        temperature = cfg_.t0 * std::pow(ratio, progress);
        if (poll && !poll(best_cost_, iterations_)) break;
      }
      ++iterations_;
      const uint64_t tA = Tsc();
      bak_used_ = used_;
      Ruin();
      if (dj_any_) [[unlikely]] DjAfterRuin();  // [dot20]
      if (pa_any_) [[unlikely]] PaCommit();  // [dot20 pdalt] new log
      const uint64_t tB = Tsc();
      prof_removed_ += removed_.size();
      bool accept = false;
      int64_t new_cost = cost_;
      int64_t new_span = span_;
      bool recreated = Recreate();
      if (recreated && res_on_ && !ResOk()) recreated = false;  // [d22b]
      const uint64_t tC = Tsc();
      prof_ruin_ += tB - tA;
      prof_recreate_ += tC - tB;
      if (recreated) {
        for (const int v : touched_) {
          rcost_[v] = ArcRouteCost(v);
          if (tc_) rcost_[v] += ExactTimeCost(v);  // [patch soft] exact
          new_cost += rcost_[v] - bak_cost_[v];
        }
        if (ext_) new_cost += PenaltyDelta();
        if (res_on_) new_cost += res_pen_delta_;  // [d22b] repair search
        if (gs_) {
          // [patch bal] Exact global span of the new routes.
          new_span = SpanCost();
          new_cost += new_span - span_;
        }
        const double threshold =
            static_cast<double>(cost_) - temperature * std::log(Uniform());
        accept = static_cast<double>(new_cost) < threshold;
      }
      if (accept) {
        if (res_on_) ResCommit();  // [d22b]
        if (ext_) CommitUnserved();
        cost_ = new_cost;
        span_ = new_span;
        bool changed = !opened_.empty();
        for (const int v : touched_) {
          UpdatePositions(v);
          changed |= seq_[v].empty();
        }
        if (changed) RebuildActive();
        if (cost_ < best_cost_) {
          best_cost_ = cost_;
          best_seq_ = seq_;
        }
      } else {
        if (res_on_) ResUndo();  // [d22b]
        Revert();
        used_ = bak_used_;
        if (!opened_.empty()) {
          opened_.clear();
          std::fill(empty_idx_.begin(), empty_idx_.end(), 0);
        }
      }
      for (const int v : touched_) is_touched_[v] = 0;
      touched_.clear();
      prof_rest_ += Tsc() - tC;
      prof_accept_ += accept;
      DCHECK((iterations_ & 4095) != 0 || FullCost() == cost_);
    }
    if (std::getenv("ORT_ILS_FAST_PROFILE") != nullptr) {
      const double it = std::max<int64_t>(iterations_, 1);
      fprintf(stderr,
              "fastils iters %lld cyc/iter ruin %.0f recreate %.0f rest %.0f "
              "removed %.2f touched %.2f accept %.3f evals %.1f sort %.0f scan %.0f ins %.0f\n",
              static_cast<long long>(iterations_), prof_ruin_ / it,
              prof_recreate_ / it, prof_rest_ / it, prof_removed_ / it,
              prof_touched_ / it, prof_accept_ / it, prof_evals_ / it,
              prof_sort_ / it, prof_scan_ / it, prof_ins_ / it);
    }
  }

  int64_t best_cost() const { return best_cost_; }
  int64_t iterations() const { return iterations_; }
  const std::vector<std::vector<int>>& best_routes() const { return best_seq_; }

 private:
  // Loads `routes` and inserts the missing customers greedily (Init).
  bool LoadRoutes(const std::vector<std::vector<int>>& routes) {
    if (pa_any_) [[unlikely]] PaLoadBegin();  // [dot20 pdalt]
    std::fill(route_of_.begin(), route_of_.end(), -1);
    std::fill(load_.begin(), load_.end(), 0);
    touched_.clear();
    std::fill(is_touched_.begin(), is_touched_.end(), 0);
    for (int v = 0; v < d_.num_vehicles; ++v) {
      seq_[v] = routes[v];
      if (pd_) {
        // [patch pd] A pair not on one route with its pickup first is left
        // out (inserted again by the recreate).
        std::vector<int>& s = seq_[v];
        const int len = s.size();
        for (int i = 0; i < len; ++i) pos_[s[i]] = i;
        int out = 0;
        for (int i = 0; i < len; ++i) {
          const int c = s[i];
          const int sib = d_.sibling[c];
          if (sib != 0) {
            const bool sib_here = pos_[sib] >= 0 && pos_[sib] < len &&
                                  s[pos_[sib]] == sib;
            const bool pickup_first =
                d_.pd_role[c] == 1 ? pos_[sib] > i : pos_[sib] < i;
            if (!sib_here || !pickup_first) continue;
          }
          s[out++] = c;
        }
        s.resize(out);
      }
      if (pol_ && d_.policy[v] != 0) {
        // [patch lifo] A pair whose delivery is not on top of the stack (LIFO)
        // / at the front of the queue (FIFO) of the open pickups kept so far
        // is left out (inserted again by the recreate); dropping it keeps
        // the earlier decisions valid.
        std::vector<int>& s = seq_[v];
        const bool lifo = d_.policy[v] == 1;
        std::vector<int>& open = pol_stk_;
        open.clear();
        size_t head = 0;
        for (const int c : s) {
          if (d_.pd_role[c] == 1) {
            open.push_back(c);
          } else if (d_.pd_role[c] == 2) {
            const int p = d_.sibling[c];
            bool ok;
            if (lifo) {
              while (!open.empty() && pol_drop_[open.back()]) open.pop_back();
              ok = !open.empty() && open.back() == p;
              if (ok) open.pop_back();
            } else {
              while (head < open.size() && pol_drop_[open[head]]) ++head;
              ok = head < open.size() && open[head] == p;
              if (ok) ++head;
            }
            if (!ok) {
              pol_drop_[p] = 1;
              pol_drop_[c] = 1;
            }
          }
        }
        int out = 0;
        for (const int c : s) {
          if (pol_drop_[c]) {
            pol_drop_[c] = 0;
          } else {
            s[out++] = c;
          }
        }
        s.resize(out);
      }
      if (stn_load_) StnFilterLoad(seq_[v], v);  // [c21]
      if (tdt_on_ && !stn_load_) StnFilterLoad(seq_[v], v);  // [d22a]
      if (inc_) {
        // [patch inc] A visit incompatible with an earlier one of the route
        // is left out (with its pair sibling), inserted again by the
        // recreate.
        std::vector<int>& s = seq_[v];
        uint64_t mask = 0;
        int out = 0;
        for (const int c : s) {
          const int sib = pd_ ? d_.sibling[c] : 0;
          bool keep;
          if (sib != 0 && d_.pd_role[c] == 2) {
            keep = route_of_[sib] == v;  // its pickup was kept
          } else {
            const uint64_t bits = d_.ibit[c] | (sib != 0 ? d_.ibit[sib] : 0);
            const uint64_t bad = d_.ibad[c] | (sib != 0 ? d_.ibad[sib] : 0);
            keep = (bad & mask) == 0;
            if (keep) mask |= bits;
          }
          if (keep) {
            route_of_[c] = v;
            s[out++] = c;
          }
        }
        s.resize(out);
      }
      for (const int c : seq_[v]) {
        route_of_[c] = v;
        for (int k = 0; k < d_.num_dims; ++k) {
          load_[v * d_.num_dims + k] += d_.demand[c * d_.num_dims + k];
        }
      }
      RebuildArcs(v);
      UpdatePositions(v);
    }
    removed_.clear();
    pulled_.clear();
    dropped_now_.clear();
    used_ = 0;
    for (int c = 1; c <= d_.m; ++c) {
      if (route_of_[c] < 0) removed_.push_back(c);
    }
    if (rl_on_) [[unlikely]] RlLoad();  // [d22c]
    for (int v = 0; v < d_.num_vehicles; ++v) used_ += !seq_[v].empty();
    if (used_ > max_routes_) return false;
    RebuildActive();
    if (pa_any_) [[unlikely]] PaLoadReset();  // [dot20 pdalt]
    if (dj_any_ && !DjLoadReset()) return false;  // [dot20]
    return removed_.empty() || Recreate();
  }
