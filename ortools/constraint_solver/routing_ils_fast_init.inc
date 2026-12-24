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
        ok = LoadRoutes(routes) && (!rt_on_ || RtAllOk()) &&  // [d22b] [d23a]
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
    if (d_.dk.on && !DkInit(routes)) [[unlikely]] return false;  // [d23e] dock
    touched_.clear();
    std::fill(is_touched_.begin(), is_touched_.end(), 0);
    cost_ = 0;
    for (int v = 0; v < d_.num_vehicles; ++v) {
      RebuildArcs(v);
      UpdatePositions(v);
      rcost_[v] = RouteCost(v);
      if (tc_) rcost_[v] += ExactTimeCost(v);  // [patch soft] [dot12]
      if (xc_on_) [[unlikely]] rcost_[v] += XcRoute(v);  // [d23b]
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
    const double run_t0 = pop_t0_ > 0 ? pop_t0_ : cfg_.t0;  // [d23g]
    SgBegin();  // [d25p]
    double temperature = run_t0;
    const double ratio = (pop_tf_ > 0 ? pop_tf_ : cfg_.tf) / run_t0;  // [d23g]
    while (true) {
      if ((iterations_ & 255) == 0) {
        const absl::Time now = absl::Now();
        const double progress = absl::FDivDuration(now - start, time_limit);
        // No time left (callers pass differences): progress would stay negative.
        if (progress >= 1.0 || time_limit <= absl::ZeroDuration()) break;
        temperature = run_t0 * std::pow(ratio, progress);  // [d23g]
        op_late_ = cfg_.auto_t || progress >= kOpStart;  // [d25h]
        if (poll && !poll(best_cost_, iterations_)) break;
      }
      ++iterations_;
      const uint64_t tA = Tsc();
      bak_used_ = used_;
      Ruin();
      if (op_on_) [[unlikely]] OpRuin();  // [d25h] group of left-out visits
      if (dep_on_) [[unlikely]] DepFleetRuin();  // [d23d] route removal
      if (dj_any_) [[unlikely]] DjAfterRuin();  // [dot20]
      if (pa_any_) [[unlikely]] PaCommit();  // [dot20 pdalt] new log
      const uint64_t tB = Tsc();
      prof_removed_ += removed_.size();
      bool accept = false;
      int64_t new_cost = cost_;
      int64_t new_span = span_;
      bool recreated = Recreate();
      if (recreated && res_on_ && !ResOk()) recreated = false;  // [d22b]
      if (recreated && md_on_ && !MdNetOk()) recreated = false;  // [d23c]
      if (recreated && rt_on_ && !RtOk()) recreated = false;  // [d23a]
      if (recreated && xl_on_ && !XlNetOk()) recreated = false;  // [d24a]
      const uint64_t tC = Tsc();
      prof_ruin_ += tB - tA;
      prof_recreate_ += tC - tB;
      if (recreated) {
        for (const int v : touched_) {
          rcost_[v] = ArcRouteCost(v);
          if (tc_) rcost_[v] += ExactTimeCost(v);  // [patch soft] exact
          if (xc_on_) [[unlikely]] rcost_[v] += XcRoute(v);  // [d23b]
          new_cost += rcost_[v] - bak_cost_[v];
        }
        if (ext_) new_cost += PenaltyDelta();
        if (res_on_) new_cost += res_pen_delta_;  // [d22b] repair search
        if (gs_) {
          // [patch bal] Exact global span of the new routes.
          new_span = SpanCost();
          new_cost += new_span - span_;
        }
        if (probe_on_ && (d_.uc_cut == 0 || new_cost - cost_ < d_.uc_cut / 2)) [[unlikely]] {
          ProbeNote(new_cost - cost_);  // [d25m] [d25p] not with a cut arc
        }
        const double threshold =
            static_cast<double>(cost_) - temperature * std::log(Uniform());
        accept = static_cast<double>(new_cost) < threshold;
        if (accept && d_.dk.on && !DkOk()) [[unlikely]] accept = false;  // [d23e]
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
      if (sg_on_) [[unlikely]] SgSteps(temperature);  // [d25p]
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

  int64_t best_cost() const { return PopBestCost(); }  // [d23g]
  int64_t iterations() const { return iterations_; }
  const std::vector<std::vector<int>>& best_routes() const {  // [d23g]
    return PopBestRoutes();
  }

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
      if (!d_.uc.ban.empty() && d_.uc.ban[v]) seq_[v].clear();  // [d25c] kept empty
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
      if (pol_ && d_.policy[v] != 0) PolFilterLoad(v);  // [patch lifo] [merge23]
      if (stn_load_) StnFilterLoad(seq_[v], v);  // [c21]
      if (tdt_on_ && !stn_load_) StnFilterLoad(seq_[v], v);  // [d22a]
      if (dep_on_ && !stn_load_ && !tdt_on_) StnFilterLoad(seq_[v], v);  // [d23d]
      if (inc_) IncFilterLoad(v);  // [patch inc] [merge23]
      if (rt_on_) [[unlikely]] RtFilterLoad(seq_[v]);  // [d23a]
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
    op_try_ = false;  // [d25h]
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
    return (removed_.empty() || Recreate()) && (!md_on_ || MdAllOk()) &&  // [d23c]
           (!xl_on_ || XlAllOk());  // [d24a]
  }
