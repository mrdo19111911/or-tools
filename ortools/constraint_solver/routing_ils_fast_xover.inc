// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d23g]:
// crossover of two solutions for the population search (PopRun,
// routing_ils_fast_pop.inc).
//
// SREX-like route exchange: a few routes of parent A around a random seed
// customer are kept whole on their vehicles; the routes of parent B are kept
// without the customers of those routes (on their vehicle, or on a free
// vehicle of the same class: vehicles of one class are identical); the
// customers left out are inserted again by Init (LoadRoutes + Recreate, the
// same insertion and feasibility checks as the search). A shortened route of
// B is checked like the recreate checks a ruined route (PopRoutesOk); if the
// child fails, it is built again with only the untouched routes of B.
  // Solutions of the population: routes by vehicle and successor / predecessor
  // of each customer (0: the depot) for the broken-pairs distance.
  struct PopSol {
    int64_t cost = 0;
    std::vector<std::vector<int>> seq;
    std::vector<int> succ, pred;
  };

  void PopLinks(PopSol* s) const {
    s->succ.assign(d_.m + 1, 0);
    s->pred.assign(d_.m + 1, 0);
    for (const std::vector<int>& r : s->seq) {
      for (size_t i = 0; i < r.size(); ++i) {
        s->pred[r[i]] = i == 0 ? 0 : r[i - 1];
        s->succ[r[i]] = i + 1 == r.size() ? 0 : r[i + 1];
      }
    }
  }

  // Broken-pairs distance in [0, 1]: share of the customers whose successor
  // in a is neither their successor nor their predecessor in b.
  double PopDist(const PopSol& a, const PopSol& b) const {
    int diff = 0;
    for (int c = 1; c <= d_.m; ++c) {
      const int s = a.succ[c];
      diff += s != b.succ[c] && s != b.pred[c];
    }
    return d_.m > 0 ? static_cast<double>(diff) / d_.m : 0.0;
  }

  // Features handled by the crossover: every route-local rule is checked by
  // LoadRoutes / Recreate / PopRoutesOk; cross-route rules other than the
  // ones Init checks (md network, route limit) are left out.
  bool PopSupported() const {
    return !locks_ && !dj_any_ && !pa_any_ && d_.grp.empty() && !res_on_ &&
           !uc_on_ &&  // [d25c]
           !d_.dk.on && !rl_on_ && !rt_on_ && !stn_load_;
  }

  // After Init on a child: the checks Recreate does on ruined routes (window,
  // length, running load), on every route, plus the capacities.
  bool PopRoutesOk() {
    const int nd = d_.num_dims;
    for (int v = 0; v < d_.num_vehicles; ++v) {
      if (seq_[v].empty()) continue;
      if (tw_ && tbad_[v]) return false;
      if (d_.has_limit && rlen_[v] > d_.limit[v]) return false;
      if (xl_on_ && !XlRouteOk(v)) [[unlikely]] return false;  // [d24a]
      if (run_ &&
          MaxRunLoad(v) > d_.capacity[v * nd + d_.run_dim]) {
        return false;
      }
      if (!pd_) {
        for (int k = 0; k < nd; ++k) {
          if (load_[v * nd + k] > d_.capacity[v * nd + k]) return false;
        }
      }
    }
    return true;
  }

  std::vector<char> px_cov_, px_taken_, px_sel_;
  double px_kdiv_ = 2.0;  // at most (routes of a) / px_kdiv_ routes taken
  double px_keep_ = 0.0;
  bool px_sort_ = true;  // routes of b least taken first
  double px_drop_ = 1.0;  // routes of b left out per route taken from a
  std::vector<std::pair<double, int>> px_order_;  // a route of b keeps >= this share or is dropped

  // Builds the child routes of a and b into *out (by vehicle). whole: the
  // routes of b that lose a customer are left out entirely.
  void PopCross(const PopSol& a, const PopSol& b, bool whole,
                std::vector<std::vector<int>>* out) {
    const int nv = d_.num_vehicles;
    px_cov_.assign(d_.m + 1, 0);
    px_taken_.assign(nv, 0);
    px_sel_.assign(nv, 0);
    int na = 0;
    for (int v = 0; v < nv; ++v) na += !a.seq[v].empty();
    const int kmax = std::max(1, static_cast<int>(na / px_kdiv_));
    const int k = 1 + static_cast<int>(rng_() % kmax);
    // Routes of a around a random seed customer (closest first).
    const int c0 = 1 + static_cast<int>(rng_() % d_.m);
    int got = 0;
    auto take = [&](int c) {
      for (int v = 0; v < nv && got < k; ++v) {
        if (px_sel_[v] || a.seq[v].empty()) continue;
        if (std::find(a.seq[v].begin(), a.seq[v].end(), c) == a.seq[v].end()) {
          continue;
        }
        px_sel_[v] = 1;
        ++got;
        return;
      }
    };
    take(c0);
    for (const int c : d_.neighbors[c0]) {
      if (got >= k) break;
      take(c);
    }
    out->assign(nv, {});
    for (int v = 0; v < nv; ++v) {
      if (!px_sel_[v]) continue;
      (*out)[v] = a.seq[v];
      px_taken_[v] = 1;
      for (const int c : a.seq[v]) px_cov_[c] = 1;
    }
    // Routes of b: the px_drop_ * got routes sharing the most customers with
    // the routes taken from a leave whole (HGS SREX: about as many routes
    // out as in); the others lose the shared customers. By share taken
    // (least first): when a vehicle class is full, the routes most replaced
    // by a are left out.
    px_order_.clear();
    for (int w = 0; w < nv; ++w) {
      const std::vector<int>& r = b.seq[w];
      if (r.empty()) continue;
      int cov = 0;
      for (const int c : r) cov += px_cov_[c];
      if (cov == static_cast<int>(r.size()) || (whole && cov > 0)) continue;
      if (r.size() - cov < r.size() * px_keep_) continue;  // mostly taken
      px_order_.push_back({-static_cast<double>(cov), w});
    }
    std::stable_sort(px_order_.begin(), px_order_.end());
    const int drop = std::min<int>(px_order_.size(),
                                   static_cast<int>(px_drop_ * got + 0.5));
    int dropped = 0;
    while (dropped < drop && px_order_[dropped].first < 0) ++dropped;
    px_order_.erase(px_order_.begin(), px_order_.begin() + dropped);
    for (auto& [share, w] : px_order_) share = -share / b.seq[w].size();
    if (px_sort_) std::stable_sort(px_order_.begin(), px_order_.end());
    for (const auto& [share, w] : px_order_) {
      int u = px_taken_[w] ? -1 : w;
      for (int x = 0; x < nv && u < 0; ++x) {
        if (!px_taken_[x] && d_.vehicle_class[x] == d_.vehicle_class[w]) u = x;
      }
      if (u < 0) continue;  // customers inserted again by Init
      px_taken_[u] = 1;
      std::vector<int>& rest = (*out)[u];
      for (const int c : b.seq[w]) {
        if (!px_cov_[c]) rest.push_back(c);
      }
    }
  }

  // Loads the child of a and b as the current solution (Init). Returns false
  // (state undefined: the caller loads another solution) if no feasible child.
  bool PopChild(const PopSol& a, const PopSol& b) {
    std::vector<std::vector<int>> child;
    for (int pass = 0; pass < 2; ++pass) {
      PopCross(a, b, pass == 1, &child);
      px_missing_ = d_.m;
      for (const std::vector<int>& r : child) px_missing_ -= r.size();
      if (Init(child) && PopRoutesOk()) {
        PopFocus(a, b);
        return true;
      }
      ++pop_fail_;
    }
    return false;
  }

  // Seams of the child: customers with a successor or predecessor found in
  // neither parent. While px_focus_ is set, a share px_focus_p_ of the ruins
  // start there (PopRuinSeed), the rest anywhere.
  std::vector<int> px_focus_;
  int px_missing_ = 0;  // customers the child left to Init (stats)
  double px_focus_p_ = 0.0;
  void PopFocus(const PopSol& a, const PopSol& b) {
    px_focus_.clear();
    if (px_focus_p_ <= 0) return;
    PopSol x;
    x.seq = seq_;
    PopLinks(&x);
    for (int c = 1; c <= d_.m; ++c) {
      const int s = x.succ[c], p = x.pred[c];
      if ((s != a.succ[c] && s != b.succ[c]) ||
          (p != a.pred[c] && p != b.pred[c])) {
        px_focus_.push_back(c);
      }
    }
  }
  int PopRuinSeed() {  // hook in Ruin (routing_ils_fast_ruin.inc)
    if (px_focus_.empty() || Uniform() > px_focus_p_) return 1 + RandInt(d_.m);
    return px_focus_[RandInt(px_focus_.size())];
  }
