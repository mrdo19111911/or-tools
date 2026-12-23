// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): vehicle type
// changes.
  // True if the visits of route v fit vehicle w (capacities and limit).
  bool RouteFits(int v, int w) const {
    const int nd = d_.num_dims;
    bool ok = true;
    for (int k = 0; k < nd; ++k) {
      ok &= load_[v * nd + k] <= d_.capacity[w * nd + k];
    }
    // [patch pd] Running load.
    if (run_) ok &= MaxRunLoad(v) <= d_.capacity[w * nd + d_.run_dim];
    if (md_on_) [[unlikely]] ok &= MdUpFits(v, w, 0);  // [d23c]
    if (xl_on_) [[unlikely]] ok = ok && XlUpFits(v, w);  // [d24a]
    // [patch md] Length under the matrix of w.
    ok = ok && (!d_.has_limit || d_.limit[w] >= kFastIlsInfinity ||
                RouteLenFor(v, w) <= d_.limit[w]) &&
         RouteAllowed(v, w) && PolicyFits(v, w) &&  // [patch lifo]
         (!rl_on_ || RlRouteFits(v, w));  // [d22c]
    if (ok && tw_ && !SameTimes(v, w)) ok = TimeFits(seq_[v], w);
    return ok;
  }
  // Moves the visits of route v to the empty vehicle w.
  void MoveRouteToEmpty(int v, int w) {
    const int nd = d_.num_dims;
    Touch(v);
    Touch(w);
    seq_[w].swap(seq_[v]);
    for (int k = 0; k < nd; ++k) {
      load_[w * nd + k] = load_[v * nd + k];
      load_[v * nd + k] = 0;
    }
    RebuildArcs(w);
    RebuildArcs(v);
    for (const int c : seq_[w]) route_of_[c] = w;
    opened_.push_back(w);
    ++empty_idx_[d_.vehicle_class[w]];
  }
  // Exchanges the vehicles of the non-empty routes v and u.
  void ExchangeRoutes(int v, int u) {
    const int nd = d_.num_dims;
    Touch(v);
    Touch(u);
    seq_[u].swap(seq_[v]);
    for (int k = 0; k < nd; ++k) {
      std::swap(load_[u * nd + k], load_[v * nd + k]);
    }
    RebuildArcs(u);
    RebuildArcs(v);
    for (const int c : seq_[u]) route_of_[c] = u;
    for (const int c : seq_[v]) route_of_[c] = v;
  }

  // For each touched route, moves it to a fresh empty vehicle of another
  // class, or exchanges vehicles with a route of another class, when this is
  // feasible and cheaper (SISR alone rarely changes the vehicle type of a
  // route).
  void ChangeVehicleTypes() {
    const int num_touched = touched_.size();
    for (int t = 0; t < num_touched; ++t) {
      const int v = touched_[t];
      if (seq_[v].empty() || Pinned(v)) continue;  // [dot14]
      const int cls_v = d_.vehicle_class[v];
      const int cc_v = d_.cost_class[v];
      // [patch soft] Time costs: current ones in the gains, those under the
      // other vehicle (>= 0) computed only when the gain without them is
      // better than the best one.
      const int64_t tc_v = tc_ ? tcost_[v] : 0;
      const int64_t cur = d_.fixed[v] + CostUnder(v, cc_v) + tc_v;
      int64_t best_gain = 0;
      int best_w = -1;
      int best_u = -1;
      for (int cls = 0; cls < num_classes_; ++cls) {
        if (cls == cls_v ||
            empty_idx_[cls] >= static_cast<int>(empties_[cls].size())) {
          continue;
        }
        const int w = empties_[cls][empty_idx_[cls]];
        int64_t gain = cur - d_.fixed[w] - CostUnder(v, d_.cost_class[w]);
        if (gain > best_gain && RouteFits(v, w)) {
          if (tc_) gain -= RouteTimeCostFor(v, w);
          if (gs_) gain -= GsExtra(GsLenFor(v, w) - gmax_, 0);  // [patch bal]
          if (gain > best_gain) {
            best_gain = gain;
            best_w = w;
          }
        }
      }
      for (const int u : active_) {
        if (u == v || seq_[u].empty() || d_.vehicle_class[u] == cls_v ||
            Pinned(u)) {
          continue;
        }
        const int cc_u = d_.cost_class[u];
        int64_t gain = CostUnder(v, cc_v) + CostUnder(u, cc_u) -
                       CostUnder(v, cc_u) - CostUnder(u, cc_v);
        if (tc_) gain += tc_v + tcost_[u];
        if (gain > best_gain && RouteFits(v, u) && RouteFits(u, v)) {
          if (tc_) {
            gain -= RouteTimeCostFor(v, u);
            if (gain > best_gain) gain -= RouteTimeCostFor(u, v);
          }
          if (gs_) {  // [patch bal]
            gain -= GsExtra(GsLenFor(v, u) - gmax_, 0) +
                    GsExtra(GsLenFor(u, v) - gmax_, 0);
          }
          if (gain > best_gain) {
            best_gain = gain;
            best_u = u;
            best_w = -1;
          }
        }
      }
      if (best_u >= 0) {
        ExchangeRoutes(v, best_u);
        if (gs_) gmax_ = std::max({gmax_, glen_[v], glen_[best_u]});
      } else if (best_w >= 0) {
        MoveRouteToEmpty(v, best_w);
        if (gs_) gmax_ = std::max(gmax_, glen_[best_w]);
      }
    }
  }
