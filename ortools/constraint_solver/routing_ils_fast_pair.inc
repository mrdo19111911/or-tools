// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [patch pd]
// InsertPair (scan of one route: InsertPairEval,
// routing_ils_fast_pair_eval.inc).
  // [patch pd] Inserts the pair (p, its delivery) as a unit at the cheapest
  // feasible positions of one route (pickup at gap i, delivery at gap j >= i;
  // gap g is before the g-th visit, len = back to the depot), fresh empty
  // vehicles included, with blinks on the pickup gaps. The checks are exact:
  // other capacities by route totals, running load (largest load between
  // the pickup and the delivery plus the pickup demand, loads after the
  // delivery plus the pair total), route length (two independent gaps, or
  // pickup-delivery-in-a-row), time windows (earliest starts propagated from
  // the pickup through the visits up to the delivery against their windows,
  // then the latest start of the visit after the delivery). Returns false
  // if the pair fits nowhere ([patch pdo] or, for an optional pair, nowhere
  // at a cost <= its penalty).
  // [patch soft] kTc: time costs; the arc-cost bounds are relaxed by the
  // largest possible drop of the time cost of the route (its current time
  // cost), the exact time cost is computed for the candidates whose lower
  // bound (TimeDropBound, lateness of p and q at their earliest starts)
  // beats the best one.
  // [patch brk] kBrk: exact break check (whole route) of the candidates that
  // beat the best one.
  // [patch bal] kGs (any kTc / kBrk): global span added to the candidates
  // that beat the best one (lengthening the longest route).
  // [patch lifo] kPol (pol_): pair order policies, see RebuildPolicy; the
  // delivery gaps of each pickup gap are cut by the labels in O(1) each.
  template <bool kTw, bool kTc = false, bool kBrk = false, bool kGs = false,
            bool kPol = false>
  bool InsertPair(int p) {
    if (pa_any_ && d_.pa.Is(p)) [[unlikely]] {  // [dot20 pdalt]
      return PaInsertPair<kTw, kTc, kBrk, kGs, kPol>(p);
    }
    const int q = d_.sibling[p];
    const int n = d_.m + 1;
    const int nd = d_.num_dims;
    const int rk = d_.run_dim;
    const uint64_t cmask = d_.class_mask[p] & d_.class_mask[q];
    const bool can_open = used_ < max_routes_;
    const int64_t dem_p_run =
        run_ ? d_.demand[static_cast<size_t>(p) * nd + rk] : 0;
    const int64_t pair_run =
        run_ ? dem_p_run + d_.demand[static_cast<size_t>(q) * nd + rk] : 0;
    int64_t best = kFastIlsInfinity;
    // [patch pdo] Optional pair: inserted only if it costs at most its
    // penalty (as an optional visit, see RecreateScan), so the search starts
    // from that bound; false then means "left out".
    if (pdo_ && d_.penalty[p] >= 0) best = d_.penalty[p] + d_.penalty[q] + 1;
    int best_v = -1;
    int best_i = 0;
    int best_j = 0;
    bool best_fresh = false;
    // [patch inc] Types incompatible with p or q (p and q are compatible).
    const uint64_t pair_bad = inc_ ? d_.ibad[p] | d_.ibad[q] : 0;
    // Scans of the routes (InsertPairEval, called directly: not inlined).
    if (can_open) {
      for (int cls = 0; cls < num_classes_; ++cls) {
        if (empty_idx_[cls] >= static_cast<int>(empties_[cls].size())) continue;
        if (!((cmask >> d_.md.cbit[cls]) & 1)) continue;  // [d23c]
        if (wa_on_ && !WaCls2(p, q, cls)) [[unlikely]] continue;  // [d24b]
        InsertPairEval<kTw, kTc, kBrk, kGs, kPol>(
            empties_[cls][empty_idx_[cls]], true, p, q, n, nd, rk, cmask, can_open, dem_p_run,
            pair_run, pair_bad, best, best_v, best_i, best_j, best_fresh);
      }
    }
    for (const int v : active_) {
      InsertPairEval<kTw, kTc, kBrk, kGs, kPol>(
          v, false, p, q, n, nd, rk, cmask, can_open, dem_p_run,
          pair_run, pair_bad, best, best_v, best_i, best_j, best_fresh);
    }
    for (const int v : opened_) {
      InsertPairEval<kTw, kTc, kBrk, kGs, kPol>(
          v, false, p, q, n, nd, rk, cmask, can_open, dem_p_run,
          pair_run, pair_bad, best, best_v, best_i, best_j, best_fresh);
    }
    if (best_v < 0) return false;
    Touch(best_v);
    used_ += seq_[best_v].empty();
    std::vector<int>& s = seq_[best_v];
    // [patch brk] Break schedule updated incrementally (two insertions).
    const bool inc = kBrk && BrkOf(best_v) != nullptr && !tbad_[best_v];
    bool brk_ok = true;
    s.insert(s.begin() + best_j, q);
    if (inc) brk_ok = BreakInsertUpdate(best_v, best_j);
    s.insert(s.begin() + best_i, p);
    if (inc) {
      brk_ok = brk_ok ? BreakInsertUpdate(best_v, best_i)
                      : BreakTimes(s.data(), s.size(), best_v, &bE_[best_v],
                                   &bL_[best_v], &bR_[best_v]);
    }
    route_of_[p] = best_v;
    route_of_[q] = best_v;
    for (int k = 0; k < nd; ++k) {
      load_[best_v * nd + k] += d_.demand[static_cast<size_t>(p) * nd + k] +
                                d_.demand[static_cast<size_t>(q) * nd + k];
    }
    RebuildArcs(best_v, !inc);
    if constexpr (kGs) gmax_ = std::max(gmax_, glen_[best_v]);  // [patch bal]
    if (!brk_ok || (inc && !BdRoute(best_v))) tbad_[best_v] = 1;
    if (best_fresh) {
      opened_.push_back(best_v);
      ++empty_idx_[d_.vehicle_class[best_v]];
    }
    return true;
  }
