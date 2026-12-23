// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot20
// pdalt] pickup and delivery pairs with alternatives (data:
// routing_ils_fast_pdalt_data.inc). Each request has a chosen (pickup,
// delivery), linked by d_.sibling, so the pair code (ruin, loads, left-out
// pairs) handles it as a plain pair; the other alternatives are dormant
// (never routed, never in removed_ / unserved_). InsertPair of a chosen
// pickup (PaInsertPair) scans every (pickup, delivery) of the request with
// the pair scan (InsertPairEval) and may change the choice; the changes of
// an iteration are logged (pa_log_) and undone by Revert.
  bool pa_any_ = false;
  std::vector<int> pa_cp_, pa_cq_;          // chosen pickup / delivery
  std::vector<int> pa_ip_, pa_iq_;          // choice of the initial routes
  struct PaLog {
    int r, p, q;
  };
  std::vector<PaLog> pa_log_;

  void PaSetup() {
    const FastIlsPdAlt& x = d_.pa;
    pa_any_ = x.Any() && pd_;
    if (!pa_any_) return;
    const int nr = x.Num();
    pa_cp_.assign(nr, 0);
    pa_cq_.assign(nr, 0);
    pa_ip_.assign(nr, 0);
    pa_iq_.assign(nr, 0);
    for (int r = 0; r < nr; ++r) {
      FastIlsPaNearest(x, r, d_.dist.data(), d_.m, &pa_ip_[r], &pa_iq_[r]);
      PaSet(r, pa_ip_[r], pa_iq_[r]);
    }
  }
  void PaSet(int r, int p, int q) {
    pa_cp_[r] = p;
    pa_cq_[r] = q;
    d_.sibling[p] = q;  // mutable: the choice of the search
    d_.sibling[q] = p;
  }
  bool PaDormant(int c) const {
    if (!d_.pa.Is(c)) return false;
    const int r = d_.pa.req[c];
    return c != pa_cp_[r] && c != pa_cq_[r];
  }
  // Init: keeps in the initial routes one pickup and one delivery of each
  // request (the first ones met, if both are on one route; else the default
  // choice), the others are removed; sets the initial choice.
  void PaFilterRoutes(std::vector<std::vector<int>>* routes) {
    const FastIlsPdAlt& x = d_.pa;
    const int nr = x.Num();
    std::vector<int> fp(nr, 0), fq(nr, 0), vp(nr, -1), vq(nr, -1);
    for (int v = 0; v < static_cast<int>(routes->size()); ++v) {
      for (const int c : (*routes)[v]) {
        if (c <= 0 || c > d_.m || !x.Is(c)) continue;
        const int r = x.req[c];
        if (d_.pd_role[c] == 1 && fp[r] == 0) {
          fp[r] = c;
          vp[r] = v;
        } else if (d_.pd_role[c] == 2 && fq[r] == 0) {
          fq[r] = c;
          vq[r] = v;
        }
      }
    }
    for (int r = 0; r < nr; ++r) {
      if (fp[r] != 0 && fq[r] != 0 && vp[r] == vq[r]) {
        pa_ip_[r] = fp[r];
        pa_iq_[r] = fq[r];
      } else {
        FastIlsPaNearest(x, r, d_.dist.data(), d_.m, &pa_ip_[r], &pa_iq_[r]);
      }
    }
    for (auto& s : *routes) {
      int out = 0;
      for (const int c : s) {
        if (c > 0 && c <= d_.m && x.Is(c)) {
          const int r = x.req[c];
          if (c != pa_ip_[r] && c != pa_iq_[r]) continue;
        }
        s[out++] = c;
      }
      s.resize(out);
    }
  }
  // LoadRoutes hooks: start (initial choice), before its recreate (dormant
  // alternatives out of removed_).
  void PaLoadBegin() {
    pa_log_.clear();
    for (int r = 0; r < d_.pa.Num(); ++r) PaSet(r, pa_ip_[r], pa_iq_[r]);
  }
  void PaLoadReset() {
    int out = 0;
    for (const int c : removed_) {
      if (!PaDormant(c)) removed_[out++] = c;
    }
    removed_.resize(out);
  }
  // Accepted move (CommitUnserved) / end of Init: the choices stay.
  void PaCommit() { pa_log_.clear(); }
  // Revert hook (routes restored): choices back, new alternatives unrouted.
  void PaRevert() {
    for (size_t k = pa_log_.size(); k-- > 0;) {
      const PaLog& e = pa_log_[k];
      if (pa_cp_[e.r] != e.p) route_of_[pa_cp_[e.r]] = -1;
      if (pa_cq_[e.r] != e.q) route_of_[pa_cq_[e.r]] = -1;
      PaSet(e.r, e.p, e.q);
    }
    pa_log_.clear();
  }
  // InsertPair of the chosen pickup p of a request: best feasible insertion
  // over every (pickup, delivery) of the request (current choice first), as
  // InsertPair does for one pair (same bound for an optional request).
  template <bool kTw, bool kTc, bool kBrk, bool kGs, bool kPol>
  bool PaInsertPair(int p) {
    const FastIlsPdAlt& x = d_.pa;
    const int r = x.req[p];
    const int n = d_.m + 1;
    const int nd = d_.num_dims;
    const int rk = d_.run_dim;
    const bool can_open = used_ < max_routes_;
    int64_t best = kFastIlsInfinity;
    if (pdo_ && d_.penalty[p] >= 0) {
      best = d_.penalty[p] + d_.penalty[d_.sibling[p]] + 1;
    }
    int best_v = -1, best_i = 0, best_j = 0;
    bool best_fresh = false;
    int bp = p, bq = d_.sibling[p];
    const int np = x.pfirst[r + 1] - x.pfirst[r];
    const int nq = x.dfirst[r + 1] - x.dfirst[r];
    for (int t = -1; t < np * nq; ++t) {
      int a = pa_cp_[r], b = pa_cq_[r];
      if (t >= 0) {
        a = x.pmem[x.pfirst[r] + t / nq];
        b = x.dmem[x.dfirst[r] + t % nq];
        if (a == pa_cp_[r] && b == pa_cq_[r]) continue;
      }
      const uint64_t cmask = d_.class_mask[a] & d_.class_mask[b];
      const int64_t dem_a =
          run_ ? d_.demand[static_cast<size_t>(a) * nd + rk] : 0;
      const int64_t pair_run =
          run_ ? dem_a + d_.demand[static_cast<size_t>(b) * nd + rk] : 0;
      const uint64_t pair_bad = inc_ ? d_.ibad[a] | d_.ibad[b] : 0;
      const int64_t before = best;
      if (can_open) {
        for (int cls = 0; cls < num_classes_; ++cls) {
          if (empty_idx_[cls] >= static_cast<int>(empties_[cls].size())) continue;
          if (!((cmask >> d_.md.cbit[cls]) & 1)) continue;  // [d23c]
          if (wa_on_ && !WaCls2(a, b, cls)) [[unlikely]] continue;  // [d24b]
          InsertPairEval<kTw, kTc, kBrk, kGs, kPol>(
              empties_[cls][empty_idx_[cls]], true, a, b, n, nd, rk, cmask,
              can_open, dem_a, pair_run, pair_bad, best, best_v, best_i,
              best_j, best_fresh);
        }
      }
      for (const int v : active_) {
        InsertPairEval<kTw, kTc, kBrk, kGs, kPol>(
            v, false, a, b, n, nd, rk, cmask, can_open, dem_a, pair_run,
            pair_bad, best, best_v, best_i, best_j, best_fresh);
      }
      for (const int v : opened_) {
        InsertPairEval<kTw, kTc, kBrk, kGs, kPol>(
            v, false, a, b, n, nd, rk, cmask, can_open, dem_a, pair_run,
            pair_bad, best, best_v, best_i, best_j, best_fresh);
      }
      if (best != before) {
        bp = a;
        bq = b;
      }
    }
    if (best_v < 0) return false;
    if (bp != pa_cp_[r] || bq != pa_cq_[r]) {
      pa_log_.push_back({r, pa_cp_[r], pa_cq_[r]});
      PaSet(r, bp, bq);  // before RebuildArcs (running loads use sibling)
    }
    return PaCommitInsert<kBrk, kGs>(bp, bq, best_v, best_i, best_j,
                                     best_fresh);
  }
  // The commit of InsertPair (routing_ils_fast_pair.inc) for the chosen
  // (p, q) at (best_v, best_i, best_j).
  template <bool kBrk, bool kGs>
  bool PaCommitInsert(int p, int q, int best_v, int best_i, int best_j,
                      bool best_fresh) {
    const int nd = d_.num_dims;
    Touch(best_v);
    used_ += seq_[best_v].empty();
    std::vector<int>& s = seq_[best_v];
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
    if constexpr (kGs) gmax_ = std::max(gmax_, glen_[best_v]);
    if (!brk_ok || (inc && !BdRoute(best_v))) tbad_[best_v] = 1;
    if (best_fresh) {
      opened_.push_back(best_v);
      ++empty_idx_[d_.vehicle_class[best_v]];
    }
    return true;
  }
