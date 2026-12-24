// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): RecreateKnn,
// Recreate.
  // Greedy insertion with blinks. Returns false if a customer cannot be
  // inserted anywhere.
  // Insertion restricted to the neighborhood of the knn_ closest customers,
  // on a linked-list representation; vectors are rebuilt at the end.
  bool RecreateKnn() {
    const uint64_t p0 = Tsc();
    for (const int c : removed_) PrefetchRow(c);
    SortRemoved();
    const uint64_t p1 = Tsc();
    prof_sort_ += p1 - p0;
    const int n = d_.m + 1;
    const int nd = d_.num_dims;
    for (const int v : touched_) UpdatePositions(v);
    for (const int c : removed_) {
      const int64_t* row_c = &d_.dist[static_cast<size_t>(c) * n];
      const int64_t* col_c =
          symmetric_ ? row_c : dt_base_[0] + static_cast<size_t>(c) * n;  // [d24c]
      int64_t best = kFastIlsInfinity;
      int best_u = 0;
      int best_after = 0;
      int best_v = -1;
      bool best_fresh = false;
      const int* adj = d_.neighbors[c].data();
      const int lim = std::min<int>(knn_, d_.neighbors[c].size());
      const int64_t* nbo = &nb_out_[static_cast<size_t>(c) * knn_];
      const int64_t* nbi = &nb_in_[static_cast<size_t>(c) * knn_];
      const int64_t* dem_c = &d_.demand[static_cast<size_t>(c) * nd];
      if (blink_left_ > 2 * lim) {
        blink_left_ -= 2 * lim;
        const int* route_of = route_of_.data();
        const int* pred = pred_.data();
        const int* succ = succ_.data();
        const int64_t* arcin = arcin_.data();
        const int64_t* arcout = arcout_.data();
        const int64_t* load = load_.data();
        const int64_t* cap = d_.capacity.data();
        const int64_t dem0 = dem_c[0];
        for (int j = 0; j < lim; ++j) {
          const int u = adj[j];
          const int r = route_of[u];
          const int vv = r < 0 ? 0 : r;
          bool ok = r >= 0;
          if (nd == 1) {
            ok &= load[vv] + dem0 <= cap[vv];
          } else {
            for (int k = 0; k < nd; ++k) {
              ok &= load[vv * nd + k] + dem_c[k] <= cap[vv * nd + k];
            }
          }
          const int64_t d1 = col_c[pred[u]] + nbo[j] - arcin[u];
          const int64_t d2 = nbi[j] + row_c[succ[u]] - arcout[u];
          const bool af = d2 < d1;
          const int64_t dm = af ? d2 : d1;
          const bool b = ok & (dm < best);
          best = b ? dm : best;
          best_u = b ? u : best_u;
          best_after = b ? static_cast<int>(af) : best_after;
        }
      } else {
        for (int j = 0; j < lim; ++j) {
          const int u = adj[j];
          const int r = route_of_[u];
          const bool ok = r >= 0 && Fits(r, c);
          if (!Blink() && ok) {
            const int64_t d1 = col_c[pred_[u]] + nbo[j] - arcin_[u];
            if (d1 < best) {
              best = d1;
              best_u = u;
              best_after = 0;
            }
          }
          if (!Blink() && ok) {
            const int64_t d2 = nbi[j] + row_c[succ_[u]] - arcout_[u];
            if (d2 < best) {
              best = d2;
              best_u = u;
              best_after = 1;
            }
          }
        }
      }
      if (best_u != 0) best_v = route_of_[best_u];
      for (int cls = 0; cls < num_classes_; ++cls) {
        if (empty_idx_[cls] >= static_cast<int>(empties_[cls].size())) continue;
        const int v = empties_[cls][empty_idx_[cls]];
        if (!Fits(v, c) || Blink()) continue;
        const int64_t delta = d_.fixed[v] + col_c[0] + row_c[0];
        if (delta < best) {
          best = delta;
          best_v = v;
          best_u = 0;
          best_fresh = true;
        }
      }
      for (const int v : emptied_) {
        if (first_[v] != 0 || !Fits(v, c) || Blink()) continue;
        const int64_t delta = d_.fixed[v] + col_c[0] + row_c[0];
        if (delta < best) {
          best = delta;
          best_v = v;
          best_u = 0;
          best_fresh = false;
        }
      }
      if (best_v < 0) {
        // Fallback: scan every position of every route with enough room.
        for (int pass = 0; pass < 2; ++pass) {
          for (const int v : pass == 0 ? active_ : opened_) {
            if (first_[v] == 0 || !Fits(v, c)) continue;
            int prev = 0;
            for (int u = first_[v];; u = succ_[u]) {
              const int64_t delta =
                  col_c[prev] + row_c[u] - (u != 0 ? arcin_[u] : arcout_[prev]);
              if (delta < best) {
                best = delta;
                best_v = v;
                best_u = u != 0 ? u : prev;
                best_after = u != 0 ? 0 : 1;
              }
              if (u == 0) break;
              prev = u;
            }
          }
        }
      }
      if (best_v < 0) return false;
      int prev = 0;
      int next = 0;
      if (best_u != 0) {
        prev = best_after ? best_u : pred_[best_u];
        next = best_after ? succ_[best_u] : best_u;
      }
      Touch(best_v);
      const int64_t a_in = col_c[prev];
      const int64_t a_out = row_c[next];
      pred_[c] = prev;
      succ_[c] = next;
      arcin_[c] = a_in;
      arcout_[c] = a_out;
      if (prev != 0) {
        succ_[prev] = c;
        arcout_[prev] = a_in;
      } else {
        first_[best_v] = c;
      }
      if (next != 0) {
        pred_[next] = c;
        arcin_[next] = a_out;
      } else {
        last_[best_v] = c;
      }
      route_of_[c] = best_v;
      for (int k = 0; k < nd; ++k) {
        load_[best_v * nd + k] += dem_c[k];
      }
      if (best_fresh) {
        opened_.push_back(best_v);
        ++empty_idx_[d_.vehicle_class[best_v]];
      }
    }
    const uint64_t p2 = Tsc();
    prof_scan_ += p2 - p1;
    for (const int v : touched_) Materialize(v);
    prof_ins_ += Tsc() - p2;
    return true;
  }

  bool Recreate() {
    if (knn_ > 0) return RecreateKnn();
    dropped_now_.clear();
    ++rc_stamp_;  // [dot17]
    if (uc_on_) [[unlikely]] UcBegin();  // [d25c]
    if (!d_.grp.empty()) grp_drop_.resize(d_.grp_first.size(), 0);
    if (dj_any_) [[unlikely]] DjBegin();  // [dot20]
    bool ok;
    if (tc_ && brk_) {
      // [dot12] Time costs (span costs only) with breaks.
      if (gs_) gmax_ = MaxGsLen();
      ok = gs_ ? (pd_    ? RecreateScan<true, true, true, true, true, true,
                                        true>()
                  : ext_ ? RecreateScan<true, true, true, false, true, true,
                                        true>()
                         : RecreateScan<true, true, false, false, true, true,
                                        true>())
               : (pd_    ? RecreateScan<true, true, true, true, true, true>()
                  : ext_ ? RecreateScan<true, true, true, false, true, true>()
                         : RecreateScan<true, true, false, false, true,
                                        true>());
    } else if (gs_ && (tc_ || brk_)) {
      // [dot12] Global span with time costs (or breaks; tw_ is set).
      gmax_ = MaxGsLen();
      ok = tc_ ? (pd_    ? RecreateScan<true, true, true, true, true, false,
                                        true>()
                  : ext_ ? RecreateScan<true, true, true, false, true, false,
                                        true>()
                         : RecreateScan<true, true, false, false, true, false,
                                        true>())
               : (pd_    ? RecreateScan<true, true, true, true, false, true,
                                        true>()
                  : ext_ ? RecreateScan<true, true, true, false, false, true,
                                        true>()
                         : RecreateScan<true, true, false, false, false, true,
                                        true>());
    } else if (gs_) {
      // [patch bal] Global span (hetero_ is set; no time cost, no break).
      gmax_ = MaxGsLen();
      ok = pd_   ? (tw_ ? RecreateScan<true, true, true, true, false, false,
                                        true>()
                         : RecreateScan<true, false, true, true, false, false,
                                        true>())
           : ext_ ? (tw_ ? RecreateScan<true, true, true, false, false, false,
                                        true>()
                         : RecreateScan<true, false, true, false, false, false,
                                        true>())
           : tw_  ? RecreateScan<true, true, false, false, false, false, true>()
                  : RecreateScan<true, false, false, false, false, false,
                                 true>();
    } else if (brk_) {
      // [patch brk] Driver breaks (tw_ and hetero_ are set, no time cost).
      ok = pd_    ? RecreateScan<true, true, true, true, false, true>()
           : ext_ ? RecreateScan<true, true, true, false, false, true>()
                  : RecreateScan<true, true, false, false, false, true>();
    } else if (tc_) {
      // [patch soft] Time costs (tw_ and hetero_ are set).
      ok = pd_    ? RecreateScan<true, true, true, true, true>()
           : ext_ ? RecreateScan<true, true, true, false, true>()
                  : RecreateScan<true, true, false, false, true>();
    } else if (pd_) {
      // [patch pd] Pairs (hetero_ and ext_ are set).
      ok = tw_ ? RecreateScan<true, true, true, true>()
               : RecreateScan<true, false, true, true>();
    } else if (ext_) {
      ok = PfOn()    ? (symmetric_ ? PfRecreate<true>() : PfRecreate<false>())  // [d25k]
           : !hetero_ ? RecreateScan<false, false, true>()
           : tw_    ? RecreateScan<true, true, true>()
                    : RecreateScan<true, false, true>();
    } else {
      ok = !hetero_ ? RecreateScan<false, false, false>()
           : tw_    ? RecreateScan<true, true, false>()
                    : RecreateScan<true, false, false>();
    }
    if (!ok) return false;
    if (dj_any_ && !DjEnd()) [[unlikely]] return false;  // [dot20]
    if (d_.has_limit) {
      // A ruin can lengthen a route when lengths violate the triangle
      // inequality; insertions never break a limit by themselves.
      for (const int v : touched_) {
        if (rlen_[v] > d_.limit[v]) return false;
      }
    }
    if (tw_) {
      // Same for time windows.
      for (const int v : touched_) {
        if (tbad_[v]) return false;
      }
    }
    if (run_ && (d_.has_half || d_.stock)) [[unlikely]] {  // [d25e]
      // [dot17] A free delivery of a locked pickup may come back elsewhere.
      for (const int v : touched_) {
        if (MaxRunLoad(v) > d_.capacity[v * d_.num_dims + d_.run_dim]) {
          return false;
        }
      }
    }
    if (rg_on_) [[unlikely]] RgPolish();  // [d25b]
    if (num_classes_ > 1) ChangeVehicleTypes();
    return true;
  }
