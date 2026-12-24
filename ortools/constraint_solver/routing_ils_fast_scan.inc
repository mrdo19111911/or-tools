// Fragment of FastSisrSearch (routing_ils_fast_search.inc): RecreateScan (pieces
// ScanFresh, ScanCompact, ScanRoutes, ScanApply in routing_ils_fast_scan_*.inc).
  // Greedy insertion with blinks over all positions of the routes with enough
  // room; false if a customer cannot be inserted anywhere. kHetero: per-vehicle
  // matrices and route length limits; kTw (implies kHetero): time windows;
  // kExt: optional visits, allowed vehicles, limit on non-empty routes.
  // [patch pd] kPd (implies kHetero and kExt): pickup & delivery pairs are
  // inserted as a unit (InsertPair, when meeting the pickup), other visits
  // check the running load position by position.
  // [patch soft] kTc (implies kTw): time costs, see TimeCostOf.
  // [patch brk] kBrk (implies kTw; [dot12] with kTc): driver breaks; the O(1)
  // window check (without breaks) filters, then the exact check
  // (BreakInsertOk, BreakFits) runs for the candidates beating the best one.
  // [patch bal] kGs (implies kHetero; [dot12] with kTc or kBrk): global span;
  // an insertion costs coefficient x the length it adds beyond the longest
  // route of the partial solution (gmax_), computed only for the routes that
  // can reach it (glen_ + gub_ > gmax_).
  template <bool kHetero, bool kTw, bool kExt, bool kPd = false,
            bool kTc = false, bool kBrk = false, bool kGs = false>
  bool RecreateScan() {
    static_assert(!kGs || kHetero);
    const uint64_t p0 = Tsc();
    for (const int c : removed_) PrefetchRow(c);
    SortRemoved();
    prof_sort_ += Tsc() - p0;
    const int n = d_.m + 1;
    const size_t nn = static_cast<size_t>(n) * n;
    const int64_t* lm = d_.len.data();
    for (size_t ri = 0; ri < removed_.size(); ++ri) {
      const int c = removed_[ri];  // [dot20b] DjCompStep may scan c again
      // [patch pd] Running load of the route at hand (see RebuildLoads):
      // position i is feasible iff sm[i] <= room_run.
      const int64_t* sm = nullptr;
      int64_t room_run = 0;
      int64_t dem_run = 0;
      const int* rtr = nullptr;  // [d22c] trips of the route (RlSel)
      const char* rtok = nullptr;
      const char* rtq = nullptr;  // [d23a] gaps of the route (RtSel)
      if constexpr (kPd) {
        if (d_.pd_role[c] == 2) continue;  // inserted with its pickup
        if (d_.pd_role[c] == 1) {
          const bool inserted =
              pol_ ? InsertPair<kTw, kTc, kBrk, kGs, true>(c)  // [patch lifo]
                   : InsertPair<kTw, kTc, kBrk, kGs>(c);
          if (!inserted) {
            // [patch pdo] An optional pair is left out whole.
            if (!pdo_ || d_.penalty[c] < 0) return false;
            dropped_now_.push_back(c);
            dropped_now_.push_back(d_.sibling[c]);
          }
          continue;
        }
        if (run_) dem_run = d_.demand[static_cast<size_t>(c) * d_.num_dims + d_.run_dim];
      }
      auto select_run = [&](int v) ORT_FAST_LAMBDA_INLINE {
        if (kExt && rl_on_) [[unlikely]] RlSel(v, c, rtr, rtok);  // [d22c]
        if (kExt && rt_on_) [[unlikely]] rtq = RtSel(v, c, rt_ok_);  // [d23a]
        if (kExt && xl_on_) [[unlikely]] XlSel(v, c);  // [d24a]
        if constexpr (kPd) {
          if (run_) {
            sm = smax_[v].data();
            room_run = d_.capacity[v * d_.num_dims + d_.run_dim] - dem_run;
            if (md_on_) [[unlikely]] MdSel(v, c);  // [d23c]
          }
        }
      };
      auto run_ok = [&](int i) ORT_FAST_LAMBDA_INLINE -> bool {
        if constexpr (kExt)  // [d23a]
          if (rtq != nullptr && !rtq[i]) [[unlikely]] return false;
        if constexpr (kExt) if (xl_on_ && !XlPos(i)) [[unlikely]] return false;  // [d24a]
        if constexpr (kPd) return (sm == nullptr || sm[i] <= room_run) &&
                                  (!md_on_ || MdPos(i));  // [d23c]
        if constexpr (kExt) return rtok == nullptr || rtok[rtr[i]];  // [d22c]
        return true;
      };
      int64_t best = kFastIlsInfinity;
      int best_v = -1;
      int best_pos = -1;
      bool best_fresh = false;
      ++stamp_;
      const int64_t* row_c = &d_.dist[static_cast<size_t>(c) * n];
      const int64_t* col_c =
          symmetric_ ? row_c : dt_base_[0] + static_cast<size_t>(c) * n;  // [d24c]
      // Lengths of the arcs leaving (lrow) and entering (lcol) c.
      const int64_t* lrow = nullptr;
      const int64_t* lcol = nullptr;
      // [patch md] lrow/lcol/lmv (and trow/tcol) are those of the length
      // (time) class of the route at hand; class 0 unless multi_len_
      // (multi_time_).
      const int64_t* lmv = lm;
      if constexpr (kHetero) {
        for (int cc = 0; cc < d_.num_cost_classes; ++cc) {
          rowp_[cc] = d_.dist.data() + nn * cc + static_cast<size_t>(c) * n;
          colp_[cc] = dt_base_[cc] + static_cast<size_t>(c) * n;  // [d24c]
        }
        if (d_.has_limit) {
          for (int lc = 0; lc < d_.num_len_classes; ++lc) {
            lrowp_[lc] = lm + nn * lc + static_cast<size_t>(c) * n;
            lcolp_[lc] = lt_base_[lc] + static_cast<size_t>(c) * n;  // [d24c]
          }
          lrow = lrowp_[0];
          lcol = lcolp_[0];
        }
      }
      // [patch bal] Global span lengths leaving (grow) / entering (gcol) c
      // for the route at hand (select_gs); gs_on when the route can become
      // the longest one, gbase = its length - the longest one.
      const int64_t* grow = nullptr;
      const int64_t* gcol = nullptr;
      const int64_t* gmv = nullptr;
      bool gs_on = false;
      int64_t gbase = 0;
      if constexpr (kGs) {
        for (int gc = 0; gc < d_.num_gs_classes; ++gc) {
          growp_[gc] = d_.gs.data() + nn * gc + static_cast<size_t>(c) * n;
          gcolp_[gc] = gt_base_[gc] + static_cast<size_t>(c) * n;  // [d24c]
        }
      }
      auto select_gs = [&](int v) ORT_FAST_LAMBDA_INLINE {
        if constexpr (kGs) {
          const int gc = d_.gs_class[v];
          grow = growp_[gc];
          gcol = gcolp_[gc];
          gmv = d_.gs.data() + nn * gc;
          gbase = glen_[v] - gmax_;
          gs_on = gbase + gub_[c] > 0;
        }
      };
      // Span cost of inserting c between prev and next (0 unless gs_on).
      auto gs_extra = [&](int prev, int next)
          ORT_FAST_LAMBDA_INLINE -> int64_t {
        if constexpr (kGs) {
          if (gs_on) {
            return GsExtra(gbase,
                           gcol[prev] + grow[next] - gmv[prev * n + next]);
          }
        }
        return 0;
      };
      // For a candidate whose arc delta beats `bound`: adds its span cost
      // (lazily, it is >= 0) and tells whether it still beats `bound`.
      auto gs_beats = [&](int64_t* delta, int64_t bound, int prev,
                          int next) ORT_FAST_LAMBDA_INLINE -> bool {
        if constexpr (kGs) {
          if (gs_on) {
            *delta += gs_extra(prev, next);
            return *delta < bound;
          }
        }
        return true;
      };
      // Times leaving (trow) and entering (tcol) c, window of c.
      const int64_t* trow = nullptr;
      const int64_t* tcol = nullptr;
      int64_t open_c = 0;
      int64_t close_c = 0;
      if constexpr (kTw) {
        for (int tc = 0; tc < d_.num_time_classes; ++tc) {
          trowp_[tc] = d_.tt.data() + nn * tc + static_cast<size_t>(c) * n;
          tcolp_[tc] = tt_base_[tc] + static_cast<size_t>(c) * n;  // [d24c]
        }
        trow = trowp_[0];
        tcol = tcolp_[0];
        open_c = d_.open[c];
        close_c = d_.close[c];
      }
      // [patch md] Selects the length / time rows of vehicle v.
      auto select_classes = [&](int v) ORT_FAST_LAMBDA_INLINE {
        if constexpr (kHetero) {
          if (multi_len_) {
            const int lc = d_.len_class[v];
            lrow = lrowp_[lc];
            lcol = lcolp_[lc];
            lmv = lm + nn * lc;
          }
        }
        if constexpr (kTw) {
          if (multi_time_) {
            const int tc = d_.time_class[v];
            trow = trowp_[tc];
            tcol = tcolp_[tc];
          }
        }
        select_gs(v);  // [patch bal]
      };
      // [patch] kExt: classes allowed for c; no new route at the limit.
      uint64_t cmask = ~uint64_t{0};
      bool can_open = true;
      if constexpr (kExt) {
        cmask = d_.class_mask[c];
        can_open = used_ < max_routes_;
        if (rt_on_ && !rt_alone_[c]) [[unlikely]] can_open = false;  // [d23a]
      }
      // [dot13] A visit whose same-vehicle group is partly routed goes to
      // that route only (no new route, no upgrade).
      int forced = -1;  // -2: first member of its group
      if constexpr (kExt) {
        if (!d_.grp.empty() && d_.grp[c] != 0) [[unlikely]] {
          forced = GroupRoute(c);
          if (forced >= 0) can_open = false;
          if (forced < 0) {
            if (grp_drop_[d_.grp[c] - 1] == rc_stamp_) {  // [dot17] group out
              dropped_now_.push_back(c);
              continue;
            }
            forced = -2;
            cmask &= GroupClassMask(c);
          }
        }
      }
      if constexpr (kExt) {  // [dot20] full disjunction, group left out
        if (dj_any_) [[unlikely]] {
          const int h = DjPre(c);
          if (h == 2) return false;
          if (h == 1) {
            dropped_now_.push_back(c);
            continue;
          }
          DjCompStart(ri);  // [dot20b]
        }
      }
      ScanFresh<kHetero, kTw, kExt, kTc, kBrk>(
          c, cmask, can_open, row_c, col_c, lrow, lcol, trow, tcol, open_c,
          close_c, select_classes, gs_extra, best, best_v, best_pos,
          best_fresh);
      int nfit = ScanCompact<kExt>(c, cmask);
      if (kExt && wa_on_) [[unlikely]] nfit = WaFilter(c, nfit, forced == -2);  // [d24b]
      if (forced != -1) [[unlikely]] nfit = KeepForced(c, forced, nfit);
      bool gaps = false;  // [dot12] window of c with gaps (cold copy)
      if constexpr (kTw) gaps = d_.Gaps(c);
      if (gaps) [[unlikely]] {
        if constexpr (kTw) {
          ScanRoutesGaps<kHetero, kTw, kTc, kBrk, kGs>(
              c, n, nfit, can_open, row_c, col_c, open_c, close_c, lrow, lcol,
              lmv, trow, tcol, gs_on, select_classes, select_run, run_ok,
              gs_extra, gs_beats, best, best_v, best_pos, best_fresh);
        }
      } else {
        ScanRoutes<kHetero, kTw, kTc, kBrk, kGs, false>(
            c, n, nfit, can_open, row_c, col_c, open_c, close_c, lrow, lcol,
            lmv, trow, tcol, gs_on, select_classes, select_run, run_ok,
            gs_extra, gs_beats, best, best_v, best_pos, best_fresh);
      }
      int up_w = -1;
      if constexpr (kHetero) {
        if (num_classes_ > 1 && forced == -1) {
          FindUpgradeInsertion<kTw, kPd, kTc, kBrk, kGs>(c, &best, &best_v,
                                                         &best_pos, &up_w);
        }
      }
      if (kExt && rl_on_) [[unlikely]] RlTryInsert<kTw, kTc>(c, best, best_v, best_pos, up_w);  // [d22c]
      if (kExt && rg_on_) [[unlikely]]  // [d25b] with a new refuel station
        RgTryInsert(c, nfit, can_open, cmask, best, best_v, best_pos, up_w, best_fresh);
      if constexpr (kExt) {  // [dot20b] cheapest member of a disjunction
        if (comp_end_ >= 0) [[unlikely]] {
          const int64_t r = DjCompStep(ri, best_v >= 0 ? best : kFastIlsInfinity);
          if (r == -2) return false;
          ri = static_cast<size_t>(r);
          continue;
        }
      }
      if constexpr (kExt) {
        if (ps_price_ > 0 && PsLater(c, best, best_v)) [[unlikely]] continue;  // [d25k]
        int64_t pc = d_.penalty[c];
        if (forced != -1) [[unlikely]] {  // [dot17] the group decides at once
          pc = forced >= 0 ? -1 : GroupPenalty(c);
        }
        if (dj_pc_) [[unlikely]] pc = uc_on_ ? UcPc(c, pc) : DjPc(c, pc);  // [dot20] [d25c]
        if (pc >= 0 && (best_v < 0 || best > pc ||
                        (forced == -2 && grp_init_drop_))) {
          if (forced == -2) grp_drop_[d_.grp[c] - 1] = rc_stamp_;
          if (dj_any_) [[unlikely]] DjDropped(c);  // [dot20]
          dropped_now_.push_back(c);
          continue;
        }
      }
      if (up_w >= 0) {
        MoveRouteToEmpty(best_v, up_w);
        best_v = up_w;
        best_fresh = false;
      }
      if (best_v < 0) return false;
      Touch(best_v);
      if constexpr (kExt) {
        if (dj_any_) [[unlikely]] DjTake(c);  // [dot20]
        used_ += seq_[best_v].empty();
        if (d_.has_allowed) rmask_[best_v] &= d_.class_mask[c];
        if (inc_) imask_[best_v] |= d_.ibit[c];  // [patch inc]
      }
      if (rl_on_ && rl_pick_ >= 0) [[unlikely]] {  // [d22c]
        RlApply(c, best_v, best_pos); continue;
      }
      if (rg_on_ && RgApply(best_v, best_fresh)) [[unlikely]] continue;  // [d25b]
      ScanApply<kHetero, kTw, kPd, kBrk, kGs>(c, n, best_v, best_pos,
                                             best_fresh, row_c, col_c, lrow,
                                             lcol, lmv, grow, gcol, gmv,
                                             select_classes, select_gs);
    }
    return true;
  }
