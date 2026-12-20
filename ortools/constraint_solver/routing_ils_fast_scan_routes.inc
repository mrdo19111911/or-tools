// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): RecreateScan
// pieces ScanCompact, ScanRoutes.
  // RecreateScan: compacts into fit_ the routes that may take c (room;
  // kExt: allowed classes, [patch inc] visit types). Returns their number.
  template <bool kExt>
  ORT_FAST_INLINE int ScanCompact(int c, uint64_t cmask) {
    // Branch-free compaction of the routes with enough room.
    int nfit = 0;
    if constexpr (kExt) {
      const int* vcls = d_.vehicle_class.data();
      if (inc_) {
        // [patch inc] Routes holding a type incompatible with c are cut
        // before their positions are scanned (emptied routes: mask 0).
        const uint64_t bad_c = d_.ibad[c];
        const uint64_t* im = imask_.data();
        for (const int v : active_) {
          fit_[nfit] = v;
          nfit += FitsFlag(v, c) &
                  static_cast<int>((cmask >> vcls[v]) & 1) &
                  static_cast<int>((bad_c & im[v]) == 0);
        }
        for (const int v : opened_) {
          fit_[nfit] = v;
          nfit += FitsFlag(v, c) &
                  static_cast<int>((cmask >> vcls[v]) & 1) &
                  static_cast<int>((bad_c & im[v]) == 0);
        }
      } else {
        for (const int v : active_) {
          fit_[nfit] = v;
          nfit += FitsFlag(v, c) & static_cast<int>((cmask >> vcls[v]) & 1);
        }
        for (const int v : opened_) {
          fit_[nfit] = v;
          nfit += FitsFlag(v, c) & static_cast<int>((cmask >> vcls[v]) & 1);
        }
      }
    } else {
      for (const int v : active_) {
        fit_[nfit] = v;
        nfit += FitsFlag(v, c);
      }
      for (const int v : opened_) {
        fit_[nfit] = v;
        nfit += FitsFlag(v, c);
      }
    }
    return nfit;
  }

  // [dot12] ScanRoutes for a visit c with gaps in its window (kMtw: start of
  // c rounded up into its domain, Up). Out of line, so that the inlined copy
  // for visits without gaps keeps the code it had before.
  template <bool kHetero, bool kTw, bool kTc, bool kBrk, bool kGs, class... A>
  ORT_FAST_COLD void ScanRoutesGaps(A&... a) {
    ScanRoutes<kHetero, kTw, kTc, kBrk, kGs, true>(a...);
  }

  // RecreateScan: best insertion of c into the nfit routes of fit_ (lambdas,
  // row / column pointers and best* are those of RecreateScan).
  template <bool kHetero, bool kTw, bool kTc, bool kBrk, bool kGs, bool kMtw,
            class FSel, class FRun, class FRunOk, class FGsExtra,
            class FGsBeats>
  ORT_FAST_INLINE void ScanRoutes(
      int c, int n, int nfit, bool can_open, const int64_t* row_c,
      const int64_t* col_c, int64_t open_c, int64_t close_c,
      const int64_t*& lrow, const int64_t*& lcol, const int64_t*& lmv,
      const int64_t*& trow, const int64_t*& tcol, const bool& gs_on,
      const FSel& select_classes, const FRun& select_run, const FRunOk& run_ok,
      const FGsExtra& gs_extra, const FGsBeats& gs_beats, int64_t& best,
      int& best_v, int& best_pos, bool& best_fresh) {
    // [dot16] kBrk: interbreak checks deferred (bdq_, BdResolve); bord: the
    // candidates queued before the current best (they win ties).
    size_t bord = 0;
    if constexpr (kBrk) bdq_.clear();
    for (int f = 0; f < nfit; ++f) {
      const int v = fit_[f];
      const std::vector<int>& s = seq_[v];
      const int len = s.size();
      const int64_t* rc = row_c;
      const int64_t* cl = col_c;
      bool limited = false;
      if constexpr (kHetero) {
        select_classes(v);
        rc = rowp_[d_.cost_class[v]];
        cl = colp_[d_.cost_class[v]];
        limited = d_.limit[v] < kFastIlsInfinity;
      }
      select_run(v);
      if (len == 0) {  // emptied by the ruin
        if (!can_open) continue;
        if (limited && lcol[0] + lrow[0] > d_.limit[v]) continue;
        if constexpr (kTw) {
          const int64_t ec = d_.UpT<kMtw>(c, std::max(d_.tstart[v] + tcol[0], open_c));
          if (ec > close_c || ec + trow[0] > d_.tend[v]) continue;
          if (SubOn(v) && !SpanFits(&c, 1, v)) continue;  // [dot13]
          if (tdt_on_ && !TdtFits1(v, c)) continue;  // [d22a]
        }
        if (Blink()) continue;
        int64_t delta = d_.fixed[v] + cl[0] + rc[0] + gs_extra(0, 0);
        if constexpr (kTc) {
          if (delta < best) delta += TimeCostOf(&c, 1, v).cost;
        }
        if constexpr (kBrk) {
          if (delta < best && BrkOf(v) != nullptr &&
              !SingleBreakFits(v, c)) {
            continue;
          }
        }
        if (delta < best) {
          best = delta;
          best_v = v;
          best_pos = 0;
          best_fresh = false;
          if constexpr (kBrk) bord = bdq_.size();
        }
        continue;
      }
      const int64_t* arc = arc_[v].data();
      const int* sp = s.data();
      const int i0 = lk_[v];  // [dot14] insertions after the locked visits
      if constexpr (kTw) {
        // Cost first, then the O(1) window check (and the length check).
        const int64_t* es = es_[v].data();
        const int64_t* ls = ls_[v].data();
        const int64_t room = limited ? d_.limit[v] - rlen_[v] : 0;
        const bool vsub = SubOn(v);  // [dot13] O(1) duration limit check
        if constexpr (kTc) {
          // [patch soft] Exact time cost (O(len)) for the feasible
          // positions whose lower bound beats the best insertion.
          const int64_t tc_v = tcost_[v];
          const int64_t wlo_v = twlo_[v];
          const int64_t wage_v = d_.wage[v];
          const int64_t late_c = d_.late[c];
          const int64_t soft_c = d_.soft[c];
          const int64_t* ttv = d_.Tt(d_.time_class[v]);
          int prev = i0 > 0 ? sp[i0 - 1] : 0;
          for (int i = i0; i <= len; ++i) {
            const int next = i < len ? sp[i] : 0;
            if (!Blink()) {
              int64_t delta = cl[prev] + rc[next] - arc[i];
              if (delta - tc_v < best) {
                const int64_t ec = d_.UpT<kMtw>(c, std::max(es[i] + tcol[prev], open_c));
                if (ec <= close_c && ec + trow[next] <= ls[i + 1] &&
                    run_ok(i) &&
                    (!limited ||
                     lcol[prev] + lrow[next] - lmv[prev * n + next] <= room) &&
                    (!vsub || SpanInsertOk(v, i, c, prev, next, tcol[prev],
                                           trow[next]))) {
                  if constexpr (kGs) delta += gs_extra(prev, next);  // [dot12]
                  const int64_t dt = tcol[prev] + trow[next] - ttv[prev * n + next];
                  const int64_t lb =
                      delta - TimeDropBound(tc_v, wlo_v, wage_v, dt, dt >= 0) +
                      late_c * std::max<int64_t>(0, ec - soft_c);
                  if (lb < best &&
                      (!kBrk || BrkOf(v) == nullptr ||  // [dot12]
                       (BreakInsertOk(bE_[v], bL_[v], bR_[v], v, i, prev, c,
                                      next) &&
                        (!vsub || BrkSpanInsOk(v, i, c))))) {  // [dot18b]
                    const int64_t exact =
                        delta + TimeCostInserted(v, v, i, c) - tc_v;
                    if (exact < best) {
                      best = exact;
                      best_v = v;
                      best_pos = i;
                      best_fresh = false;
                    }
                  }
                }
              }
            }
            prev = next;
          }
          continue;
        }
        // [patch brk] Exact break check after the O(1) one.
        const bool vbrk = kBrk && BrkOf(v) != nullptr;
        // [dot16] interbreak rule, [dot18b] duration limit: lazy checks.
        const bool vbd = vbrk && (BrkOf(v)->xlim >= 0 || vsub);
        int prev = i0 > 0 ? sp[i0 - 1] : 0;
        for (int i = i0; i <= len; ++i) {
          const int next = i < len ? sp[i] : 0;
          if (!Blink()) {
            int64_t delta = cl[prev] + rc[next] - arc[i];
            if (delta < best && gs_beats(&delta, best, prev, next)) {
              const int64_t ec = d_.UpT<kMtw>(c, std::max(es[i] + tcol[prev], open_c));
              if (ec <= close_c && ec + trow[next] <= ls[i + 1] &&
                  run_ok(i) &&
                  (!limited ||
                   lcol[prev] + lrow[next] - lmv[prev * n + next] <= room)) {
                if (vbd) {
                  bdq_.push_back({delta, static_cast<int>(bdq_.size()), v, i});
                } else if ((!vbrk || BreakInsertOk(bE_[v], bL_[v], bR_[v], v,
                                                   i, prev, c, next)) &&
                           (!vsub || SpanInsertOk(v, i, c, prev, next,
                                                  tcol[prev], trow[next])) &&
                           (!stn_on_ || StnInsAt(s, v, ls, i, c)) &&  // [c21]
                           (!tdt_on_ || TdtInsAt(s, v, es, ls, i, c))) {  // [d22a]
                  best = delta;
                  best_v = v;
                  best_pos = i;
                  best_fresh = false;
                  if constexpr (kBrk) bord = bdq_.size();
                }
              }
            }
          }
          prev = next;
        }
        continue;
      }
      if (limited) {
        const int64_t room = d_.limit[v] - rlen_[v];
        int prev = i0 > 0 ? sp[i0 - 1] : 0;
        for (int i = i0; i <= len; ++i) {
          const int next = i < len ? sp[i] : 0;
          if (!Blink() && run_ok(i) &&
              lcol[prev] + lrow[next] - lmv[prev * n + next] <= room) {
            int64_t delta = cl[prev] + rc[next] - arc[i];
            if (delta < best && gs_beats(&delta, best, prev, next)) {
              best = delta;
              best_v = v;
              best_pos = i;
              best_fresh = false;
            }
          }
          prev = next;
        }
        continue;
      }
      if (blink_left_ > len) {
        // No blink in this route: tight loop.
        blink_left_ -= len + 1;
        int64_t lb = best;
        int li = -1;
        int prev = i0 > 0 ? sp[i0 - 1] : 0;
        for (int i = i0; i < len; ++i) {
          const int next = sp[i];
          const int64_t delta = cl[prev] + rc[next] - arc[i];
          const bool b = (delta < lb) & run_ok(i);
          lb = b ? delta : lb;
          li = b ? i : li;
          prev = next;
        }
        const int64_t delta = cl[prev] + rc[0] - arc[len];
        if (delta < lb && run_ok(len)) {
          lb = delta;
          li = len;
        }
        if constexpr (kGs) {
          // [patch bal] The span cost is >= 0: if it is 0 at the cheapest
          // position, that position is the best one; otherwise all the
          // positions beating the best one so far get their span cost.
          if (li >= 0 && gs_on &&
              gs_extra(li > 0 ? sp[li - 1] : 0, li < len ? sp[li] : 0) >
                  0) {
            lb = best;
            li = -1;
            int p2 = i0 > 0 ? sp[i0 - 1] : 0;
            for (int i = i0; i <= len; ++i) {
              const int next = i < len ? sp[i] : 0;
              int64_t d2 = cl[p2] + rc[next] - arc[i];
              if (d2 < lb && run_ok(i)) {
                d2 += gs_extra(p2, next);
                if (d2 < lb) {
                  lb = d2;
                  li = i;
                }
              }
              p2 = next;
            }
          }
        }
        if (li >= 0) {
          best = lb;
          best_v = v;
          best_pos = li;
          best_fresh = false;
        }
        continue;
      }
      int prev = i0 > 0 ? sp[i0 - 1] : 0;
      for (int i = i0; i <= len; ++i) {
        const int next = i < len ? sp[i] : 0;
        if (!Blink() && run_ok(i)) {
          int64_t delta = cl[prev] + rc[next] - arc[i];
          if (delta < best && gs_beats(&delta, best, prev, next)) {
            best = delta;
            best_v = v;
            best_pos = i;
            best_fresh = false;
          }
        }
        prev = next;
      }
    }
    if constexpr (kBrk) {
      if (!bdq_.empty()) BdResolve(c, bord, best, best_v, best_pos, best_fresh);
    }
  }
