// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): RecreateScan
// pieces ScanFresh, ScanApply.
  // RecreateScan: insertion of c into a fresh empty vehicle of each class
  // (lambdas, row / column pointers and best* are those of RecreateScan).
  template <bool kHetero, bool kTw, bool kExt, bool kTc, bool kBrk, class FSel,
            class FGsExtra>
  ORT_FAST_INLINE void ScanFresh(
      int c, uint64_t cmask, bool can_open, const int64_t* row_c,
      const int64_t* col_c, const int64_t*& lrow, const int64_t*& lcol,
      const int64_t*& trow, const int64_t*& tcol, int64_t open_c,
      int64_t close_c, const FSel& select_classes, const FGsExtra& gs_extra,
      int64_t& best, int& best_v, int& best_pos, bool& best_fresh) {
    if (fd_on_ && !xc_on_) [[unlikely]] {  // [d24d] routing_ils_fast_fd.inc
      FdScanFresh<kTw, kExt>(c, cmask, can_open, best, best_v, best_pos,
                             best_fresh);
      if (kExt && op_try_ && best_v >= 0) best = OpPrice(best, c);  // [d25h]
      return;
    }
    const bool mtw = d_.has_mtw;  // [dot12] (in a register)
    for (int cls = 0; cls < num_classes_ && can_open; ++cls) {
      if (empty_idx_[cls] >= static_cast<int>(empties_[cls].size())) continue;
      if constexpr (kExt) {
        if (!((cmask >> d_.md.cbit[cls]) & 1)) continue;  // [d23c]
        if (wa_on_ && !WaCls(c, cls)) [[unlikely]] continue;  // [d24b]
      }
      const int v = empties_[cls][empty_idx_[cls]];
      const int64_t* rc = row_c;
      const int64_t* cl = col_c;
      if constexpr (kHetero) {
        select_classes(v);
        if (d_.limit[v] < kFastIlsInfinity &&
            lcol[0] + lrow[0] > d_.limit[v]) {
          continue;
        }
        if constexpr (kTw) {
          const int64_t ec = d_.UpIf(mtw, c, std::max(d_.tstart[v] + tcol[0], open_c));
          if (ec > close_c || ec + trow[0] > d_.tend[v]) continue;
          if (SubOn(v) && !SpanFits(&c, 1, v)) continue;  // [dot13]
        }
        rc = rowp_[d_.cost_class[v]];
        cl = colp_[d_.cost_class[v]];
      }
      if (!Fits(v, c) || Blink()) continue;
      if (tdt_on_ && !TdtFits1(v, c)) continue;  // [d22a]
      if (dep_on_ && !DepFits1(v, c)) continue;  // [d23d]
      if (xl_on_ && !XlFits1(v, c)) [[unlikely]] continue;  // [d24a]
      int64_t delta = d_.fixed[v] + cl[0] + rc[0] + gs_extra(0, 0);
      if (xc_on_) [[unlikely]] delta += XcBias(v, 0) + RgBias(v, c);  // [d23b] [d25b]
      if constexpr (kTc) {
        if (delta < best) delta += TimeCostOf(&c, 1, v).cost;
      }
      if constexpr (kBrk) {
        if (delta < best && BrkOf(v) != nullptr && !SingleBreakFits(v, c)) {
          continue;
        }
      }
      if (delta < best) {
        best = delta;
        best_v = v;
        best_pos = 0;
        best_fresh = true;
      }
    }
    if (kExt && op_try_ && best_v >= 0) [[unlikely]] best = OpPrice(best, c);  // [d25h]
  }

  // RecreateScan: inserts c at position best_pos of route best_v (best_fresh:
  // a fresh empty vehicle) and updates the route data.
  template <bool kHetero, bool kTw, bool kPd, bool kBrk, bool kGs, class FSel,
            class FSelGs>
  ORT_FAST_INLINE void ScanApply(
      int c, int n, int best_v, int best_pos, bool best_fresh,
      const int64_t* row_c, const int64_t* col_c, const int64_t*& lrow,
      const int64_t*& lcol, const int64_t*& lmv, const int64_t*& grow,
      const int64_t*& gcol, const int64_t*& gmv, const FSel& select_classes,
      const FSelGs& select_gs) {
    {
      const int64_t* rc = row_c;
      const int64_t* cl = col_c;
      if constexpr (kHetero) {
        rc = rowp_[d_.cost_class[best_v]];
        cl = colp_[d_.cost_class[best_v]];
      }
      std::vector<int>& bs = seq_[best_v];
      std::vector<int64_t>& ba = arc_[best_v];
      const int len = bs.size();
      const int prev = best_pos > 0 ? bs[best_pos - 1] : 0;
      const int next = best_pos < len ? bs[best_pos] : 0;
      if (len == 0) {
        ba.assign({cl[0], rc[0]});
      } else {
        ba[best_pos] = cl[prev];
        ba.insert(ba.begin() + best_pos + 1, rc[next]);
      }
      if constexpr (kHetero) {
        if (d_.has_limit) {
          select_classes(best_v);
          rlen_[best_v] += lcol[prev] + lrow[next] - lmv[prev * n + next];
        }
        if constexpr (kGs) {  // [patch bal]
          select_gs(best_v);
          glen_[best_v] =
              d_.gs_is_len
                  ? rlen_[best_v]
                  : glen_[best_v] + gcol[prev] + grow[next] -
                        gmv[prev * n + next];
          gmax_ = std::max(gmax_, glen_[best_v]);
        }
        int64_t* cs = &csum_[static_cast<size_t>(best_v) * ncs_];
        if (fam_mode_) {
          // [patch md] Arcs between customers only.
          for (int f = 0; f < ncs_; ++f) {
            const int cc = d_.family_rep[f];
            cs[f] += (prev != 0 ? colp_[cc][prev] : 0) +
                     (next != 0 ? rowp_[cc][next] : 0) -
                     (prev != 0 && next != 0 ? d_.Dist(cc)[prev * n + next]
                                             : 0);
          }
        } else {
          for (int cc = 0; cc < d_.num_cost_classes; ++cc) {
            cs[cc] += colp_[cc][prev] + rowp_[cc][next] -
                      d_.Dist(cc)[prev * n + next];
          }
        }
      }
      bs.insert(bs.begin() + best_pos, c);
      if (xl_on_) [[unlikely]] XlDirty(best_v);  // [d24a]
      if constexpr (kBrk) {
        RebuildTimesInserted(best_v, best_pos);  // [patch brk]
      } else if constexpr (kTw) {
        RebuildTimes(best_v);
      }
      if constexpr (kPd) {
        if (run_) RebuildLoads(best_v);
        if (pol_) {
          // [patch lifo] c is outside pairs: the gap after it gets the
          // labels of the gap it was inserted at.
          std::vector<PolLab>& lab = lab_[best_v];
          const PolLab x = lab[best_pos];
          lab.insert(lab.begin() + best_pos + 1, x);
        }
      }
    }
    route_of_[c] = best_v;
    for (int k = 0; k < d_.num_dims; ++k) {
      load_[best_v * d_.num_dims + k] += d_.demand[c * d_.num_dims + k];
    }
    if (rl_on_) [[unlikely]] RlRebuild(best_v);  // [d22c]
    if (best_fresh) {
      opened_.push_back(best_v);
      ++empty_idx_[d_.vehicle_class[best_v]];
    }
  }
