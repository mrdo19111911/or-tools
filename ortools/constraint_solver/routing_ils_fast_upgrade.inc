// Fragment of class FastSisrSearch (routing_ils_fast_search.inc):
// FindUpgradeInsertion.
  // Insertion of c into a route v that is moved to a fresh empty vehicle w of
  // another class (typically a bigger one when c does not fit v). Only routes
  // of the closest neighbors of c are tried. Updates best/best_v/best_pos and
  // sets *best_w when such a move is the best insertion so far.
  // kTw: time windows (trow/tcol: times leaving/entering c); w must then have
  // the same time range as v.
  // [patch md] The length / time matrices are those of w (lrowp_, trowp_...
  // set by RecreateScan); when w does not have the schedule of v, the times of
  // route v under w are computed once, when first needed.
  // [patch pd] kPd: running load checked position by position (c is not a
  // pair visit).
  // [patch soft] kTc: time costs (route v under w, exact for the insertion
  // positions whose lower bound beats *best).
  // [patch brk] kBrk: exact break check (schedule of route v under w).
  // [patch bal] kGs: global span of route v under w with c (growp_ / gcolp_
  // set by RecreateScan).
  template <bool kTw, bool kPd = false, bool kTc = false, bool kBrk = false,
            bool kGs = false>
  void FindUpgradeInsertion(int c, int64_t* best, int* best_v, int* best_pos,
                            int* best_w) {
    const bool mtw = d_.has_mtw;  // [dot12] (in a register)
    const int n = d_.m + 1;
    const size_t nn = static_cast<size_t>(n) * n;
    const int nd = d_.num_dims;
    const int64_t* dem_c = &d_.demand[static_cast<size_t>(c) * nd];
    const std::vector<int>& adj = d_.neighbors[c];
    const int lim = std::min<int>(kFastIlsUpgradeNeighbors, adj.size());
    for (int j = 0; j < lim; ++j) {
      const int v = route_of_[adj[j]];
      if (v < 0 || class_stamp_[v] == stamp_) continue;
      class_stamp_[v] = stamp_;
      const std::vector<int>& s = seq_[v];
      const int len = s.size();
      if (len == 0 || Pinned(v)) continue;  // [dot14]
      // [patch inc] Incompatible visit types on route v.
      if (inc_ && (d_.ibad[c] & imask_[v]) != 0) continue;
      const char* rtu = nullptr;  // [d23a] gaps of route v for c
      if (rt_on_) [[unlikely]] rtu = RtSel(v, c, rt_oku_);
      const int cls_v = d_.vehicle_class[v];
      int64_t cur = d_.fixed[v] + CostUnder(v, d_.cost_class[v]);
      if constexpr (kTc) cur += tcost_[v];
      if (fd_on_ && FdUpSkip(v, cur, *best)) continue;  // [d24d]
      for (int cls = 0; cls < num_classes_; ++cls) {
        if (cls == cls_v ||
            empty_idx_[cls] >= static_cast<int>(empties_[cls].size())) {
          continue;
        }
        // [patch lifo] Same vehicle but for the pair order: c (outside
        // pairs) fits there iff it fits route v as it is.
        if (d_.mixed_pol && d_.class_base[cls] == d_.class_base[cls_v]) {
          continue;
        }
        const int w = empties_[cls][empty_idx_[cls]];
        // [d24d] Many classes: the cost bound first (O(1) with cost
        // families), the feasibility checks only for the classes passing it.
        if (fd_on_ && d_.fixed[w] + CostUnder(v, d_.cost_class[w]) - cur >=
                          *best) {
          continue;
        }
        bool ok = true;
        for (int k = 0; k < nd; ++k) {
          ok &= load_[v * nd + k] + dem_c[k] <= d_.capacity[w * nd + k];
        }
        if (d_.has_allowed) {
          ok = ok && ((rmask_[v] & d_.class_mask[c]) >> d_.md.cbit[cls]) & 1;  // [d23c]
          if (wa_on_ && ok) [[unlikely]] ok = WaVeh(c, w) && WaRoute(v, w);  // [d24b]
        }
        if constexpr (kTw) ok = ok && !tbad_[v];
        if (rl_on_) [[unlikely]] ok = ok && RlUpFits(v, w, c);  // [d22c]
        if (rg_on_ && ok && d_.fixed[w] + CostUnder(v, d_.cost_class[w]) - cur >= *best) continue;  // [d25d]
        if (xl_on_) [[unlikely]] ok = ok && XlUpSel(v, w, c);  // [d24a]
        // [patch pd] Running load: whole route, then per position below.
        const int64_t* sm = nullptr;
        int64_t room_run = 0;
        if constexpr (kPd) {
          if (run_) {
            const int64_t cap_r = d_.capacity[w * nd + d_.run_dim];
            sm = smax_[v].data();
            room_run = cap_r - dem_c[d_.run_dim];
            ok = ok && sm[0] <= cap_r;
            if (md_on_) [[unlikely]] ok = ok && MdUpSel(v, w, c);  // [d23c2]
          }
          ok = ok && PolicyFits(v, w);  // [patch lifo] c is not in a pair
        }
        if (!ok) continue;
        const int cc_w = d_.cost_class[w];
        const int64_t base = d_.fixed[w] + CostUnder(v, cc_w) - cur;
        if (base >= *best) continue;
        const bool limited = d_.limit[w] < kFastIlsInfinity;
        const int64_t* lrow = nullptr;
        const int64_t* lcol = nullptr;
        const int64_t* lm = nullptr;
        int64_t room = 0;
        if (limited) {
          const int lc = d_.len_class[w];
          lrow = lrowp_[lc];
          lcol = lcolp_[lc];
          lm = d_.len.data() + nn * lc;
          room = d_.limit[w] - RouteLenFor(v, w);
          if (room < 0) continue;
        }
        const int64_t* trow = nullptr;
        const int64_t* tcol = nullptr;
        const int64_t* es = nullptr;
        const int64_t* ls = nullptr;
        bool times_ready = true;
        // [patch brk] Break schedule of route v under w (if w has breaks).
        const bool wbrk = kBrk && BrkOf(w) != nullptr;
        const std::vector<int64_t>* pbE = nullptr;
        const std::vector<int64_t>* pbL = nullptr;
        const std::vector<int>* pbR = nullptr;
        if constexpr (kTw) {
          const int tc = d_.time_class[w];
          trow = trowp_[tc];
          tcol = tcolp_[tc];
          if (SameTimes(v, w)) {
            es = es_[v].data();
            ls = ls_[v].data();
            if (wbrk) {
              pbE = &bE_[v];
              pbL = &bL_[v];
              pbR = &bR_[v];
            }
          } else {
            times_ready = false;
          }
        }
        const int64_t* rc = rowp_[cc_w];
        const int64_t* cl = colp_[cc_w];
        const int64_t* dm = d_.Dist(cc_w);
        // [patch soft] Time cost of route v under w (once, when needed).
        bool tc_ready = false;
        int64_t tc_w = 0;
        int64_t wlo_w = 0;
        const int64_t* ttw = kTc ? d_.Tt(d_.time_class[w]) : nullptr;
        // [patch bal] Length of route v under w minus the longest one.
        bool gs_on = false;
        int64_t gbase = 0;
        const int64_t* grow = nullptr;
        const int64_t* gcol = nullptr;
        const int64_t* gmw = nullptr;
        if constexpr (kGs) {
          gbase = GsLenFor(v, w) - gmax_;
          gs_on = gbase + gub_[c] > 0;
          const int gc = d_.gs_class[w];
          grow = growp_[gc];
          gcol = gcolp_[gc];
          gmw = d_.Gs(gc);
        }
        int prev = 0;
        for (int i = 0; i <= len; ++i) {
          const int next = i < len ? s[i] : 0;
          bool run_ok = true;
          if constexpr (kPd) run_ok = sm == nullptr || sm[i] <= room_run;
          if (md_on_ && run_ok && sm != nullptr) [[unlikely]] run_ok = MdPos(i);  // [d23c2]
          if (rtu != nullptr && !rtu[i]) [[unlikely]] run_ok = false;  // [d23a]
          if (xl_on_ && run_ok &&  // [d24a] [d25d] cost first
              (!rg_on_ || base + cl[prev] + rc[next] - dm[prev * n + next] < *best)) [[unlikely]] {
            run_ok = XlGap(i, prev, next);
          }
          if (run_ok && (!limited ||
                         lcol[prev] + lrow[next] - lm[prev * n + next] <= room)) {
            int64_t delta = base + cl[prev] + rc[next] - dm[prev * n + next];
            if constexpr (kGs) {
              if (gs_on && delta < *best) {
                delta += GsExtra(gbase, gcol[prev] + grow[next] -
                                            gmw[prev * n + next]);
              }
            }
            bool time_ok = true;
            if constexpr (kTw) {
              if (delta < *best) {
                if (!times_ready) {
                  times_ready = true;
                  // Route v infeasible for w: no insertion at all.
                  if (ComputeTimes(s, w, &ues_, &uls_)) break;
                  es = ues_.data();
                  ls = uls_.data();
                  if constexpr (kBrk) {
                    if (wbrk) {
                      if (!BreakTimes(s.data(), len, w, &ubE_, &ubL_, &ubR_)) {
                        break;
                      }
                      pbE = &ubE_;
                      pbL = &ubL_;
                      pbR = &ubR_;
                    }
                  }
                }
                const int64_t ec = d_.UpIf(mtw, c, std::max(es[i] + tcol[prev], d_.open[c]));
                time_ok = ec <= d_.close[c] && ec + trow[next] <= ls[i + 1];
                if (time_ok && stn_on_) time_ok = StnInsAt(s, w, ls, i, c);  // [c21]
                if (time_ok && tdt_on_) time_ok = TdtInsAt(s, w, es, ls, i, c);  // [d22a]
                if (time_ok && dep_on_) time_ok = DepInsAt(s, w, es, ls, i, c);  // [d23d]
                if constexpr (kBrk) {
                  if (time_ok && wbrk) {
                    time_ok = BreakInsertOk(*pbE, *pbL, *pbR, w, i, prev, c,
                                            next) &&
                              BdInsOk(s, w, i, c);  // [dot15]
                  }
                }
                if constexpr (kTc) {
                  if (time_ok) {
                    if (!tc_ready) {
                      tc_ready = true;
                      if (SameTimeCost(v, w)) {
                        tc_w = tcost_[v];
                        wlo_w = twlo_[v];
                      } else {
                        const TimeCost t = TimeCostOf(s.data(), len, w);
                        tc_w = t.cost;
                        wlo_w = t.wlo;
                      }
                    }
                    const int64_t dt =
                        tcol[prev] + trow[next] - ttw[prev * n + next];
                    const int64_t lb =
                        delta + tc_w -
                        TimeDropBound(tc_w, wlo_w, d_.wage[w], dt, dt >= 0) +
                        d_.late[c] * std::max<int64_t>(0, ec - d_.soft[c]);
                    if (lb < *best) {
                      delta += TimeCostInserted(v, w, i, c);
                    } else {
                      time_ok = false;
                    }
                  }
                }
              }
            }
            if (delta < *best && time_ok) {
              *best = delta;
              *best_v = v;
              *best_pos = i;
              *best_w = w;
            }
          }
          prev = next;
        }
      }
    }
  }
