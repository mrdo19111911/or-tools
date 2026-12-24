// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [patch pd]
// InsertPairEval.
  // [patch pd] Scan of route v by InsertPair (fresh: a fresh empty vehicle):
  // improves best / best_v / best_i / best_j / best_fresh with the feasible
  // insertions of the pair (p, q) into v. Not inlined (three call sites).
  template <bool kTw, bool kTc, bool kBrk, bool kGs, bool kPol>
  void InsertPairEval(int v, bool fresh, int p, int q, int n, int nd, int rk,
                      uint64_t cmask, bool can_open, int64_t dem_p_run,
                      int64_t pair_run, uint64_t pair_bad, int64_t& best,
                      int& best_v, int& best_i, int& best_j, bool& best_fresh) {
    const bool mtw = d_.has_mtw;  // [dot12] (in a register)
    if (!((cmask >> d_.md.vbit[v]) & 1)) return;  // [d23c]
    if (wa_on_ && !WaVeh2(p, q, v)) [[unlikely]] return;  // [d24b]
    if (inc_ && (pair_bad & imask_[v]) != 0) return;
    for (int k = 0; k < nd; ++k) {
      if (k == rk) continue;
      if (load_[v * nd + k] + d_.demand[static_cast<size_t>(p) * nd + k] +
              d_.demand[static_cast<size_t>(q) * nd + k] >
          d_.capacity[v * nd + k]) {
        return;
      }
    }
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    if (len == 0 && !can_open) return;
    const int64_t* dm = d_.Dist(d_.cost_class[v]);
    const bool limited = d_.has_limit && d_.limit[v] < kFastIlsInfinity;
    const int64_t* lmv = limited ? d_.Len(d_.len_class[v]) : nullptr;
    const int64_t room = limited ? d_.limit[v] - rlen_[v] : 0;
    const int64_t* tt = nullptr;
    const int64_t* es = nullptr;
    const int64_t* ls = nullptr;
    if constexpr (kTw) {
      tt = d_.Tt(d_.time_class[v]);
      es = es_[v].data();
      ls = ls_[v].data();
    }
    const int64_t* rl = run_ ? rl_[v].data() : nullptr;
    const int64_t* sm = run_ ? smax_[v].data() : nullptr;
    const int64_t cap_r = run_ ? d_.capacity[v * nd + rk] : 0;
    if (run_ && dem_p_run > cap_r && !d_.stock) return;  // [d25e]
    int64_t base = len == 0 ? d_.fixed[v] : 0;
    if (len == 0 && op_try_) [[unlikely]] base -= OpPairCut(v, p, q);  // [d25h]
    // [patch lifo] Pair order of vehicle v (0: any; see RebuildPolicy).
    const int pol = kPol ? d_.policy[v] : 0;
    const PolLab* plab = pol != 0 ? lab_[v].data() : nullptr;
    // [patch brk] Break schedule of route v (pickup state at gap i, then
    // advanced lazily through the visits up to the delivery gap).
    const FastIlsBreaks* br = kBrk ? BrkOf(v) : nullptr;
    const bool vbrk = br != nullptr;
    const int bk = vbrk ? br->nb + 1 : 0;
    const int64_t* bsv = vbrk ? br->svc.data() : nullptr;
    // [patch soft] Largest drop of the time cost (0 without time costs).
    int64_t red = 0;
    int64_t wlo_v = 0;
    int64_t wage_v = 0;
    if constexpr (kTc) {
      red = tcost_[v];
      wlo_v = twlo_[v];
      wage_v = d_.wage[v];
      pd_dpt_.resize(len + 1);
      pd_dqt_.resize(len + 1);
      for (int g = 0; g <= len; ++g) {
        const int a = g > 0 ? s[g - 1] : 0;
        const int b = g < len ? s[g] : 0;
        pd_dpt_[g] = tt[a * n + p] + tt[p * n + b] - tt[a * n + b];
        pd_dqt_[g] = tt[a * n + q] + tt[q * n + b] - tt[a * n + b];
      }
    }
    // Exact total of a feasible candidate (pickup at gap i, delivery at
    // gap j, earliest starts ep / ed, time detour dt), kFastIlsInfinity
    // when its lower bound does not beat best.
    auto total_of = [&](int64_t arc_cost, int i, int j, int64_t ep,
                        int64_t ed, int64_t dt, bool nonneg) -> int64_t {
      if constexpr (!kTc) {
        return arc_cost;
      } else {
        const int64_t lbt =
            arc_cost - TimeDropBound(red, wlo_v, wage_v, dt, nonneg) +
            d_.late[p] * std::max<int64_t>(0, ep - d_.soft[p]) +
            d_.late[q] * std::max<int64_t>(0, ed - d_.soft[q]);
        if (lbt >= best) return kFastIlsInfinity;
        return arc_cost + TimeCostInserted(v, v, i, p, j, q) - red;
      }
    };
    pd_dp_.resize(len + 1);
    pd_dq_.resize(len + 1);
    pd_suf_.resize(len + 2);
    if (limited) {
      pd_dpl_.resize(len + 1);
      pd_dql_.resize(len + 1);
    }
    for (int g = 0; g <= len; ++g) {
      const int a = g > 0 ? s[g - 1] : 0;
      const int b = g < len ? s[g] : 0;
      pd_dp_[g] = dm[a * n + p] + dm[p * n + b] - dm[a * n + b];
      pd_dq_[g] = dm[a * n + q] + dm[q * n + b] - dm[a * n + b];
      if (limited) {
        pd_dpl_[g] = lmv[a * n + p] + lmv[p * n + b] - lmv[a * n + b];
        pd_dql_[g] = lmv[a * n + q] + lmv[q * n + b] - lmv[a * n + b];
      }
    }
    pd_suf_[len + 1] = kFastIlsInfinity;
    for (int g = len; g >= 0; --g) {
      pd_suf_[g] = std::min(pd_dq_[g], pd_suf_[g + 1]);
    }
    // [patch bal] Global span length deltas (only near the longest route).
    bool gs_on = false;
    int64_t gbase = 0;
    const int64_t* gmv = nullptr;
    if constexpr (kGs) {
      gbase = glen_[v] - gmax_;
      gs_on = gbase + gub_[p] + gub_[q] > 0;
      gmv = d_.Gs(d_.gs_class[v]);
    }
    // Length added by visit x at gap g (computed lazily).
    auto gs_gap = [&](int x, int g) -> int64_t {
      const int a = g > 0 ? s[g - 1] : 0;
      const int b = g < len ? s[g] : 0;
      return gmv[a * n + x] + gmv[x * n + b] - gmv[a * n + b];
    };
    for (int i = lk_[v]; i <= len; ++i) {  // [dot14] after the locks
      if (Blink()) continue;
      const int a = i > 0 ? s[i - 1] : 0;
      const int b = i < len ? s[i] : 0;
      const int64_t cost_ii =
          base + dm[a * n + p] + dm[p * n + q] + dm[q * n + b] - dm[a * n + b];
      const int64_t cp = base + pd_dp_[i];
      const int64_t lb = cp + pd_suf_[i + 1];
      if (cost_ii - red >= best && lb - red >= best) continue;
      // Running load at the pickup.
      int64_t mx = 0;
      if (run_) {
        mx = rl[i];
        if (mx + dem_p_run > cap_r) continue;
      }
      int64_t ep = 0;
      if constexpr (kTw) {
        ep = d_.UpIf(mtw, p, std::max(es[i] + tt[a * n + p], d_.open[p]));
        if (ep > d_.close[p]) continue;
      }
      // [patch brk] State after the pickup (computed when first needed)
      // and state after the visit before the current delivery gap.
      bool p_ready = false;
      bool p_ok = false;
      int plo = 0, phi = -1, clo = 0, chi = -1, c_node = p, c_idx = i;
      int64_t* bp = nullptr;
      int64_t* bc = nullptr;
      int64_t* bt = nullptr;
      auto pick_state = [&]() -> bool {
        if constexpr (kBrk) {
          if (!p_ready) {
            p_ready = true;
            bp = pb_p_.data();
            bc = pb_c_.data();
            bt = pb_t_.data();
            const std::vector<int>& rv = bR_[v];
            p_ok = br->Leg(bE_[v].data() + static_cast<size_t>(i) * bk,
                           rv[2 * i], rv[2 * i + 1], bsv[a], tt[a * n + p],
                           d_.open[p], d_.close[p], bsv[p], bp, &plo, &phi);
            std::copy(bp, bp + bk, bc);
            clo = plo;
            chi = phi;
          }
        }
        return p_ok;
      };
      // [patch lifo] Delivery gaps j: LIFO needs depth pk - dl == di at j
      // and >= di in between, FIFO dl[j] == pk[i] (dl only grows).
      const int di = pol == 1   ? plab[i].pk - plab[i].dl
                     : pol == 2 ? plab[i].pk
                                : 0;
      if (cost_ii - red < best && (pol != 2 || plab[i].dl == di)) {
        // Pickup and delivery in a row.
        bool ok = !run_ || sm[i] + pair_run <= cap_r;
        if (ok && limited) {
          ok = lmv[a * n + p] + lmv[p * n + q] + lmv[q * n + b] -
                   lmv[a * n + b] <=
               room;
        }
        int64_t ed = 0;
        if constexpr (kTw) {
          if (ok) {
            ed = d_.UpIf(mtw, q, std::max(ep + tt[p * n + q], d_.open[q]));
            ok = ed <= d_.close[q] && ed + tt[q * n + b] <= ls[i + 1];
          }
        }
        int64_t total = cost_ii;
        if constexpr (kTc) {
          if (ok) {
            const int64_t dt = tt[a * n + p] + tt[p * n + q] +
                               tt[q * n + b] - tt[a * n + b];
            total = total_of(cost_ii, i, i, ep, ed, dt, dt >= 0);
          }
        }
        if constexpr (kGs) {
          if (ok && gs_on && total < best) {
            total += GsExtra(gbase, gmv[a * n + p] + gmv[p * n + q] +
                                        gmv[q * n + b] - gmv[a * n + b]);
          }
        }
        if constexpr (kBrk) {
          if (ok && total < best && vbrk) {
            ok = pick_state() &&
                 br->InsertOk(bp, plo, phi, bsv[p], tt[p * n + q],
                              d_.open[q], d_.close[q], bsv[q], tt[q * n + b],
                              bL_[v].data() + static_cast<size_t>(i + 1) * bk);
          }
        }
        if (ok && total < best && PairRouteOk(v, i, p, i, q)) {  // [dot13], [dot16]
          best = total;
          best_v = v;
          best_i = i;
          best_j = i;
          best_fresh = fresh;
        }
      }
      if (lb - red >= best) continue;
      int64_t t = ep;
      int u_prev = p;
      for (int j = i + 1; j <= len; ++j) {
        // Visit u = s[j-1] is now between the pickup and the delivery.
        const int u = s[j - 1];
        if constexpr (kTw) {
          t = d_.UpIf(mtw, u, std::max(t + tt[u_prev * n + u], d_.open[u]));
          if (t > d_.close[u]) break;
        }
        u_prev = u;
        if (run_) {
          mx = std::max(mx, rl[j]);
          if (mx + dem_p_run > cap_r) break;
        }
        if (cp + pd_suf_[j] - red >= best) break;
        if (pol == 1) {  // [patch lifo]
          const int dj = plab[j].pk - plab[j].dl;
          if (dj < di) break;
          if (dj != di) continue;
        } else if (pol == 2) {
          if (plab[j].dl > di) break;
          if (plab[j].dl != di) continue;
        }
        int64_t cost = cp + pd_dq_[j];
        if (cost - red >= best) continue;
        if (run_ && sm[j] + pair_run > cap_r) continue;
        if (limited && pd_dpl_[i] + pd_dql_[j] > room) continue;
        int64_t ed = 0;
        if constexpr (kTw) {
          const int b2 = j < len ? s[j] : 0;
          ed = d_.UpIf(mtw, q, std::max(t + tt[u * n + q], d_.open[q]));
          if (ed > d_.close[q] || ed + tt[q * n + b2] > ls[j + 1]) continue;
        }
        if constexpr (kTc) {
          cost = total_of(cost, i, j, ep, ed, pd_dpt_[i] + pd_dqt_[j],
                          pd_dpt_[i] >= 0 && pd_dqt_[j] >= 0);
          if (cost >= best) continue;
        }
        if constexpr (kGs) {
          if (gs_on && cost < best) {
            cost += GsExtra(gbase, gs_gap(p, i) + gs_gap(q, j));
            if (cost >= best) continue;
          }
        }
        if constexpr (kBrk) {
          if (vbrk) {
            if (!pick_state()) break;
            bool dead = false;
            while (c_idx < j) {
              const int x = s[c_idx];
              if (!br->Leg(bc, clo, chi, bsv[c_node], tt[c_node * n + x],
                           d_.open[x], d_.close[x], bsv[x], bt, &clo,
                           &chi)) {
                dead = true;
                break;
              }
              std::swap(bc, bt);
              c_node = x;
              ++c_idx;
            }
            if (dead) break;  // no later delivery gap either
            const int b2 = j < len ? s[j] : 0;
            if (!br->InsertOk(bc, clo, chi, bsv[c_node], tt[c_node * n + q],
                              d_.open[q], d_.close[q], bsv[q],
                              tt[q * n + b2],
                              bL_[v].data() + static_cast<size_t>(j + 1) * bk)) {
              continue;
            }
          }
        }
        if (!PairRouteOk(v, i, p, j, q)) continue;  // [dot13], [dot16]
        best = cost;
        best_v = v;
        best_i = i;
        best_j = j;
        best_fresh = fresh;
      }
    }
  }
