// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d22c]
// insertion of a visit c together with a new reload r (RecreateScan, after
// the plain scan): at a slot whose trip c does not fit, "r c" (c opens the
// trip of the visits after it) or "c r" (c closes the trip before it).
// O(1) per slot for the loads, the cost, the windows (two visits in a row),
// the length and the global span; exact checks (times, time costs, duration
// limit) only for a candidate beating the best insertion so far.
  template <bool kTw, bool kTc>
  void RlTryInsert(int c, int64_t& best, int& best_v, int& best_pos,
                   int& up_w) {
    rl_pick_ = -1;
    const FastIlsReload& rl = d_.rl;
    rl_cand_.clear();  // one free copy per site
    for (const std::vector<int>& nodes : rl.site_nodes) {
      for (const int r : nodes) {
        if (route_of_[r] < 0) {
          rl_cand_.push_back(r);
          break;
        }
      }
    }
    if (rl_cand_.empty()) return;
    if (rl_nonneg_ < 0) RlBoundSetup();
    if (!rl_nonneg_) {
      for (const int v : active_) RlTryRoute<kTw, kTc>(c, v, best, best_v, best_pos, up_w);
      return;
    }
    // Routes by increasing lower bound: stop once the bound reaches best.
    const int n = d_.m + 1;
    const int* site = rl.site.data();
    rl_ord_.clear();
    for (const int v : active_) {
      const std::vector<int>& sv = seq_[v];
      if (sv.empty()) continue;
      const int vc = d_.md.vbit[v];  // [d23c]
      const int64_t* dm = d_.Dist(d_.cost_class[v]);
      int64_t lb = kFastIlsInfinity;
      for (const int r : rl_cand_) {
        if (!((d_.class_mask[r] >> vc) & 1)) continue;
        if (wa_on_ && !WaVeh(r, v)) [[unlikely]] continue;  // [d24b]
        const int64_t* b = RlBound(v, site[r], r, sv, dm, arc_[v].data());
        lb = std::min(lb, std::min(CapAdd(dm[r * n + c], b[0]),
                                   CapAdd(dm[c * n + r], b[1])));
      }
      if (lb < best) rl_ord_.push_back({lb, v});
    }
    std::sort(rl_ord_.begin(), rl_ord_.end());
    for (const auto& [lb, v] : rl_ord_) {
      if (lb >= best) break;
      RlTryRoute<kTw, kTc>(c, v, best, best_v, best_pos, up_w);
    }
  }
  std::vector<std::pair<int64_t, int>> rl_ord_;
  template <bool kTw, bool kTc>
  void RlTryRoute(int c, int v, int64_t& best, int& best_v, int& best_pos,
                  int& up_w) {
    const int vc = d_.md.vbit[v];  // [d23c]
    if (!((d_.class_mask[c] >> vc) & 1)) return;
    if (wa_on_ && !WaVeh(c, v)) [[unlikely]] return;  // [d24b]
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    if (len == 0 || (tw_ && tbad_[v])) return;
    const int nd = d_.num_dims;
    const int n = d_.m + 1;
    const int* tr = nullptr;
    const char* tok = nullptr;
    RlSel(v, c, tr, tok);
    const int nt = rl_tl_[v].size() / nd;
    bool any = false;
    for (int t = 0; t < nt; ++t) any |= !tok[t];
    if (!any) return;
    const int* site = d_.rl.site.data();
    const int64_t* cap = &d_.capacity[v * nd];
    const int64_t* dem = &d_.demand[c * nd];
    const int64_t* pre = rl_pre_[v].data();
    const int64_t* tl = rl_tl_[v].data();
    const int64_t* dm = d_.Dist(d_.cost_class[v]);
    const int64_t* arc = arc_[v].data();
    const int64_t* tt = tw_ ? d_.Tt(d_.time_class[v]) : nullptr;
    const int64_t* es = tw_ ? es_[v].data() : nullptr;
    const int64_t* ls = tw_ ? ls_[v].data() : nullptr;
    const bool limited = d_.has_limit && d_.limit[v] < kFastIlsInfinity;
    const int64_t* lm = limited ? d_.Len(d_.len_class[v]) : nullptr;
    const int64_t room = limited ? d_.limit[v] - rlen_[v] : 0;
    const int64_t* gm = gs_ ? d_.Gs(d_.gs_class[v]) : nullptr;
    const int64_t gbase = gs_ ? glen_[v] - gmax_ : 0;
    const bool vsub = SubOn(v);
    for (const int r : rl_cand_) {
      if (!((d_.class_mask[r] >> vc) & 1)) continue;
      if (wa_on_ && !WaVeh(r, v)) [[unlikely]] continue;  // [d24b]
      if (rl_nonneg_) {  // lower bound of the route: dm[r,c] + B0, dm[c,r] + B1
        const int64_t* b = RlBound(v, site[r], r, s, dm, arc);
        if (std::min(CapAdd(dm[r * n + c], b[0]), CapAdd(dm[c * n + r], b[1])) >= best) {
          continue;
        }
      }
      int prev = 0;
      for (int i = 0; i <= len; prev = i < len ? s[i] : 0, ++i) {
        const int t = tr[i];
        if (tok[t]) continue;
        const int next = i < len ? s[i] : 0;
        for (int o = 0; o < 2; ++o) {
          if (o == 0 && (i == 0 || site[prev] >= 0)) continue;
          if (o == 1 && (i == len || site[next] >= 0)) continue;
          bool fit = true;
          for (int k = 0; k < nd; ++k) {
            const int64_t p = pre[i * nd + k];
            fit &= o == 0 ? dem[k] + tl[t * nd + k] - p <= cap[k]
                          : p + dem[k] <= cap[k];
          }
          if (!fit) continue;
          const int x = o == 0 ? r : c;
          const int y = o == 0 ? c : r;
          int64_t delta =
              dm[prev * n + x] + dm[x * n + y] + dm[y * n + next] - arc[i];
          if (delta >= best) continue;
          if (limited && lm[prev * n + x] + lm[x * n + y] + lm[y * n + next] -
                                 lm[prev * n + next] >
                             room) {
            continue;
          }
          if (gs_) {
            delta += GsExtra(gbase, gm[prev * n + x] + gm[x * n + y] +
                                        gm[y * n + next] - gm[prev * n + next]);
            if (delta >= best) continue;
          }
          if constexpr (kTw) {
            const int64_t ex = std::max(es[i] + tt[prev * n + x], d_.open[x]);
            if (ex > d_.close[x]) continue;
            const int64_t ey = std::max(ex + tt[x * n + y], d_.open[y]);
            if (ey > d_.close[y] || ey + tt[y * n + next] > ls[i + 1]) continue;
          }
          if (kTw || vsub) {  // exact checks on the new route
            rl_tmp_.assign(s.begin(), s.begin() + i);
            rl_tmp_.push_back(x);
            rl_tmp_.push_back(y);
            rl_tmp_.insert(rl_tmp_.end(), s.begin() + i, s.end());
            if (kTw && ComputeTimes(rl_tmp_, v, &rl_es_, &rl_ls_)) continue;
            if (vsub && !SpanFits(rl_tmp_.data(), len + 2, v)) continue;
            if constexpr (kTc) {
              const TimeCost tcn = TimeCostOf(rl_tmp_.data(), len + 2, v);
              if (tcn.bad) continue;
              delta += tcn.cost - tcost_[v];
              if (delta >= best) continue;
            }
          }
          best = delta;
          best_v = v;
          best_pos = i;
          up_w = -1;
          rl_pick_ = r;
          rl_order_ = o;
        }
      }
    }
  }
  // Bounds of route v for site st (copy r): B0 = min over "r c" slots of
  // dm[prev, r] - arc, B1 = min over "c r" slots of dm[r, next] - arc; cached
  // until RlRebuild(v). Valid as dm >= 0 (rl_nonneg_).
  const int64_t* RlBound(int v, int st, int r, const std::vector<int>& s,
                         const int64_t* dm, const int64_t* arc) {
    const int ns = d_.rl.num_sites;
    int64_t* b = &rl_lb_[(static_cast<size_t>(v) * ns + st) * 2];
    char& ok = rl_lbok_[static_cast<size_t>(v) * ns + st];
    if (ok) return b;
    ok = 1;
    const int* site = d_.rl.site.data();
    const int n = d_.m + 1;
    const int len = s.size();
    b[0] = b[1] = kFastIlsInfinity;
    for (int i = 0; i <= len; ++i) {
      const int prev = i > 0 ? s[i - 1] : 0;
      const int next = i < len ? s[i] : 0;
      if (i > 0 && site[prev] < 0) b[0] = std::min(b[0], dm[prev * n + r] - arc[i]);
      if (i < len && site[next] < 0) b[1] = std::min(b[1], dm[r * n + next] - arc[i]);
    }
    return b;
  }
  void RlBoundSetup() {
    const int n = d_.m + 1;
    rl_nonneg_ = 1;
    for (int v = 0; v < d_.num_vehicles && rl_nonneg_; ++v) {
      const int64_t* dm = d_.Dist(d_.cost_class[v]);
      for (size_t k = 0; k < static_cast<size_t>(n) * n; ++k) {
        if (dm[k] < 0) { rl_nonneg_ = 0; break; }
      }
    }
    const size_t vs = static_cast<size_t>(d_.num_vehicles) * d_.rl.num_sites;
    rl_lb_.assign(vs * 2, 0);
    rl_lbok_.assign(vs, 0);
  }
  int rl_nonneg_ = -1;
  std::vector<int64_t> rl_lb_;
  std::vector<char> rl_lbok_;
  // Applies the insertion found by RlTryInsert (route v already touched).
  void RlApply(int c, int v, int pos) {
    const int r = rl_pick_;
    std::vector<int>& s = seq_[v];
    const int a = rl_order_ == 0 ? r : c;
    const int b = rl_order_ == 0 ? c : r;
    s.insert(s.begin() + pos, b);
    s.insert(s.begin() + pos, a);
    route_of_[c] = v;
    route_of_[r] = v;
    RebuildArcs(v);
    if (gs_) gmax_ = std::max(gmax_, glen_[v]);
    rl_taken_.push_back(r);
    rl_pick_ = -1;
  }
