// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25b]
// insertion of a visit together with a refuel station (range dimensions,
// routing_ils_fast_rg_search.inc).
// A station is an optional visit with some slack (FastIlsRg::stn). It is an
// ordinary visit for the penalties: RgTake keeps dropped_now_ / removed_ /
// pulled_ as if the ruin had pulled it.
  // Groups the interchangeable stations (same arcs, windows, penalty, demand:
  // copies of one place) into sites; via table: cheapest detour through any
  // station, a lower bound used to skip gaps.
  void RgSites() {
    rg_sites_on_ = true;
    const int n = d_.m + 1;
    const size_t nn = static_cast<size_t>(n) * n;
    std::vector<std::pair<uint64_t, int>> key;
    for (int a = 1; a < n; ++a) {
      if (!d_.rg.stn[a]) continue;
      uint64_t h = 0x9E3779B97F4A7C15ull;
      auto add = [&h](int64_t x) {
        h = (h ^ static_cast<uint64_t>(x)) * 0x100000001B3ull;
        h ^= h >> 29;
      };
      auto rows = [&](const std::vector<int64_t>& m) {
        for (size_t o = 0; o + nn <= m.size(); o += nn) {
          for (int b = 0; b < n; ++b) {
            add(m[o + static_cast<size_t>(a) * n + b]);
            add(m[o + static_cast<size_t>(b) * n + a]);
          }
        }
      };
      rows(d_.dist);
      rows(d_.len);
      if (tw_) {
        rows(d_.tt);
        add(d_.open[a]);
        add(d_.close[a]);
      }
      for (int e = 0; e < d_.rg.k; ++e) {
        rows(d_.rg.m[e]);
        const size_t o = static_cast<size_t>(e) * n + a;
        add(d_.rg.lo[o]), add(d_.rg.hi[o]), add(d_.rg.s0[o]), add(d_.rg.s1[o]);
      }
      add(d_.penalty[a]);
      add(static_cast<int64_t>(d_.class_mask[a]));
      for (int k = 0; k < d_.num_dims; ++k) add(d_.demand[a * d_.num_dims + k]);
      key.push_back({h, a});
      rg_pen_ |= d_.penalty[a] > 0;
    }
    std::sort(key.begin(), key.end());
    for (size_t i = 0; i < key.size(); ++i) {
      if (i == 0 || key[i].first != key[i - 1].first) rg_sites_.emplace_back();
      rg_sites_.back().push_back(key[i].second);
    }
    if (d_.num_cost_classes > 8) return;
    rg_via_.assign(nn * d_.num_cost_classes, kFastIlsInfinity);
    for (int cc = 0; cc < d_.num_cost_classes; ++cc) {
      const int64_t* dm = d_.Dist(cc);
      int64_t* via = rg_via_.data() + nn * cc;
      for (const std::vector<int>& site : rg_sites_) {
        const int r = site[0];
        for (int a = 0; a < n; ++a) {
          const int64_t x = dm[static_cast<size_t>(a) * n + r] - d_.penalty[r];
          for (int b = 0; b < n; ++b) {
            int64_t& y = via[static_cast<size_t>(a) * n + b];
            y = std::min(y, x + dm[static_cast<size_t>(r) * n + b]);
          }
        }
      }
    }
  }
  // Free stations: one copy per site (and a second one in rg_cand2_).
  void RgCands() {
    if (!rg_sites_on_) RgSites();
    rg_cand_.clear();
    rg_cand2_.clear();
    for (const std::vector<int>& site : rg_sites_) {
      int found = 0;
      for (const int r : site) {
        if (route_of_[r] >= 0) continue;
        (found == 0 ? rg_cand_ : rg_cand2_).push_back(r);
        if (++found == 2) break;
      }
    }
  }
  bool RgAllowed(int r, int v) const {
    return !d_.has_allowed || (((d_.class_mask[r] >> d_.md.vbit[v]) & 1) &&
                               (!wa_on_ || WaVeh(r, v)));
  }
  // Exact check of the visits t as the new route of v; adds to *delta the
  // changes of the global span, end load and time costs (arcs, fixed costs and
  // penalties are the caller's).
  bool RgSeqOk(const std::vector<int>& t, int v, int64_t* delta) {
    const int nd = d_.num_dims;
    const int len = t.size();
    rg_load_.assign(nd, 0);
    for (const int x : t) {
      for (int k = 0; k < nd; ++k) rg_load_[k] += d_.demand[x * nd + k];
    }
    for (int k = 0; k < nd; ++k) {
      if (rg_load_[k] > d_.capacity[v * nd + k]) return false;
    }
    if (d_.has_limit && d_.limit[v] < kFastIlsInfinity &&
        LenUnder(t, d_.len_class[v]) > d_.limit[v]) {
      return false;
    }
    if (!RgCompute(t.data(), len, v, &rg_tst_)) return false;
    if (d_.td.on() && !XlCompute(t.data(), len, v, xul_, &xuE_, &xuL_)) return false;
    if (tw_ && ComputeTimes(t, v, &rl_es_, &rl_ls_)) return false;
    if (SubOn(v) && !SpanFits(t.data(), len, v)) return false;
    if (tc_) {
      const TimeCost c = TimeCostOf(t.data(), len, v);
      if (c.bad) return false;
      *delta += c.cost - (seq_[v].empty() ? 0 : tcost_[v]);
    }
    if (d_.eb.on) {
      *delta -= EbRoute(v);
      for (size_t j = 0; j < d_.eb.dim.size(); ++j) {
        *delta += d_.eb.Cost(d_.num_vehicles, j, v, rg_load_[d_.eb.dim[j]]);
      }
    }
    if (gs_) *delta += GsExtra(GsLenUnder(t, d_.gs_class[v]) - gmax_, 0);
    return true;
  }
  void RgPick(int64_t delta, int v, bool fresh, int r, int r2, int64_t& best,
              int& best_v, int& best_pos, int& up_w, bool& best_fresh) {
    best = delta;
    best_v = v;
    best_pos = 0;
    best_fresh = fresh;
    up_w = -1;
    rg_pick_ = true;
    rg_new_ = rg_tmp_;
    rg_used_.assign(1, r);
    if (r2 > 0) rg_used_.push_back(r2);
  }
  // rg_tmp_ = s with mid[0..cnt) at gap i.
  void RgMake(const std::vector<int>& s, int i, const int* mid, int cnt) {
    rg_tmp_.assign(s.begin(), s.begin() + i);
    rg_tmp_.insert(rg_tmp_.end(), mid, mid + cnt);
    rg_tmp_.insert(rg_tmp_.end(), s.begin() + i, s.end());
  }
  // RecreateScan (after the plain scans of c, fit_[0 .. nfit) filled): c next
  // to a new station, "r c" or "c r", at the gaps where c alone does not fit.
  void RgTryInsert(int c, int nfit, bool can_open, uint64_t cmask, int64_t& best,
                   int& best_v, int& best_pos, int& up_w, bool& best_fresh) {
    rg_pick_ = false;
    if (!d_.rg.any_stn || d_.rg.stn[c]) return;
    RgCands();
    if (rg_cand_.empty()) return;
    // Without any insertion: also a station anywhere / on both sides (Init,
    // mandatory visits; now and then for the optional ones).
    for (int deep = 0; deep < 2; ++deep) {
      if (deep == 1 && (best_v >= 0 || (d_.penalty[c] >= 0 && RandInt(16) != 0))) {
        return;
      }
      auto try_route = [&](int v, bool fresh) {
        if (deep == 0) {
          RgTryRoute(c, v, fresh, best, best_v, best_pos, up_w, best_fresh);
        } else {
          RgDeep(c, v, fresh, best, best_v, best_pos, up_w, best_fresh);
        }
      };
      for (int f = 0; f < nfit; ++f) {
        if (can_open || !seq_[fit_[f]].empty()) try_route(fit_[f], false);
      }
      for (int cls = 0; cls < num_classes_ && can_open; ++cls) {
        if (empty_idx_[cls] >= static_cast<int>(empties_[cls].size())) continue;
        if (!((cmask >> d_.md.cbit[cls]) & 1)) continue;
        const int v = empties_[cls][empty_idx_[cls]];
        if (Fits(v, c) && (!wa_on_ || WaCls(c, cls))) try_route(v, true);
      }
    }
  }
  void RgTryRoute(int c, int v, bool fresh, int64_t& best, int& best_v,
                  int& best_pos, int& up_w, bool& best_fresh) {
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    const int n = d_.m + 1;
    const size_t nn = static_cast<size_t>(n) * n;
    const int cc = d_.cost_class[v];
    const int64_t* dm = d_.Dist(cc);
    const int64_t* via = rg_via_.empty() ? nullptr : rg_via_.data() + nn * cc;
    const int64_t base = len == 0 ? d_.fixed[v] + RgMust(v) : 0;
    int64_t eb_min = 0;
    if (d_.eb.on) {
      eb_min = kFastIlsInfinity;
      for (const int r : rg_cand_) eb_min = std::min(eb_min, EbAdd(v, c, r));
    }
    RgEnsure(v);
    const std::vector<int64_t>& st = rgst_[v];
    for (int i = 0; i <= len; ++i) {
      const int prev = i > 0 ? s[i - 1] : 0;
      const int next = i < len ? s[i] : 0;
      const int64_t b0 = base - (len == 0 ? 0 : arc_[v][i]);
      int plain = -1;  // c alone feasible at this gap: 0 / 1, -1 unknown
      for (int o = 0; o < 2; ++o) {
        const int64_t dc = o == 0 ? dm[static_cast<size_t>(c) * n + next]
                                  : dm[static_cast<size_t>(prev) * n + c];
        if (via != nullptr &&
            b0 + eb_min + dc + (o == 0 ? via[static_cast<size_t>(prev) * n + c]
                                       : via[static_cast<size_t>(c) * n + next]) >=
                best) {
          continue;
        }
        if (!rg_pen_) {
          if (plain < 0) plain = RgChain(st, len, v, i, prev, &c, 1, next);
          if (plain == 1) continue;
        }
        if (Blink()) continue;
        for (const int r : rg_cand_) {
          const int mid[2] = {o == 0 ? r : c, o == 0 ? c : r};
          int64_t delta = b0 + dm[static_cast<size_t>(prev) * n + mid[0]] +
                          dm[static_cast<size_t>(mid[0]) * n + mid[1]] +
                          dm[static_cast<size_t>(mid[1]) * n + next] - d_.penalty[r];
          if (delta + eb_min >= best || !RgAllowed(r, v) ||
              !RgChain(st, len, v, i, prev, mid, 2, next)) {
            continue;
          }
          RgMake(s, i, mid, 2);
          if (!RgSeqOk(rg_tmp_, v, &delta) || delta >= best) continue;
          RgPick(delta, v, fresh, r, 0, best, best_v, best_pos, up_w, best_fresh);
        }
      }
    }
  }

  // Members.
  bool rg_sites_on_ = false, rg_pen_ = false, rg_pick_ = false;
  std::vector<std::vector<int>> rg_sites_;
  std::vector<int> rg_cand_, rg_cand2_, rg_tmp_, rg_new_, rg_used_, rg_buf_;
  std::vector<int64_t> rg_via_, rg_load_, rg_tst_, rg_pst_;
