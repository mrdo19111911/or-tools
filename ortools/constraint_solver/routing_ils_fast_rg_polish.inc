// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25b]
// refuel stations of the routes: kept by the ruin where the route needs them,
// inserted with a visit (RgApply), dropped / moved / replaced after the
// recreate (RgPolish). See routing_ils_fast_rg_station.inc.
  int64_t RgArcs(const std::vector<int>& t, int v) const {
    if (t.empty()) return 0;
    const int n = d_.m + 1;
    const int64_t* dm = d_.Dist(d_.cost_class[v]);
    int64_t c = d_.fixed[v];
    int prev = 0;
    for (const int x : t) {
      c += dm[static_cast<size_t>(prev) * n + x];
      prev = x;
    }
    return c + dm[static_cast<size_t>(prev) * n];
  }
  // Visit c in route v with one station anywhere before / after it, or one on
  // each side of it (also two copies of one place).
  void RgDeep(int c, int v, bool fresh, int64_t& best, int& best_v,
              int& best_pos, int& up_w, bool& best_fresh) {
    const std::vector<int> s = seq_[v];
    const int len = s.size();
    const int64_t cur = RgArcs(s, v) - RgMust(v);
    auto eval = [&](int r, int r2) {
      if (!RgCompute(rg_tmp_.data(), rg_tmp_.size(), v, &rg_pst_)) return;
      int64_t delta = RgArcs(rg_tmp_, v) - cur - d_.penalty[r] -
                      (r2 > 0 ? d_.penalty[r2] : 0);
      if (!d_.eb.on && delta >= best) return;
      if (!RgSeqOk(rg_tmp_, v, &delta) || delta >= best) return;
      RgPick(delta, v, fresh, r, r2, best, best_v, best_pos, up_w, best_fresh);
    };
    for (const int r : rg_cand_) {
      if (!RgAllowed(r, v)) continue;
      for (int i = 0; i <= len; ++i) {
        for (int j = 0; j <= len; ++j) {
          if (i == j) continue;  // next to each other: RgTryRoute
          RgMake(s, std::max(i, j), i > j ? &r : &c, 1);
          rg_tmp_.insert(rg_tmp_.begin() + std::min(i, j), i > j ? c : r);
          eval(r, 0);
        }
        for (int two = 0; two < 2; ++two) {
          for (const int r2 : two == 0 ? rg_cand_ : rg_cand2_) {
            if (r2 == r || !RgAllowed(r2, v)) continue;
            const int mid[3] = {r, c, r2};
            RgMake(s, i, mid, 3);
            eval(r, r2);
          }
        }
      }
    }
  }

  // Station r (left out so far) is served now: no penalty for it any more.
  void RgTake(int r) {
    auto it = std::find(dropped_now_.begin(), dropped_now_.end(), r);
    if (it != dropped_now_.end()) {
      dropped_now_.erase(it);
      return;
    }
    it = std::find(removed_.begin(), removed_.end(), r);
    if (it != removed_.end()) {  // not handled yet by the recreate
      removed_.erase(it);
      return;
    }
    pulled_.push_back(r);  // left out before this move
  }
  // Route v gets the visits t (loads, arrays).
  void RgSetRoute(int v, const std::vector<int>& t) {
    seq_[v] = t;
    const int nd = d_.num_dims;
    for (int k = 0; k < nd; ++k) load_[v * nd + k] = 0;
    for (const int x : t) {
      route_of_[x] = v;
      for (int k = 0; k < nd; ++k) load_[v * nd + k] += d_.demand[x * nd + k];
    }
    RebuildArcs(v);
    if (gs_) gmax_ = std::max(gmax_, glen_[v]);
  }
  // Insertion found by RgTryInsert (route v already touched).
  bool RgApply(int v, bool fresh) {
    if (!rg_pick_) return false;
    rg_pick_ = false;
    for (const int r : rg_used_) RgTake(r);
    RgSetRoute(v, rg_new_);
    if (fresh) {
      opened_.push_back(v);
      ++empty_idx_[d_.vehicle_class[v]];
    }
    return true;
  }

  // Ruin (before RebuildArcs(v)): stations removed from route v go back where
  // the rest of the route needs them; a route without other visits loses all
  // its stations.
  void RgFixRuin(int v) {
    if (cq_on_ && CqFixRuin(v)) return;  // [d25d]
    if (!d_.rg.any_stn) return;
    const std::vector<char>& stn = d_.rg.stn;
    bool any = false, visits = false;
    for (const int x : bak_seq_[v]) any |= stn[x] != 0;
    if (!any) return;
    std::vector<int>& s = seq_[v];
    for (const int x : s) visits |= stn[x] == 0;
    if (!visits) {
      for (const int x : s) RemoveCustomer(v, x);
      s.clear();
      return;
    }
    if (RgCompute(s.data(), s.size(), v, &rg_tst_)) return;
    // Every former station, then without each of the removed ones if possible.
    rg_buf_.clear();
    for (const int x : bak_seq_[v]) {
      if (stn[x] || route_of_[x] == v) rg_buf_.push_back(x);
    }
    if (!RgCompute(rg_buf_.data(), rg_buf_.size(), v, &rg_tst_)) return;
    const bool back = (rng_() & 1) != 0;
    const int len = rg_buf_.size();
    for (int q = 0, at = back ? len - 1 : 0; q < len; ++q) {
      const int x = rg_buf_[at];
      bool out = false;
      if (stn[x] && route_of_[x] != v) {
        rg_buf_.erase(rg_buf_.begin() + at);
        out = RgCompute(rg_buf_.data(), rg_buf_.size(), v, &rg_tst_);
        if (!out) rg_buf_.insert(rg_buf_.begin() + at, x);
      }
      at += back ? -1 : (out ? 0 : 1);
    }
    for (const int x : rg_buf_) {
      if (route_of_[x] == v) continue;
      route_of_[x] = v;
      removed_.erase(std::find(removed_.begin(), removed_.end(), x));
      for (int k = 0; k < d_.num_dims; ++k) {
        load_[v * d_.num_dims + k] += d_.demand[x * d_.num_dims + k];
      }
    }
    s = rg_buf_;
  }
  // Start of the recreate (end of SortRemoved): free stations pulled by the
  // ruin mostly stay out (they never pay by themselves unless they save a
  // penalty); the others come after all the visits.
  void RgBegin() {
    eb_open_ = d_.eb.on && RandInt(2) == 0;  // see RgBias
    if (cq_on_) CqBegin();  // [d25d] mandatory unloads first
    if (!rg_on_ || !d_.rg.any_stn) return;
    const std::vector<char>& stn = d_.rg.stn;
    if (!pulled_.empty()) {
      size_t out = 0;
      for (const int c : pulled_) {
        if (stn[c] && d_.penalty[c] == 0 && RandInt(8) != 0) {
          removed_.erase(std::find(removed_.begin(), removed_.end(), c));
        } else {
          pulled_[out++] = c;
        }
      }
      pulled_.resize(out);
    }
    std::stable_partition(removed_.begin(), removed_.end(),
                          [&stn](int c) { return stn[c] == 0; });
  }

  // End of the recreate: every station of a touched route is dropped, or moved
  // / replaced by the best free station at the best gap, when this is cheaper.
  // Dropped also at the same cost: a useless free stop would keep the copies of
  // its place away from the routes that need one.
  void RgPolish() {
    if (!d_.rg.any_stn) return;
    const std::vector<char>& stn = d_.rg.stn;
    const int n = d_.m + 1;
    const int num_touched = touched_.size();
    for (int t = 0; t < num_touched; ++t) {
      const int v = touched_[t];
      const int64_t* dm = d_.Dist(d_.cost_class[v]);
      for (int p = 0; p < static_cast<int>(seq_[v].size()); ++p) {
        const int r = seq_[v][p];
        if (!stn[r] || seq_[v].size() < 2) continue;
        RgCands();
        rg_cand_.push_back(r);  // same station elsewhere
        std::vector<int>& rest = rg_buf_;
        rest = seq_[v];
        rest.erase(rest.begin() + p);
        const int len = rest.size();
        const bool fits = RgCompute(rest.data(), len, v, &rg_pst_);
        // Costs relative to the route as it is.
        const int64_t base = RgArcs(rest, v) - RgArcs(seq_[v], v) + d_.penalty[r];
        int64_t best = 0;
        int best_x = 0;
        if (int64_t delta = base; fits && RgSeqOk(rest, v, &delta) && delta <= 0) {
          best = delta;
          best_x = -1;
          rg_new_ = rest;
        }
        for (int i = 0; i <= len; ++i) {
          const int prev = i > 0 ? rest[i - 1] : 0;
          const int next = i < len ? rest[i] : 0;
          const int64_t b0 = base - dm[static_cast<size_t>(prev) * n + next];
          for (const int x : rg_cand_) {
            int64_t delta = b0 + dm[static_cast<size_t>(prev) * n + x] +
                            dm[static_cast<size_t>(x) * n + next] - d_.penalty[x];
            if (delta >= best || (x == r && i == p) || !RgAllowed(x, v) ||
                !RgChain(rg_pst_, len, v, i, prev, &x, 1, next)) {
              continue;
            }
            RgMake(rest, i, &x, 1);
            if (!RgSeqOk(rg_tmp_, v, &delta) || delta >= best) continue;
            best = delta;
            best_x = x;
            rg_new_ = rg_tmp_;
          }
        }
        if (best_x == 0) continue;
        if (best_x != r) {
          route_of_[r] = -1;
          dropped_now_.push_back(r);
          if (best_x > 0) RgTake(best_x);
        }
        RgSetRoute(v, rg_new_);
        --p;  // what is at p now (lower cost or one station less: it ends)
      }
    }
  }
