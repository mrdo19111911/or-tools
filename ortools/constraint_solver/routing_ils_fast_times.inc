// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): penalties,
// random draws, schedules, breaks.
  // [patch] Change of the total penalty if the current move is accepted:
  // visits left out by the recreate minus left-out visits pulled by the ruin.
  int64_t PenaltyDelta() const {
    int64_t delta = 0;
    for (const int c : dropped_now_) delta += d_.penalty[c];
    for (const int c : pulled_) delta -= d_.penalty[c];
    if (dj_any_) [[unlikely]] delta += DjDelta();  // [dot20]
    return delta;
  }
  // [patch] Updates the set of left-out visits after an accepted move.
  void CommitUnserved() {
    if (dj_any_) [[unlikely]] DjCommit();  // [dot20]
    if (pulled_.empty() && dropped_now_.empty()) return;
    for (const int c : pulled_) unserved_flag_[c] = 0;
    for (const int c : dropped_now_) unserved_flag_[c] = 2;
    pen_ += PenaltyDelta();
    int out = 0;
    for (const int c : unserved_) {
      if (unserved_flag_[c] == 1) unserved_[out++] = c;
    }
    unserved_.resize(out);
    for (const int c : dropped_now_) {
      unserved_flag_[c] = 1;
      unserved_.push_back(c);
    }
  }
  // [patch] True if vehicle w may serve every visit of route v.
  bool RouteAllowed(int v, int w) const {
    return !d_.has_allowed || (((rmask_[v] >> d_.md.vbit[w]) & 1) &&  // [d23c]
                               (!wa_on_ || WaRoute(v, w)));  // [d24b]
  }
  uint64_t Tsc() const { return prof_on_ ? __rdtsc() : 0; }
  void PrefetchRow(int c) const {
    const int n = d_.m + 1;
    const char* r = reinterpret_cast<const char*>(
        &d_.dist[static_cast<size_t>(c) * n]);
    for (int o = 0; o < n * 8; o += 64) _mm_prefetch(r + o, _MM_HINT_T0);
    if (!symmetric_) {
      const char* t = reinterpret_cast<const char*>(
          dt_base_[0] + static_cast<size_t>(c) * n);  // [d24c]
      for (int o = 0; o < n * 8; o += 64) _mm_prefetch(t + o, _MM_HINT_T0);
    }
  }
  double Uniform() {
    // In (0, 1].
    return (static_cast<double>(rng_() >> 11) + 1.0) * 0x1.0p-53;
  }
  int RandInt(int bound) {  // [0, bound)
    return static_cast<int>(rng_() % static_cast<uint64_t>(bound));
  }
  void DrawBlink() {
    if (cfg_.blink_rate <= 0) {
      blink_left_ = std::numeric_limits<int64_t>::max();
      return;
    }
    const double g = std::floor(std::log(Uniform()) / blink_log_);
    blink_left_ = g > 1e15 ? std::numeric_limits<int64_t>::max()
                           : static_cast<int64_t>(g);
  }

  // arc_[v][i] is the cost of the arc entering position i of route v (i = len
  // is the arc back to the depot); empty for an empty route.
  // Time windows: es_[v][k] is the earliest start of service at position k of
  // route v (k = 0: depot departure, k = len + 1: depot arrival), ls_[v][k]
  // the latest start keeping the rest of the route feasible. tbad_[v] is set
  // when the route violates a window (possible after a ruin without the
  // triangle inequality).
  // [patch brk] brk_full false: the caller updates the break schedule.
  void RebuildTimes(int v, bool brk_full = true) {
    tbad_[v] = ComputeTimes(seq_[v], v, &es_[v], &ls_[v]);
    if (tc_) {
      const TimeCost t = TimeCostOf(seq_[v].data(), seq_[v].size(), v);
      tcost_[v] = t.cost;
      twlo_[v] = t.wlo;
      if (t.bad) tbad_[v] = 1;  // [dot19]
    }
    // [patch brk] es_/ls_ ignore the breaks (a relaxation: their O(1) check
    // is a necessary condition); bE_/bL_/bR_ hold the exact break schedule.
    if (brk_ && brk_full && d_.brk_class[v] >= 0 &&
        !BreakTimes(seq_[v].data(), seq_[v].size(), v, &bE_[v], &bL_[v],
                    &bR_[v])) {
      tbad_[v] = 1;
    }
  }
  // [patch brk] RebuildTimes after the insertion of seq_[v][pos] into route
  // v: the break schedule is updated incrementally (BreakInsertUpdate).
  void RebuildTimesInserted(int v, int pos) {
    const bool was_bad = tbad_[v];
    tbad_[v] = ComputeTimes(seq_[v], v, &es_[v], &ls_[v]);
    if (tc_) {  // [dot12]
      const TimeCost t = TimeCostOf(seq_[v].data(), seq_[v].size(), v);
      tcost_[v] = t.cost;
      twlo_[v] = t.wlo;
      if (t.bad) tbad_[v] = 1;  // [dot19]
    }
    if (d_.brk_class[v] < 0) return;
    const bool ok =
        was_bad ? BreakTimes(seq_[v].data(), seq_[v].size(), v, &bE_[v],
                             &bL_[v], &bR_[v])
                : BreakInsertUpdate(v, pos);
    if (!ok || (!was_bad && !BdRouteInserted(v, pos))) tbad_[v] = 1;  // [dot15]
    if (!tbad_[v] && !BrkSubOk(seq_[v].data(), seq_[v].size(), v)) tbad_[v] = 1;
  }
  // [patch brk] Updates the break schedule of the feasible route v (vehicle
  // v) after the insertion of the visit seq_[v][pos] (path position pos + 1):
  // forward from that position until the earliest starts meet the old ones
  // (the rest is then unchanged), backward from it until the latest arrivals
  // do. Returns false (all unreachable) if the route became infeasible.
  bool BreakInsertUpdate(int v, int pos) {
    const FastIlsBreaks& br = d_.brk[d_.brk_class[v]];
    const int K = br.nb + 1;
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[v]);
    const int64_t* svc = br.svc.data();
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    const int np = len + 2;
    const int q = pos + 1;
    std::vector<int64_t>& E = bE_[v];
    std::vector<int64_t>& L = bL_[v];
    std::vector<int>& R = bR_[v];
    E.insert(E.begin() + static_cast<size_t>(q) * K, K, FastIlsBreaks::kInf);
    L.insert(L.begin() + static_cast<size_t>(q) * K, K, -FastIlsBreaks::kInf);
    R.insert(R.begin() + 2 * q, 2, 0);
    int64_t* e = E.data();
    int64_t* l = L.data();
    int* r = R.data();
    int64_t* tmp = bf_a_.data();
    auto node = [&](int p) { return p == 0 || p == np - 1 ? 0 : s[p - 1]; };
    for (int p = q; p < np; ++p) {
      const int u = node(p - 1);
      const int c = node(p);
      const bool end = p == np - 1;
      int lo = 0, hi = 0;
      if (!br.Leg(e + (p - 1) * K, r[2 * p - 2], r[2 * p - 1], svc[u],
                  tt[u * n + c], end ? br.emin : d_.open[c],
                  end ? d_.tend[v] : d_.close[c], end ? 0 : svc[c], tmp, &lo,
                  &hi)) {
        std::fill(E.begin(), E.end(), FastIlsBreaks::kInf);
        std::fill(L.begin(), L.end(), -FastIlsBreaks::kInf);
        for (int x = 0; x < np; ++x) {
          r[2 * x] = K;
          r[2 * x + 1] = -1;
        }
        return false;
      }
      int64_t* ep = e + p * K;
      if (p > q && lo == r[2 * p] && hi == r[2 * p + 1] &&
          std::equal(tmp + lo, tmp + hi + 1, ep + lo)) {
        break;
      }
      std::copy(tmp + lo, tmp + hi + 1, ep + lo);
      r[2 * p] = lo;
      r[2 * p + 1] = hi;
    }
    for (int p = q; p >= 1; --p) {
      const int u = node(p);
      const int w = node(p + 1);
      br.LegBack(l + (p + 1) * K, svc[u], tt[u * n + w], d_.open[u],
                 d_.close[u], r[2 * p], r[2 * p + 1] + FastIlsBreaks::kBreaksUp,
                 tmp);
      // Only [lo, hi + kBreaksUp] differs from -kInf (same range as before
      // the insertion for p < q: the prefix is unchanged).
      int64_t* lp = l + p * K;
      const int a = r[2 * p];
      const int z = std::min(br.nb, r[2 * p + 1] + FastIlsBreaks::kBreaksUp);
      if (a <= z) {
        if (p < q && std::equal(tmp + a, tmp + z + 1, lp + a)) break;
        std::copy(tmp + a, tmp + z + 1, lp + a);
      }
    }
    return true;
  }
  // [patch brk] Breaks of vehicle w, nullptr if none.
  const FastIlsBreaks* BrkOf(int w) const {
    return brk_ && d_.brk_class[w] >= 0 ? &d_.brk[d_.brk_class[w]] : nullptr;
  }
  // [patch brk] Break schedule of the visits s[0..len) served by vehicle w
  // (which has breaks): (*E)[p * K + k] is the earliest service start at path
  // position p (0: start, len + 1: end) with k breaks done (kInf: none),
  // (*R)[2p], (*R)[2p + 1] the range of such k, (*L)[p * K + k] the latest
  // arrival at position p >= 1 with k breaks done keeping the rest feasible
  // (-kInf: none). Returns false (all unreachable) if infeasible.
  bool BreakTimes(const int* s, int len, int w, std::vector<int64_t>* E,
                  std::vector<int64_t>* L, std::vector<int>* R) const {
    const FastIlsBreaks& br = d_.brk[d_.brk_class[w]];
    const int K = br.nb + 1;
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    const int64_t* svc = br.svc.data();
    const int np = len + 2;
    E->resize(static_cast<size_t>(np) * K);
    L->resize(static_cast<size_t>(np) * K);
    R->resize(2 * np);
    int64_t* e = E->data();
    int64_t* l = L->data();
    int* r = R->data();
    bool ok = br.Start(d_.tstart[w], e, &r[0], &r[1]);
    int prev = 0;
    for (int j = 1; j < np && ok; ++j) {
      const bool end = j > len;
      const int c = end ? 0 : s[j - 1];
      ok = br.Leg(e + (j - 1) * K, r[2 * j - 2], r[2 * j - 1], svc[prev],
                  tt[prev * n + c], end ? br.emin : d_.open[c],
                  end ? d_.tend[w] : d_.close[c], end ? 0 : svc[c], e + j * K,
                  &r[2 * j], &r[2 * j + 1]);
      prev = c;
    }
    if (ok && br.xlim >= 0) ok = BdFits(s, len, w);  // [dot15]
    if (ok) ok = BrkSubOk(s, len, w);                 // [dot18]
    if (!ok) {
      std::fill(E->begin(), E->end(), FastIlsBreaks::kInf);
      std::fill(L->begin(), L->end(), -FastIlsBreaks::kInf);
      for (int p = 0; p < np; ++p) {
        r[2 * p] = K;
        r[2 * p + 1] = -1;
      }
      return false;
    }
    br.End(d_.tend[w], l + (np - 1) * K);
    int next = 0;
    for (int j = len; j >= 1; --j) {
      const int u = s[j - 1];
      br.LegBack(l + (j + 1) * K, svc[u], tt[u * n + next], d_.open[u],
                 d_.close[u], r[2 * j], r[2 * j + 1] + FastIlsBreaks::kBreaksUp,
                 l + j * K);
      next = u;
    }
    std::fill(l, l + K, -FastIlsBreaks::kInf);
    return true;
  }
  // [patch brk] True if the visits s[0..len) have a break schedule for
  // vehicle w (which has breaks); windows and range included.
  bool BreakFits(const int* s, int len, int w) const {
    const FastIlsBreaks& br = d_.brk[d_.brk_class[w]];
    if (!SpanFits(s, len, w)) return false;  // [dot18b] breaks ignored
    if (SubOn(w) && br.xlim < 0) return BrkSubOk(s, len, w);  // [dot18b]
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    const int64_t* svc = br.svc.data();
    int64_t* e = bf_a_.data();
    int64_t* f = bf_b_.data();
    int lo = 0, hi = 0;
    if (!br.Start(d_.tstart[w], e, &lo, &hi)) return false;
    int prev = 0;
    for (int j = 0; j <= len; ++j) {
      const bool end = j == len;
      const int c = end ? 0 : s[j];
      if (!br.Leg(e, lo, hi, svc[prev], tt[prev * n + c],
                  end ? br.emin : d_.open[c], end ? d_.tend[w] : d_.close[c],
                  end ? 0 : svc[c], f, &lo, &hi)) {
        return false;
      }
      std::swap(e, f);
      prev = c;
    }
    return BdFits(s, len, w) && BrkSubOk(s, len, w);  // [dot15] [dot18]
  }
  // [patch brk] BreakFits of the route {c} for vehicle w, cached per
  // vehicle class.
  bool SingleBreakFits(int w, int c) {
    char& x = single_ok_[static_cast<size_t>(d_.vehicle_class[w]) *
                             (d_.m + 1) + c];
    if (x == 0) x = BreakFits(&c, 1, w) ? 1 : 2;
    return x == 1;
  }
  // [patch brk] Exact break check of visit c at gap i (between path
  // positions i and i + 1, nodes prev and next) of a route whose break
  // schedule under vehicle w (with breaks) is E, L, R (see BreakTimes).
  bool BreakInsertOk(const std::vector<int64_t>& E,
                     const std::vector<int64_t>& L, const std::vector<int>& R,
                     int w, int i, int prev, int c, int next) const {
    const FastIlsBreaks& br = d_.brk[d_.brk_class[w]];
    const int K = br.nb + 1;
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    return br.InsertOk(E.data() + static_cast<size_t>(i) * K, R[2 * i],
                       R[2 * i + 1], br.svc[prev], tt[prev * n + c],
                       d_.open[c], d_.close[c], br.svc[c], tt[c * n + next],
                       L.data() + static_cast<size_t>(i + 1) * K);
  }
