// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d23d fix4]:
// cache-friendly DepTimes / DepInsAt. Included at the end of
// routing_ils_fast_dep_search.inc, which dispatches here when the table is on.
//
// When the arc functions have the compact form (FastIlsDepData::cs, at most 6
// steps) and the time matrices fit int32, the search keeps one aligned 32-byte
// record per arc: extra time per step in [0, ns), M in [6], matrix time in [7].
// A route's schedule then reads one cache line per arc (instead of the matrix
// plus the function's record) and the step of a load is found without
// data-dependent branches. Results are identical to the generic path
// (env ORT_DEP_NOCS=1 keeps the generic path, for A/B runs).
  static constexpr int kDepCsW = 8;
  mutable std::vector<int32_t> dep_cs_;
  mutable size_t dep_cs0_ = 0;
  mutable int dep_cs_st_ = 0;  // 0: not built, 1: on, 2: off
  mutable std::vector<uint8_t> dep_mr_;

  bool DepCsOn() const {
    if (dep_cs_st_ == 0) [[unlikely]] DepCsInit();
    return dep_cs_st_ == 1;
  }
  void DepCsInit() const {
    dep_cs_st_ = 2;
    const FastIlsDepData& D = d_.dep;
    if (!D.cs || D.ns > 6 || d_.tt.size() < D.arc.size()) return;
    if (std::getenv("ORT_DEP_NOCS") != nullptr) return;
    constexpr int64_t kMax = std::numeric_limits<int32_t>::max();
    for (size_t a = 0; a < D.arc.size(); ++a) {
      if (d_.tt[a] < -kMax || d_.tt[a] > kMax) return;
    }
    dep_cs_.assign(D.arc.size() * kDepCsW + 16, 0);
    dep_cs0_ = (64 - reinterpret_cast<uintptr_t>(dep_cs_.data()) % 64) % 64 / 4;
    for (size_t a = 0; a < D.arc.size(); ++a) {
      int32_t* r = dep_cs_.data() + dep_cs0_ + a * kDepCsW;
      const int32_t* g = D.Rec(a);
      for (int i = 0; i < D.ns; ++i) r[i] = g[i];
      r[6] = g[FastIlsDepData::kCsW - 1];
      r[7] = static_cast<int32_t>(d_.tt[a]);
    }
    // Byte per arc: M <= (t * mr + 127) >> 7 with t its matrix time (255:
    // read the record). The fast acceptance of DepInsAtCs then reads only
    // the matrix entries the caller's O(1) check just loaded.
    dep_mr_.assign(D.arc.size(), 255);
    for (size_t a = 0; a < D.arc.size(); ++a) {
      const int64_t m = D.Mx(a), x = d_.tt[a];
      if (m <= 0) {
        dep_mr_[a] = 0;
      } else if (x > 0) {
        const int64_t r = (128 * m + x - 1) / x;
        if (r < 255) dep_mr_[a] = static_cast<uint8_t>(r);
      }
    }
    dep_cs_st_ = 1;
    dep_cs_chk_ = std::getenv("ORT_DEP_CSCHECK") != nullptr;
  }
  // ORT_DEP_CSCHECK=1: every DepTimesCs (and DepInsAtCs at each position for
  // a few visits) against the generic path; mismatches on stderr.
  mutable bool dep_cs_chk_ = false;
  mutable int64_t dep_cs_bad_ = 0, dep_cs_n_ = 0;
  void DepCsCheck(const std::vector<int>& s, int w, const std::vector<int64_t>& es,
                  const std::vector<int64_t>& ls, bool r) const {
    std::vector<int64_t> e2(es.size()), l2;
    dep_cs_st_ = 2;
    const bool r2 = DepTimes(s, w, &e2, &l2);
    int bad = (r2 != r) + (e2 != es) + (l2 != ls);
    const int len = s.size();
    for (int i = 0; i <= len; ++i) {
      for (int c = 1 + (i * 7) % 13; c <= d_.m; c += 37) {
        dep_cs_st_ = 2;
        const bool a = DepInsAt(s, w, es.data(), ls.data(), i, c);
        dep_cs_st_ = 1;
        bad += a != DepInsAtCs(s, w, es.data(), ls.data(), i, c);
      }
    }
    dep_cs_st_ = 1;
    ++dep_cs_n_;
    if (bad > 0 && ++dep_cs_bad_ <= 5) {
      fprintf(stderr, "fastils dep cs MISMATCH %d (route len %d)\n", bad, len);
    }
    if ((dep_cs_n_ & 65535) == 0) {
      fprintf(stderr, "fastils dep cs check %lld calls %lld bad\n",
              static_cast<long long>(dep_cs_n_), static_cast<long long>(dep_cs_bad_));
    }
  }
  // Records of time class tc: arc (a, b) at + (a * n + b) * kDepCsW.
  const int32_t* DepCsRows(int tc) const {
    return dep_cs_.data() + dep_cs0_ + d_.dep.Id(tc, 0, 0) * kDepCsW;
  }

  // DepTimes (routing_ils_fast_dep_search.inc) on the records.
  bool DepTimesCs(const std::vector<int>& s, int w, std::vector<int64_t>* es_out,
                  std::vector<int64_t>* ls_out) const {
    const FastIlsDepData& D = d_.dep;
    const int len = s.size();
    const int P = len + 2;
    const size_t n = d_.m + 1;
    const int ns = D.ns;
    const int tc = d_.time_class[w];
    const int32_t* R = DepCsRows(tc);
    const int64_t* dem = d_.demand.data() + D.k;
    const size_t nd = D.nd;
    ls_out->resize(3 * P);
    int64_t* es = es_out->data();
    int64_t* ls = ls_out->data();
    int64_t* lp = ls + P;
    int64_t* hi = ls + 2 * P;
    bool bad = false;
    int64_t t = d_.tstart[w];
    es[0] = t;
    lp[0] = 0;
    int64_t load = D.sd[w];
    size_t prev = 0;
    for (int k = 0; k < len; ++k) {
      const int c = s[k];
      const int32_t* r = R + (prev * n + c) * kDepCsW;
      t = std::max<int64_t>(t + r[7] + r[D.Step(lp[k])], d_.open[c]);
      bad |= t > d_.close[c];
      es[k + 1] = t;
      lp[k + 1] = load;
      load += dem[c * nd];
      prev = c;
    }
    {
      const int32_t* r = R + prev * n * kDepCsW;
      t += int64_t{r[7]} + r[D.Step(lp[len])];
    }
    es[len + 1] = t;
    lp[len + 1] = load;
    bad |= t > d_.tend[w];
    const int64_t room = std::max<int64_t>(0, DepRmax(tc) - (load - D.sd[w]));
    int64_t tl = d_.tend[w], th = tl;
    ls[len + 1] = tl;
    hi[len + 1] = th;
    size_t next = 0;
    for (int k = len - 1; k >= 0; --k) {
      const int c = s[k];
      const int32_t* r = R + (c * n + next) * kDepCsW;
      // Smallest / largest extra time on loads [lp, lp + room] (GLo / GHi).
      const int64_t x = std::max<int64_t>(lp[k + 1], 0);
      const int i0 = D.Step(x), j0 = D.Step(x + room);
      int64_t gl = r[i0], gh = gl;
      for (int i = 0; i < ns; ++i) {
        const int64_t y = r[i];
        const bool in = i > i0 && i <= j0;
        gl = in ? std::min(gl, y) : gl;
        gh = in ? std::max(gh, y) : gh;
      }
      tl = std::min(tl - r[7] - gl, d_.close[c]);
      th = std::min(th - r[7] - gh, d_.close[c]);
      if (th < d_.open[c]) th = kDepNone;
      ls[k + 1] = tl;
      hi[k + 1] = th;
      next = c;
    }
    const int64_t t0 = R[next * kDepCsW + 7];
    ls[0] = tl - t0;
    hi[0] = th - t0;
    return bad;
  }

  // DepInsAt (routing_ils_fast_dep_search.inc) on the records.
  bool DepInsAtCs(const std::vector<int>& s, int w, const int64_t* es,
                  const int64_t* ls, int i, int c) const {
    const FastIlsDepData& D = d_.dep;
    const int len = s.size();
    const int P = len + 2;
    const size_t n = d_.m + 1;
    const int tc = d_.time_class[w];
    const int32_t* R = DepCsRows(tc);
    const int64_t* lp = ls + P;
    const size_t prev = i > 0 ? s[i - 1] : 0;
    const size_t next = i < len ? s[i] : 0;
    const size_t a1 = prev * n + c, a2 = c * n + next;
    const int64_t q = d_.demand[static_cast<size_t>(c) * D.nd + D.k];
    const bool in_room = q <= DepRmax(tc) - (lp[len + 1] - D.sd[w]);
    const int32_t* r1 = R + a1 * kDepCsW;
    const int32_t* r2 = R + a2 * kDepCsW;
    {
      const int64_t* tt = d_.Tt(tc);
      const uint8_t* mr = dep_mr_.data() + D.Id(tc, 0, 0);
      const int64_t t1 = tt[a1], t2 = tt[a2];
      const int64_t m1 = mr[a1] == 255 ? r1[6] : (t1 * mr[a1] + 127) >> 7;
      const int64_t m2 = mr[a2] == 255 ? r2[6] : (t2 * mr[a2] + 127) >> 7;
      const int64_t eu = std::max(d_.open[c], es[i] + t1 + m1);
      if (in_room && eu <= d_.close[c] && eu + t2 + m2 <= ls[2 * P + i + 1]) {
        return true;
      }
    }
    const int64_t ec =
        std::max<int64_t>(d_.open[c], es[i] + r1[7] + r1[D.Step(lp[i])]);
    if (ec > d_.close[c]) return false;
    int64_t t = ec + r2[7] + r2[D.Step(lp[i + 1])];
    if (t > ls[i + 1]) return false;
    for (int k = i; k < len; ++k) {
      const size_t a = s[k];
      if (in_room && t <= ls[2 * P + k + 1]) return true;
      t = std::max(t, d_.open[a]);
      if (t > d_.close[a]) return false;
      const size_t b = k + 1 < len ? s[k + 1] : 0;
      const int32_t* r = R + (a * n + b) * kDepCsW;
      t += int64_t{r[7]} + r[D.Step(lp[k + 1] + q)];
    }
    return t <= d_.tend[w];
  }
