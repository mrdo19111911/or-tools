// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25d] range
// dimensions whose transits depend on the origin only, start cumuls possibly
// linked (FastIlsData::cq). Replaces RgCompute / RgChain of [d25b], which know
// nothing of the links; same meaning, other route state.
// For dimension e and gap p = 0..len (between positions p and p + 1), the
// cumul with which the visit after the gap is reached, before its own limits,
// is any integer of [max(Lo, S + G0), min(Hi, S + G1)] when the route starts
// with cumul S in [A0, A1]; the rest of the route needs it in [B0, B1].
// 8 values at [8 * (e * (len + 1) + p)]: Lo Hi B0 B1 A0 A1 G0 G1.
// Visits put in the gap turn [B0, B1] into what the first of them needs, hence
// an interval of S per dimension; the dimensions are independent once S is
// given, so the insertion is feasible iff the intervals of every group of
// linked dimensions have a common S. Exact, O(1) per gap and dimension, also
// for a route that is infeasible as it is.
  bool CqCompute(const int* s, int len, int w, std::vector<int64_t>* st) const {
    const FastIlsRg& r = d_.rg;
    const FastIlsCq& q = d_.cq;
    const int nv = d_.num_vehicles;
    const size_t n4 = static_cast<size_t>(4) * (d_.m + 1);
    st->resize(static_cast<size_t>(8) * q.k * (len + 1));
    int64_t gl[kFastIlsRgMaxDims], gh[kFastIlsRgMaxDims];
    bool ok = true;
    for (int e = 0; e < q.k; ++e) {
      const int o = e * nv + w;
      const int64_t* nd = q.node[e].data() + n4 * r.cls[o];
      const int64_t cap = r.cap[o];
      int64_t* x = st->data() + static_cast<size_t>(8) * e * (len + 1);
      int64_t lo = -kFastIlsCqFar, hi = kFastIlsCqFar;
      int64_t a0 = r.slo[o], a1 = r.shi[o], g0 = q.d0[o], g1 = q.d1[o];
      for (int p = 0; p <= len; ++p) {
        int64_t* y = x + 8 * p;
        y[0] = lo;
        y[1] = hi;
        y[4] = a0;
        y[5] = a1;
        y[6] = g0;
        y[7] = g1;
        if (p == len) break;
        const int64_t* c = nd + 4 * s[p];
        const int64_t top = std::min(c[1], cap);
        if (lo > top || hi < c[0]) a0 = kFastIlsCqFar, a1 = -kFastIlsCqFar;
        a0 = std::max(a0, c[0] - g1);
        a1 = std::min(a1, top - g0);
        lo = std::max(lo, c[0]) + c[2];
        hi = std::min(kFastIlsCqFar, std::min(hi, top) + c[3]);
        g0 += c[2];
        g1 = std::min(kFastIlsCqFar, g1 + c[3]);
      }
      int64_t b0 = r.elo[o], b1 = r.ehi[o];
      for (int p = len;; --p) {
        if (b0 > b1) b0 = kFastIlsCqFar, b1 = -kFastIlsCqFar;
        x[8 * p + 2] = b0;
        x[8 * p + 3] = b1;
        if (p == 0) break;
        const int64_t* c = nd + 4 * s[p - 1];
        const int64_t l = b0 - c[3], h = b1 - c[2];
        const bool none = b0 > b1;
        b0 = none ? kFastIlsCqFar : std::max(c[0], l);
        b1 = none ? -kFastIlsCqFar : std::min({c[1], cap, h});
      }
      // The whole route: from the start to the needs of its first gap.
      const int64_t sl = std::max(r.slo[o], b0 - q.d1[o]) - q.off[o];
      const int64_t sh = std::min(r.shi[o], b1 - q.d0[o]) - q.off[o];
      const int g = q.grp[o];
      gl[e] = g == e ? sl : 0;
      gh[e] = g == e ? sh : 0;
      gl[g] = std::max(gl[g], sl);
      gh[g] = std::min(gh[g], sh);
      ok &= gl[g] <= gh[g];
    }
    return ok;
  }
  // Visits mid[0..cnt) at gap i of the route with state st (len visits),
  // vehicle w.
  bool CqChain(const std::vector<int64_t>& st, int len, int w, int i,
               const int* mid, int cnt) const {
    const FastIlsRg& r = d_.rg;
    const FastIlsCq& q = d_.cq;
    const int nv = d_.num_vehicles;
    const size_t n4 = static_cast<size_t>(4) * (d_.m + 1);
    int64_t gl[kFastIlsRgMaxDims], gh[kFastIlsRgMaxDims];
    for (int e = 0; e < q.k; ++e) {
      const int o = e * nv + w;
      const int64_t* y = st.data() + 8 * (static_cast<size_t>(e) * (len + 1) + i);
      const int64_t* nd = q.node[e].data() + n4 * r.cls[o];
      int64_t b0 = y[2], b1 = y[3];
      for (int j = cnt - 1; j >= 0; --j) {
        const int64_t* c = nd + 4 * mid[j];
        b0 = std::max(c[0], b0 - c[3]);
        b1 = std::min({c[1], r.cap[o], b1 - c[2]});
        if (b0 > b1) return false;
      }
      if (y[0] > b1 || y[1] < b0) return false;
      const int64_t sl = std::max(y[4], b0 - y[7]) - q.off[o];
      const int64_t sh = std::min(y[5], b1 - y[6]) - q.off[o];
      const int g = q.grp[o];
      if (g == e) {
        gl[e] = sl;
        gh[e] = sh;
      } else {
        gl[g] = std::max(gl[g], sl);
        gh[g] = std::min(gh[g], sh);
      }
      if (gl[g] > gh[g]) return false;
    }
    return true;
  }

  // Ruin (before RebuildArcs(v)): signed loads can make what is left of a
  // route infeasible. Most of the time the removed visits it needs go back at
  // their place; otherwise the recreate may repair it, or fail.
  // Returns true if route v is settled (nothing left to RgFixRuin).
  bool CqFixRuin(int v) {
    std::vector<int>& s = seq_[v];
    const std::vector<char>& stn = d_.rg.stn;
    bool visits = false;
    for (const int x : s) visits |= stn[x] == 0;
    if (!visits) return false;
    if (CqCompute(s.data(), s.size(), v, &rg_tst_)) return true;
    if (RandInt(8) == 0) return !d_.rg.any_stn;
    cq_buf_ = bak_seq_[v];
    if (!CqCompute(cq_buf_.data(), cq_buf_.size(), v, &rg_tst_)) return false;
    const bool back = (rng_() & 1) != 0;
    const int len = cq_buf_.size();
    for (int j = 0, at = back ? len - 1 : 0; j < len; ++j) {
      const int x = cq_buf_[at];
      bool out = false;
      if (route_of_[x] != v) {
        cq_buf_.erase(cq_buf_.begin() + at);
        out = CqCompute(cq_buf_.data(), cq_buf_.size(), v, &rg_tst_);
        if (!out) cq_buf_.insert(cq_buf_.begin() + at, x);
      }
      at += back ? -1 : (out ? 0 : 1);
    }
    for (const int x : cq_buf_) {
      if (route_of_[x] == v) continue;
      route_of_[x] = v;
      removed_.erase(std::find(removed_.begin(), removed_.end(), x));
      for (int k = 0; k < d_.num_dims; ++k) {
        load_[v * d_.num_dims + k] += d_.demand[x * d_.num_dims + k];
      }
    }
    s = cq_buf_;
    return true;
  }
  // Start of the recreate: mandatory unloads before the visits they serve.
  void CqBegin() {
    if (!d_.cq.any_first || RandInt(4) == 0) return;
    const std::vector<char>& first = d_.cq.first;
    std::stable_partition(removed_.begin(), removed_.end(),
                          [&first](int c) { return first[c] != 0; });
  }

  // Members (initialized after d_).
  const bool cq_on_ = d_.cq.on;
  std::vector<int> cq_buf_;
