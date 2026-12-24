// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25b] range
// dimensions (FastIlsData::rg: fuel, bounded waiting) and soft bounds on the
// route end loads (FastIlsData::eb).
// State of route v, recomputed on demand (RgEnsure) once marked stale
// (RgDirty, hooked in XlDirty): for dimension e and position p = 0..len+1 (0
// start, len+1 end) 4 values at [4 * (e * (len + 2) + p)]:
//   F = [Fl, Fh]: cumuls at p reachable from the start,
//   B = [Bl, Bh]: cumuls at p from which the rest of the route is feasible
// (integer intervals, empty: l > h). Inserting visits between positions i and
// i + 1 is feasible iff the interval propagated from F[i] through them meets
// B[i + 1] (RgChain): exact, also when the route itself is infeasible (after a
// ruin), an insertion may then repair it.
// The checks are called from the Xl* functions (xl_on_ covers rg_on_).
  static constexpr int64_t kRgNone = int64_t{1} << 60;  // empty interval bound
  static constexpr int64_t kRgBig = int64_t{1} << 50;   // see RgBias

  void RgDirty(int v) { rgd_[v] = 1; }
  // F and B of s (len visits) under vehicle w; false if infeasible.
  bool RgCompute(const int* s, int len, int w, std::vector<int64_t>* st) const {
    if (cq_on_) return CqCompute(s, len, w, st);  // [d25d]
    const FastIlsRg& r = d_.rg;
    const int n = d_.m + 1;
    const size_t nn = static_cast<size_t>(n) * n;
    const int nv = d_.num_vehicles;
    st->resize(static_cast<size_t>(4) * r.k * (len + 2));
    bool ok = true;
    for (int e = 0; e < r.k; ++e) {
      const int64_t* mm = r.m[e].data() + nn * r.cls[e * nv + w];
      const int64_t* lo = r.lo.data() + static_cast<size_t>(e) * n;
      const int64_t* hi = r.hi.data() + static_cast<size_t>(e) * n;
      const int64_t* s0 = r.s0.data() + static_cast<size_t>(e) * n;
      const int64_t* s1 = r.s1.data() + static_cast<size_t>(e) * n;
      const int o = e * nv + w;
      const int64_t cap = r.cap[o];
      int64_t* q = st->data() + static_cast<size_t>(4) * e * (len + 2);
      int64_t l = r.slo[o], h = r.shi[o], a0 = r.ss0[o], a1 = r.ss1[o];
      int prev = 0;
      q[0] = l;
      q[1] = h;
      for (int i = 0; i <= len; ++i) {
        const int c = i < len ? s[i] : 0;
        if (l <= h) {
          const int64_t t = mm[static_cast<size_t>(prev) * n + c];
          l = std::max(l + a0 + t, i < len ? lo[c] : r.elo[o]);
          h = std::min(h + a1 + t, i < len ? std::min(hi[c], cap) : r.ehi[o]);
        }
        if (l > h) l = kRgNone, h = -kRgNone;
        q[4 * (i + 1)] = l;
        q[4 * (i + 1) + 1] = h;
        a0 = s0[c];
        a1 = s1[c];
        prev = c;
      }
      ok &= l <= h;
      l = r.elo[o];
      h = r.ehi[o];
      if (l > h) l = kRgNone, h = -kRgNone;
      q[4 * (len + 1) + 2] = l;
      q[4 * (len + 1) + 3] = h;
      int next = 0;
      for (int i = len - 1; i >= -1; --i) {
        const int c = i >= 0 ? s[i] : 0;
        if (l <= h) {
          const int64_t t = mm[static_cast<size_t>(c) * n + next];
          l = std::max(l - t - (i >= 0 ? s1[c] : r.ss1[o]), i >= 0 ? lo[c] : r.slo[o]);
          h = std::min(h - t - (i >= 0 ? s0[c] : r.ss0[o]),
                       i >= 0 ? std::min(hi[c], cap) : r.shi[o]);
        }
        if (l > h) l = kRgNone, h = -kRgNone;
        q[4 * (i + 1) + 2] = l;
        q[4 * (i + 1) + 3] = h;
        next = c;
      }
    }
    return ok;
  }
  // Visits mid[0..cnt) inserted at gap i (between prev and next) of a route of
  // len visits with state st, vehicle w.
  bool RgChain(const std::vector<int64_t>& st, int len, int w, int i, int prev,
               const int* mid, int cnt, int next) const {
    if (cq_on_) return CqChain(st, len, w, i, mid, cnt);  // [d25d]
    const FastIlsRg& r = d_.rg;
    const int n = d_.m + 1;
    const size_t nn = static_cast<size_t>(n) * n;
    for (int e = 0; e < r.k; ++e) {
      const int64_t* q = st.data() + 4 * (static_cast<size_t>(e) * (len + 2) + i);
      int64_t l = q[0], h = q[1];
      if (l > h || q[6] > q[7]) return false;
      const int o = e * d_.num_vehicles + w;
      const int64_t* mm = r.m[e].data() + nn * r.cls[o];
      const size_t en = static_cast<size_t>(e) * n;
      int64_t a0 = i > 0 ? r.s0[en + prev] : r.ss0[o];
      int64_t a1 = i > 0 ? r.s1[en + prev] : r.ss1[o];
      int p = prev;
      for (int j = 0; j < cnt; ++j) {
        const int c = mid[j];
        const int64_t t = mm[static_cast<size_t>(p) * n + c];
        l = std::max(l + a0 + t, r.lo[en + c]);
        h = std::min({h + a1 + t, r.hi[en + c], r.cap[o]});
        if (l > h) return false;
        a0 = r.s0[en + c];
        a1 = r.s1[en + c];
        p = c;
      }
      const int64_t t = mm[static_cast<size_t>(p) * n + next];
      if (std::max(l + a0 + t, q[6]) > std::min(h + a1 + t, q[7])) return false;
    }
    return true;
  }
  void RgEnsure(int v) const {
    if (!rgd_[v]) return;
    rgd_[v] = 0;
    rgok_[v] = RgCompute(seq_[v].data(), seq_[v].size(), v, &rgst_[v]);
  }
  // Selection of a route state, its length, the vehicle and the visit c for
  // the gap checks (RgGap).
  void RgSet(const std::vector<int64_t>* st, int len, int w, int c) {
    rgs_ = st;
    rgs_len_ = len;
    rgs_w_ = w;
    rgs_c_ = c;
  }
  void RgSel(int v, int c) {
    RgEnsure(v);
    RgSet(&rgst_[v], seq_[v].size(), v, c);
  }
  bool RgGap(int i, int prev, int next) const {
    return RgChain(*rgs_, rgs_len_, rgs_w_, i, prev, &rgs_c_, 1, next);
  }
  // Empty route of vehicle v.
  void RgSelEmpty(int v, int c) {
    RgCompute(nullptr, 0, v, &rge_);
    RgSet(&rge_, 0, v, c);
  }
  // Route v moved to the empty vehicle w (with c inserted): v ends up empty.
  bool RgUpSel(int v, int w, int c) {
    if (d_.rg.must[v]) return false;
    RgCompute(seq_[v].data(), seq_[v].size(), w, &rgu_);
    RgSet(&rgu_, seq_[v].size(), w, c);
    return true;
  }
  // Route v on vehicle w (RouteFits: w empty, or exchanged with v).
  bool RgUpFits(int v, int w) const {
    if (d_.rg.must[v] && seq_[w].empty()) return false;
    if (d_.rg.SameVeh(d_.num_vehicles, v, w) &&
        d_.cq.SameVeh(d_.num_vehicles, v, w)) {  // [d25d]
      RgEnsure(v);
      return rgok_[v];
    }
    return RgCompute(seq_[v].data(), seq_[v].size(), w, &rgu_);
  }
  // Exact check of route v (safety nets, once per touched route).
  bool RgRouteOk(int v) {
    if (seq_[v].empty()) return !d_.rg.must[v];
    rgd_[v] = 1;
    RgEnsure(v);
    return rgok_[v];
  }

  // Soft bounds on the end loads: exact cost of route v (from load_).
  int64_t EbRoute(int v) const {
    if (!d_.eb.on || seq_[v].empty()) return 0;
    int64_t c = 0;
    for (size_t j = 0; j < d_.eb.dim.size(); ++j) {
      c += d_.eb.Cost(d_.num_vehicles, j, v,
                      load_[static_cast<size_t>(v) * d_.num_dims + d_.eb.dim[j]]);
    }
    return c;
  }
  // Exact change of EbRoute(v) with c (and r, 0: none) added to route v.
  int64_t EbAdd(int v, int c, int r) const {
    if (!d_.eb.on) return 0;
    int64_t x = -EbRoute(v);
    const int nd = d_.num_dims;
    for (size_t j = 0; j < d_.eb.dim.size(); ++j) {
      const int k = d_.eb.dim[j];
      const int64_t q = load_[static_cast<size_t>(v) * nd + k] +
                        d_.demand[static_cast<size_t>(c) * nd + k] +
                        (r > 0 ? d_.demand[static_cast<size_t>(r) * nd + k] : 0);
      x += d_.eb.Cost(d_.num_vehicles, j, v, q);
    }
    return x;
  }
  // An empty vehicle whose empty route is infeasible takes the next visit it
  // can (bonus of the insertion price only, the solution costs are exact).
  int64_t RgMust(int v) const {
    return rg_on_ && d_.rg.must[v] && seq_[v].empty() ? -kRgBig : 0;
  }
  // Price added to the insertions of c into route v (ScanRoutes, ScanFresh).
  // Opening a route pays the whole shortfall of its lower bound at once and the
  // next visits earn it back: in half of the recreates (eb_open_) an empty
  // vehicle is priced without it, or no route would ever be opened.
  int64_t RgBias(int v, int c) const {
    if (!rgb_on_) return 0;
    int64_t x = EbAdd(v, c, 0) + RgMust(v);
    if (eb_open_ && seq_[v].empty()) {
      const int nd = d_.num_dims;
      for (size_t j = 0; j < d_.eb.dim.size(); ++j) {
        const FastIlsEb::Bound& b = d_.eb.b[j * d_.num_vehicles + v];
        const int64_t e = b.base + d_.demand[static_cast<size_t>(c) * nd + d_.eb.dim[j]];
        if (e < b.lb) x -= b.cl * (b.lb - e);
      }
    }
    return x;
  }

  // Members (initialized after d_).
  bool eb_open_ = false;
  const bool rg_on_ = d_.rg.on;
  const bool rgb_on_ = d_.eb.on || (rg_on_ && d_.rg.any_must);
  mutable std::vector<char> rgd_ = std::vector<char>(rg_on_ ? d_.num_vehicles : 0, 1);
  mutable std::vector<char> rgok_ = std::vector<char>(rg_on_ ? d_.num_vehicles : 0, 0);
  mutable std::vector<std::vector<int64_t>> rgst_ =
      std::vector<std::vector<int64_t>>(rg_on_ ? d_.num_vehicles : 0);
  mutable std::vector<int64_t> rge_, rgu_;
  const std::vector<int64_t>* rgs_ = nullptr;
  int rgs_len_ = 0, rgs_w_ = 0, rgs_c_ = 0;
