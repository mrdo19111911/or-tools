// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d24a] extra
// length limits and second time dimension (FastIlsData::td).
// State of route v, recomputed from seq_[v] on demand (XlEnsure) once marked
// stale (XlDirty: RebuildArcs, ScanApply, Revert):
//   xl_[v * k + e]: length under extra dimension e (<= limit unless xbad_[v]);
//   xe_[v][p] / xL_[v][p], p = 0..len+1 (0 start, len+1 end): earliest and
//   latest second-dimension times of the visit at position p.
// Checks (O(k) per gap, O(1) for the second schedule):
// - RecreateScan gap i: XlSel(v, c) in select_run, XlPos(i) in run_ok;
//   empty route / fresh vehicle: XlFits1(v, c);
// - pair (c at gap i, c2 at gap j >= i): XlPairOk (PairRouteOk), O(j - i);
// - upgrade (route v on vehicle w + c): XlUpSel(v, w, c), XlGap(i, prev, next);
// - whole route v on w: XlUpFits (RouteFits);
// - safety nets (exact recomputation): XlRouteOk (PopRoutesOk),
//   XlNetOk (main loop), XlAllOk (end of Init).
// Recreate runs its generic scan when td.on() (hetero_ and ext_ set).
  void XlDirty(int v) {
    xd_[v] = 1;
    if (rg_on_) RgDirty(v);  // [d25b]
    if (uc_on_) UcDirty(v);  // [d25c]
  }
  // Lengths and schedule of s (len visits) under vehicle w; false if a limit
  // or a window is broken.
  bool XlCompute(const int* s, int len, int w, int64_t* lens,
                 std::vector<int64_t>* E, std::vector<int64_t>* L) const {
    const FastIlsTdim& t = d_.td;
    const int n = d_.m + 1;
    const size_t nn = static_cast<size_t>(n) * n;
    bool ok = true;
    for (int e = 0; e < xk_; ++e) {
      const int64_t* mm = t.m[e].data() + nn * t.cls[w * xk_ + e];
      int64_t l = 0;
      int prev = 0;
      for (int i = 0; i < len; ++i) {
        l += mm[prev * n + s[i]];
        prev = s[i];
      }
      if (len > 0) l += mm[prev * n];
      lens[e] = l;
      ok &= l <= t.lim[w * xk_ + e];
    }
    if (!t.t2) return ok;
    const int64_t* tm = t.tm.data() + nn * t.tcls[w];
    E->resize(len + 2);
    L->resize(len + 2);
    int64_t* ee = E->data();
    int64_t* ll = L->data();
    ee[0] = t.ts[w];
    int prev = 0;
    for (int i = 0; i < len; ++i) {
      ee[i + 1] = std::max(t.open[s[i]], ee[i] + tm[prev * n + s[i]]);
      ok &= ee[i + 1] <= t.close[s[i]];
      prev = s[i];
    }
    ee[len + 1] = ee[len] + tm[prev * n];
    ok &= ee[len + 1] <= t.te[w];
    ll[len + 1] = t.te[w];
    int next = 0;
    for (int i = len - 1; i >= 0; --i) {
      ll[i + 1] = std::min(t.close[s[i]], ll[i + 2] - tm[s[i] * n + next]);
      next = s[i];
    }
    ll[0] = std::min(t.ts[w], ll[1] - tm[next]);
    return ok;
  }
  void XlEnsure(int v) const {
    if (!xd_[v]) return;
    xd_[v] = 0;
    const std::vector<int>& s = seq_[v];
    xbad_[v] = !XlCompute(s.data(), s.size(), v, xl_.data() + v * xk_,
                          xt2_ ? &xe_[v] : nullptr, xt2_ ? &xL_[v] : nullptr);
  }
  // Selection of vehicle w (matrices), route s (len visits) with lengths
  // `lens` and schedule E / L, customer c.
  void XlSet(int w, const int* s, int len, const int64_t* lens,
             const int64_t* E, const int64_t* L, int c) {
    const FastIlsTdim& t = d_.td;
    const size_t n = d_.m + 1;
    const size_t nn = n * n;
    xs_ = s;
    xs_len_ = len;
    for (int e = 0; e < xk_; ++e) {
      const size_t o = nn * t.cls[w * xk_ + e];
      xm_[e] = t.m[e].data() + o;
      xr_[e] = xm_[e] + c * n;
      xc_[e] = t.mt[e].data() + o + c * n;
      xroom_[e] = t.lim[w * xk_ + e] - lens[e];
    }
    if (xt2_) {
      const size_t o = nn * t.tcls[w];
      xtm_ = t.tm.data() + o;
      xtr_ = xtm_ + c * n;
      xtc_ = t.tmt.data() + o + c * n;
      xE_ = E;
      xL2_ = L;
      xo_ = t.open[c];
      xcl_ = t.close[c];
    }
  }
  void XlSel(int v, int c) {
    if (rg_on_) RgSel(v, c);  // [d25b]
    if (uc_on_) UcSel(v, c);  // [d25c]
    XlEnsure(v);
    xsbad_ = xbad_[v];
    const std::vector<int>& s = seq_[v];
    XlSet(v, s.data(), s.size(), xl_.data() + v * xk_,
          xt2_ ? xe_[v].data() : nullptr, xt2_ ? xL_[v].data() : nullptr, c);
  }
  // Gap i (between prev and next) of the selected route.
  bool XlGap(int i, int prev, int next) const {
    if (xsbad_) return false;
    if (rg_on_ && !RgGap(i, prev, next)) return false;  // [d25b]
    const int n = d_.m + 1;
    for (int e = 0; e < xk_; ++e) {
      if (xc_[e][prev] + xr_[e][next] - xm_[e][prev * n + next] > xroom_[e]) {
        return false;
      }
    }
    if (uc_on_ && !UcGap(i)) return false;  // [d25c]
    if (!xt2_) return true;
    const int64_t ec = std::max(xo_, xE_[i] + xtc_[prev]);
    return ec <= xcl_ && ec + xtr_[next] <= xL2_[i + 1];
  }
  bool XlPos(int i) const {
    return XlGap(i, i > 0 ? xs_[i - 1] : 0, i < xs_len_ ? xs_[i] : 0);
  }
  // c alone on vehicle v.
  bool XlFits1(int v, int c) {
    const int64_t lens[kFastIlsTdimMaxLen] = {0, 0, 0, 0};
    int64_t E[2], L[2];
    E[0] = xt2_ ? d_.td.ts[v] : 0;
    L[1] = xt2_ ? d_.td.te[v] : 0;
    XlSet(v, nullptr, 0, lens, E, L, c);
    xsbad_ = false;
    if (rg_on_) RgSelEmpty(v, c);  // [d25b]
    if (uc_on_) UcSel(v, c);  // [d25c]
    return XlGap(0, 0, 0);
  }
  // Pickup c at gap i, delivery c2 at gap j >= i of route v (both inserted).
  bool XlPairOk(int v, int i, int c, int j, int c2) {
    XlEnsure(v);
    if (xbad_[v]) return false;
    if (uc_on_ && !UcPair(v, i, c, j, c2)) return false;  // [d25c]
    const FastIlsTdim& t = d_.td;
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    const int n = d_.m + 1;
    const size_t nn = static_cast<size_t>(n) * n;
    const int a = i > 0 ? s[i - 1] : 0;
    const int b = i < len ? s[i] : 0;
    const int a2 = j > i ? s[j - 1] : c;
    const int b2 = j < len ? s[j] : 0;
    for (int e = 0; e < xk_; ++e) {
      const int64_t* mm = t.m[e].data() + nn * t.cls[v * xk_ + e];
      int64_t dl = mm[a * n + c] + mm[c * n + b] - mm[a * n + b];
      dl = i == j ? mm[a * n + c] + mm[c * n + c2] + mm[c2 * n + b2] - mm[a * n + b2]
                  : dl + mm[a2 * n + c2] + mm[c2 * n + b2] - mm[a2 * n + b2];
      if (xl_[v * xk_ + e] + dl > t.lim[v * xk_ + e]) return false;
    }
    if (!xt2_) return true;
    const int64_t* tm = t.tm.data() + nn * t.tcls[v];
    const int64_t* E = xe_[v].data();
    const int64_t* L = xL_[v].data();
    int64_t x = std::max(t.open[c], E[i] + tm[a * n + c]);
    if (x > t.close[c]) return false;
    int prev = c;
    for (int p = i; p < j; ++p) {
      const int y = s[p];
      x = std::max(t.open[y], x + tm[prev * n + y]);
      if (x > t.close[y]) return false;
      if (x <= E[p + 1]) {  // back on the old schedule
        x = E[j];
        break;
      }
      prev = y;
    }
    const int64_t x2 = std::max(t.open[c2], x + tm[a2 * n + c2]);
    return x2 <= t.close[c2] && x2 + tm[c2 * n + b2] <= L[j + 1];
  }
  // Route v on vehicle w, then gaps for c (XlGap); false if v does not fit w.
  bool XlUpSel(int v, int w, int c) {
    XlEnsure(v);
    const std::vector<int>& s = seq_[v];
    if (d_.td.SameVeh(v, w)) {
      if (xbad_[v]) return false;
      XlSel(v, c);
      if (uc_on_ && !UcUpSel(v, w, c)) return false;  // [d25c]
      return !rg_on_ || RgUpSel(v, w, c);  // [d25b]
    }
    if (!XlCompute(s.data(), s.size(), w, xul_, &xuE_, &xuL_)) return false;
    xsbad_ = false;
    XlSet(w, s.data(), s.size(), xul_, xt2_ ? xuE_.data() : nullptr,
          xt2_ ? xuL_.data() : nullptr, c);
    if (uc_on_ && !UcUpSel(v, w, c)) return false;  // [d25c]
    return !rg_on_ || RgUpSel(v, w, c);  // [d25b]
  }
  bool XlUpFits(int v, int w) const {
    if (rg_on_ && !RgUpFits(v, w)) return false;  // [d25b]
    if (uc_on_ && !UcUpFits(v, w)) return false;  // [d25c]
    XlEnsure(v);
    if (d_.td.SameVeh(v, w)) return !xbad_[v];
    const std::vector<int>& s = seq_[v];
    return XlCompute(s.data(), s.size(), w, xul_, &xuE_, &xuL_);
  }
  // Exact check of route v (safety nets).
  bool XlRouteOk(int v) {
    xd_[v] = 1;
    XlEnsure(v);
    return !xbad_[v] && (!rg_on_ || RgRouteOk(v));  // [d25b]
  }
  // Touched routes (main loop, after Recreate).
  bool XlNetOk() {
    if (uc_on_ && !UcNetOk()) return false;  // [d25c]
    for (const int v : touched_) {
      if (!XlRouteOk(v)) return false;
    }
    return true;
  }
  bool XlAllOk() {
    if (uc_on_ && !UcAllOk()) return false;  // [d25c]
    for (int v = 0; v < d_.num_vehicles; ++v) {
      if (!XlRouteOk(v)) return false;
    }
    return true;
  }

  // Members (initialized in this order, after d_).
  const bool xl_on_ = d_.td.on() || d_.rg.on || d_.uc.on;  // [d25b] [d25c]
  const int xk_ = d_.td.k;
  const bool xt2_ = d_.td.t2;
  mutable std::vector<char> xd_ = std::vector<char>(xl_on_ ? d_.num_vehicles : 0, 1);
  mutable std::vector<char> xbad_ = std::vector<char>(xl_on_ ? d_.num_vehicles : 0, 0);
  mutable std::vector<int64_t> xl_ =
      std::vector<int64_t>(xl_on_ ? static_cast<size_t>(d_.num_vehicles) * xk_ : 0);
  mutable std::vector<std::vector<int64_t>> xe_ = std::vector<std::vector<int64_t>>(
      xt2_ ? d_.num_vehicles : 0, std::vector<int64_t>(2, 0));
  mutable std::vector<std::vector<int64_t>> xL_ = xe_;
  mutable int64_t xul_[kFastIlsTdimMaxLen] = {0, 0, 0, 0};  // XlUpSel / XlUpFits
  mutable std::vector<int64_t> xuE_, xuL_;
  // Selection (XlSet).
  const int* xs_ = nullptr;
  int xs_len_ = 0;
  bool xsbad_ = false;
  const int64_t* xm_[kFastIlsTdimMaxLen] = {};
  const int64_t* xr_[kFastIlsTdimMaxLen] = {};
  const int64_t* xc_[kFastIlsTdimMaxLen] = {};
  int64_t xroom_[kFastIlsTdimMaxLen] = {0, 0, 0, 0};
  const int64_t* xtm_ = nullptr;
  const int64_t* xtr_ = nullptr;
  const int64_t* xtc_ = nullptr;
  const int64_t* xE_ = nullptr;
  const int64_t* xL2_ = nullptr;
  int64_t xo_ = 0, xcl_ = 0;
