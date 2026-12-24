// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d23b]
// exact quadratic amortized + energy route term (FastIlsXc::Route). The
// linear amortized costs and the empty used routes are folded into the fixed
// costs by FastIlsBuildXc; only Init / Run / FullCost add XcRoute (behind
// `if (xc_on_) [[unlikely]]`: models without these costs run unchanged).
  void XcSetup() {
    xc_on_ = d_.xc.on || rgb_on_;  // [d25b]
    xq_ = d_.xc.quad.empty() ? nullptr : d_.xc.quad.data();
  }
  int64_t XcRoute(int v) const {
    return d_.xc.Route(v, seq_[v]) + EbRoute(v);  // [d25b]
  }
  // Recreate hint (RecreateScan): exact quadratic amortized change of one
  // more visit on route v with len visits, -quad * (2 len + 1); 0 without.
  int64_t XcBias(int v, int len) const {
    return xq_ == nullptr ? 0 : -xq_[v] * (2 * static_cast<int64_t>(len) + 1);
  }
  int64_t XcB(int v, int len) const { return xc_on_ ? XcBias(v, len) : 0; }
  // Scope guard of ScanRoutes: the insertions of the route at hand compete
  // with `best` lowered by its bias (delta + bias < best), restored on every
  // exit of the iteration (best then holds delta + bias if it improved).
  struct XcBest {
    int64_t& best;
    const int64_t bias;
    XcBest(int64_t& b, int64_t x) : best(b), bias(x) { best -= bias; }
    ~XcBest() { best += bias; }
  };
  bool xc_on_ = false;
  const int64_t* xq_ = nullptr;  // FastIlsXc::quad, or nullptr
