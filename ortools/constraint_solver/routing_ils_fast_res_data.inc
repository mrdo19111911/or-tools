// Fragment of routing_ils.cc (textual include): [d22b] shared resources of
// the fast path, data only (no RoutingModel; see routing_ils_fast_res_model.inc
// for the semantics). Member FastIlsData::res.
namespace {

// Resources of the single resource group, in classes (same time attributes,
// same allowed vehicles). A route of a vehicle v that needs a resource fits
// class c iff some departure d in [max(t0[v], s_lo[c]), min(smax[v], s_hi[c],
// latest departure of the route)] brings it back (waiting allowed) by
// min(t1[v], e_hi[c]); the earliest such d is the best one, and the end lower
// bounds hold by waiting. Used routes can get distinct resources iff (Hall)
// for every set T of classes, the routes whose fitting classes lie in T are
// at most the resources of T.
struct FastIlsRes {
  bool on = false;     // some vehicle needs a resource
  bool timed = false;  // some class bounds the time dimension
  int k = 0;           // classes
  std::vector<int64_t> s_lo, s_hi, e_lo, e_hi;  // per class
  std::vector<int> n;                          // per class: resources
  std::vector<int> cap;   // per set T of classes (bit mask): resources of T
  std::vector<char> need;      // per vehicle
  std::vector<uint32_t> vmask;  // per vehicle: classes it may hold
  std::vector<int64_t> t0, smax, emin, t1;  // per vehicle: own start / end

  // Vehicles of one class of the search hold the same resources.
  bool SameVeh(int v, int w) const {
    return !on || (need[v] == need[w] && vmask[v] == vmask[w]);
  }

  // Classes fitting a route of v: e_end = earliest end when leaving at
  // -infinity, total = time from the departure to the end without waiting,
  // latest = latest departure keeping every visit in its window.
  uint32_t Fits(int v, int64_t e_end, int64_t total, int64_t latest) const {
    uint32_t mask = 0;
    const uint32_t allowed = vmask[v];
    for (int c = 0; c < k; ++c) {
      if (!(allowed >> c & 1)) continue;
      const int64_t d = std::max(t0[v], s_lo[c]);
      if (d > std::min(std::min(smax[v], s_hi[c]), latest)) continue;
      const int64_t end = std::max(std::max(e_end, d + total),
                                   std::max(emin[v], e_lo[c]));
      if (end > std::min(t1[v], e_hi[c])) continue;
      mask |= uint32_t{1} << c;
    }
    return mask;
  }

  // Repair search: time by which a route of v misses its best class out of
  // the set `skip` (0 if it fits one), same arguments as Fits.
  int64_t Viol(int v, int64_t e_end, int64_t total, int64_t latest,
               uint32_t skip) const {
    int64_t best = kFastIlsResInf;
    for (int c = 0; c < k; ++c) {
      if (!(vmask[v] >> c & 1) || (skip >> c & 1)) continue;
      const int64_t d = std::max(t0[v], s_lo[c]);
      const int64_t end = std::max(std::max(e_end, d + total),
                                   std::max(emin[v], e_lo[c]));
      const int64_t x =
          std::max<int64_t>(0, d - std::min(std::min(smax[v], s_hi[c]), latest)) +
          std::max<int64_t>(0, end - std::min(t1[v], e_hi[c]));
      best = std::min(best, x);
    }
    return best;
  }

  // cap[] from n[] (k classes).
  void SetCaps() {
    cap.assign(size_t{1} << k, 0);
    for (size_t t = 1; t < cap.size(); ++t) {
      int c = 0;
      while (!(t >> c & 1)) ++c;
      cap[t] = cap[t & (t - 1)] + n[c];
    }
  }

  // Hall condition: cnt[mask] used routes whose fitting classes are `mask`
  // (cnt[0] routes fit nothing). buf: scratch.
  bool Hall(const std::vector<int>& cnt, std::vector<int>* buf) const {
    if (cnt[0] > 0) return false;
    SumSubsets(cnt, buf);
    const std::vector<int>& f = *buf;
    for (size_t t = 1; t < f.size(); ++t) {
      if (f[t] > cap[t]) return false;
    }
    return true;
  }

  // Deficiency (Hall / Koenig): used routes left without a resource by a
  // maximum matching = max over sets T of (routes fitting only T) - cap[T].
  // *witness: a set T reaching it.
  int Deficit(const std::vector<int>& cnt, std::vector<int>* buf,
              uint32_t* witness) const {
    SumSubsets(cnt, buf);
    const std::vector<int>& f = *buf;
    int def = 0;
    *witness = 0;
    for (size_t t = 0; t < f.size(); ++t) {
      if (f[t] - cap[t] > def) {
        def = f[t] - cap[t];
        *witness = t;
      }
    }
    return def;
  }

  // f[T] = sum of cnt over the masks in T.
  void SumSubsets(const std::vector<int>& cnt, std::vector<int>* buf) const {
    const size_t full = cap.size();
    std::vector<int>& f = *buf;
    f.assign(cnt.begin(), cnt.end());
    for (int c = 0; c < k; ++c) {
      const size_t b = size_t{1} << c;
      for (size_t t = 0; t < full; ++t) {
        if (t & b) f[t] += f[t ^ b];
      }
    }
  }
};

}  // namespace
