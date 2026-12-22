// Fragment of routing_ils.cc (textual include): [d23c] several running load
// dimensions and more than 64 vehicle classes with allowed vehicles (plain
// data, member `md` of FastIlsData; filled by FastIlsMdimFinalize).
namespace {

// [d23c] (a) Running dimensions besides run_dim: capacity dimensions with
// negative demands (deliveries of pairs only, pair sum >= 0, see
// IsCapacityFastIlsDimension). The search keeps their per-route prefix loads
// and suffix maxima (routing_ils_fast_mdim_search.inc), checked at each
// insertion like run_dim.
// (b) Bits of the class masks (class_mask, rmask_): vbit[v] for vehicle v,
// cbit[k] for vehicle class k. Up to 64 classes (or without allowed
// vehicles) a class is its own bit (cbit[k] = k, as before d23c). With more
// classes and allowed vehicles, the classes with the same allowed column
// share one bit: exact, since class_mask only tells which vehicles may serve
// a visit; more than 64 such columns: rejected.
struct FastIlsMdim {
  std::vector<int> dims;  // (a) extra running dimensions (not run_dim)
  std::vector<int> vbit;  // (b) per vehicle
  std::vector<int> cbit;  // (b) per vehicle class
  int num_bits = 0;       // (b) bits used by class_mask
  bool wide = false;      // (b) more than 64 classes sharing bits

  int ne() const { return static_cast<int>(dims.size()); }
  // Mock data for unit tests: e extra dims 1..e, nv vehicles each its own
  // class and bit (identity, the pre-d23c meaning).
  static FastIlsMdim Mock(int e, int nv) {
    FastIlsMdim m;
    for (int k = 1; k <= e; ++k) m.dims.push_back(k);
    for (int v = 0; v < nv; ++v) {
      m.vbit.push_back(v);
      m.cbit.push_back(v);
    }
    m.num_bits = nv;
    return m;
  }
};

// [d23c] Prefix loads (len + 1 per dimension, l[0] = 0) and suffix maxima of
// a route for the extra running dimensions, position-major: x[i * ne + e].
// Pure functions (used by the search and by the mock tests).
inline void FastIlsMdimLoads(const int* seq, int len, const int64_t* demand,
                             int nd, const int* dims, int ne,
                             std::vector<int64_t>* pre,
                             std::vector<int64_t>* smax) {
  pre->resize(static_cast<size_t>(len + 1) * ne);
  smax->resize(static_cast<size_t>(len + 1) * ne);
  int64_t* l = pre->data();
  int64_t* m = smax->data();
  for (int e = 0; e < ne; ++e) l[e] = 0;
  for (int i = 0; i < len; ++i) {
    const int64_t* dem = demand + static_cast<size_t>(seq[i]) * nd;
    for (int e = 0; e < ne; ++e) l[(i + 1) * ne + e] = l[i * ne + e] + dem[dims[e]];
  }
  for (int e = 0; e < ne; ++e) m[len * ne + e] = l[len * ne + e];
  for (int i = len - 1; i >= 0; --i) {
    for (int e = 0; e < ne; ++e) {
      m[i * ne + e] = std::max(l[i * ne + e], m[(i + 1) * ne + e]);
    }
  }
}

// [d23c] Pair p at gap i, its delivery d at gap j >= i (gaps of the route
// whose loads are pre / smax): every running load stays <= cap[e] iff
// max(pre[i..j]) + qp <= cap and smax[j] + qp + qd <= cap.
inline bool FastIlsMdimPairFits(const int64_t* pre, const int64_t* smax,
                                int ne, int i, int j, const int64_t* qp,
                                const int64_t* qpd, const int64_t* cap) {
  for (int e = 0; e < ne; ++e) {
    if (smax[j * ne + e] + qpd[e] > cap[e]) return false;
    const int64_t room = cap[e] - qp[e];
    for (int k = i; k <= j; ++k) {
      if (pre[k * ne + e] > room) return false;
    }
  }
  return true;
}

}  // namespace
