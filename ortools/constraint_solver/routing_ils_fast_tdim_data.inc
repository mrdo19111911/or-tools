// Fragment of routing_ils.cc (textual include): [d24a] data of the extra
// length limits and of the second time dimension (member FastIlsData::td,
// built by routing_ils_fast_tdim_build.inc, searched with
// routing_ils_fast_tdim_search.inc).
namespace {

struct FastIlsTdim {
  // Extra length dimensions e < k: one (m+1)x(m+1) matrix per class (row a =
  // arcs leaving local node a, node 0 = start (row) / end (column), [0] = 0),
  // all classes of e in m[e], transposes in mt[e]; class of vehicle v
  // cls[v * k + e], limit lim[v * k + e] (kFastIlsInfinity: none).
  int k = 0;
  std::vector<std::vector<int64_t>> m, mt;
  std::vector<int> cls;
  std::vector<int64_t> lim;
  // Second time dimension: matrices per class (transits, service included,
  // [0] = start -> end) and transposes; class per vehicle; window [open,
  // close] per local node; earliest start ts[v] and latest end te[v].
  bool t2 = false;
  std::vector<int64_t> tm, tmt;
  std::vector<int> tcls;
  std::vector<int64_t> open, close, ts, te;

  bool on() const { return k > 0 || t2; }
  // Same extra limits / second schedule for vehicles v and w (vehicle classes).
  bool SameVeh(int v, int w) const {
    for (int e = 0; e < k; ++e) {
      if (cls[v * k + e] != cls[w * k + e] || lim[v * k + e] != lim[w * k + e]) {
        return false;
      }
    }
    return !t2 || (tcls[v] == tcls[w] && ts[v] == ts[w] && te[v] == te[w]);
  }
};

}  // namespace
