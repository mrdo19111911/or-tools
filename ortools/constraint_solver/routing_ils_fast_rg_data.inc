// Fragment of routing_ils.cc (textual include): [d25b] data of the range
// dimensions (FastIlsData::rg) and of the soft bounds on route ends
// (FastIlsData::eb), see routing_ils_fast_rg_model.inc. No RoutingModel here.
namespace {

struct FastIlsRg {
  bool on = false;
  int k = 0;  // number of range dimensions
  // Dimension e, local node a >= 1: cumul window [lo, hi], slack [s0, s1],
  // all at [e * n + a] (n = m + 1).
  std::vector<int64_t> lo, hi, s0, s1;
  // Vehicle v, at [e * num_vehicles + v]: start cumul, start slack and end
  // cumul ranges (within the capacity), capacity.
  std::vector<int64_t> slo, shi, ss0, ss1, elo, ehi, cap;
  // Transits: matrices of e back to back in m[e] (row 0: start, column 0:
  // end, [0]: start -> end), class of v cls[e * num_vehicles + v].
  std::vector<std::vector<int64_t>> m;
  std::vector<int> cls;
  std::vector<char> must;  // per vehicle: its empty route is infeasible
  std::vector<char> stn;   // per node: station (optional, slack max > 0)
  bool any_stn = false, any_must = false;

  bool SameVeh(int nv, int v, int w) const {
    for (int o = 0; o < k * nv; o += nv) {
      if (cls[o + v] != cls[o + w] || cap[o + v] != cap[o + w] ||
          slo[o + v] != slo[o + w] || shi[o + v] != shi[o + w] ||
          ss0[o + v] != ss0[o + w] || ss1[o + v] != ss1[o + w] ||
          elo[o + v] != elo[o + w] || ehi[o + v] != ehi[o + w]) {
        return false;
      }
    }
    return true;
  }
};

// Soft bounds on the end cumul of load dimensions: a used vehicle v whose
// load in dimension dim[j] is q pays Cost(j, v, q); an unused one pays 0.
struct FastIlsEb {
  bool on = false;
  std::vector<int> dim;  // index among the capacity dimensions
  struct Bound {
    int64_t base = 0;        // demand of the start
    int64_t ub = 0, cu = 0;  // upper bound, coefficient
    int64_t lb = 0, cl = 0;  // lower bound, coefficient
    bool operator==(const Bound& o) const {
      return base == o.base && ub == o.ub && cu == o.cu && lb == o.lb &&
             cl == o.cl;
    }
  };
  std::vector<Bound> b;  // [j * num_vehicles + v]
  int64_t Cost(int nv, int j, int v, int64_t q) const {
    const Bound& x = b[static_cast<size_t>(j) * nv + v];
    const int64_t e = x.base + q;
    return (e > x.ub ? x.cu * (e - x.ub) : 0) + (e < x.lb ? x.cl * (x.lb - e) : 0);
  }
  bool SameVeh(int nv, int v, int w) const {
    for (size_t j = 0; j < dim.size(); ++j) {
      if (!(b[j * nv + v] == b[j * nv + w])) return false;
    }
    return true;
  }
};

}  // namespace
