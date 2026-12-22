// Fragment of routing_ils.cc (textual include): [d23b] path energy costs
// (RoutingModel::SetPathEnergyCost(s)OfVehicle) on the fast path: pure data
// and the exact cost of one route, as PathEnergyCostConstraint computes it
// (graph_constraints.cc PropagatePath):
//   for every arc i -> next of the route (start included, end excluded):
//     F = cumul of the force dimension at next, d = distance transit at i,
//     below += min(T, F) * d, above += max(0, F - T) * d;
//   cost = below * cost_below + above * cost_above (CapAdd / CapProd).
// The force dimension is a capacity dimension of the fast path (unary
// transits, slack 0 at the visits): F at the first visit = cumul min of the
// start + start transit, then + the transit of each visit. The distance
// dimension has zero slacks everywhere: d = its fixed transit (matrices per
// (transit class, start, end), [0] = transit(start, end)).
// Filled by FastIlsBuildXc (routing_ils_fast_amort_build.inc).
namespace {

struct FastIlsXcEnergy {
  int n = 0;                     // m + 1 local nodes (0: start / end)
  std::vector<int64_t> fdem;     // per local node: force transit
  std::vector<int64_t> f0;       // per vehicle: force cumul at first visit
  std::vector<int64_t> dist;     // num_classes * n * n distance transits
  std::vector<int> dclass;       // per vehicle: distance matrix
  std::vector<int64_t> thr, below, above;  // per vehicle
  std::vector<char> on;          // per vehicle: not EnergyCost::IsNull()

  const int64_t* D(int v) const {
    return dist.data() + static_cast<size_t>(dclass[v]) * n * n;
  }
  // Energy terms of one arc of length d arriving with force f.
  void Arc(int64_t t, int64_t f, int64_t d, int64_t* eb, int64_t* ea) const {
    CapAddTo(CapProd(std::min(t, f), d), eb);
    CapAddTo(CapProd(std::max<int64_t>(0, CapSub(f, t)), d), ea);
  }
  int64_t Cost(int v, int64_t eb, int64_t ea) const {
    return CapAdd(CapProd(eb, below[v]), CapProd(ea, above[v]));
  }
  // Exact energy cost of the non-empty route s (local nodes) of vehicle v.
  int64_t Route(int v, const std::vector<int>& s) const {
    if (!on[v] || s.empty()) return 0;
    const int64_t* dm = D(v);
    const int64_t t = thr[v];
    int64_t f = f0[v], eb = 0, ea = 0;
    if (t == 0) {
      // Linear above 0 (SetPathEnergyCostOfVehicle): no min / max.
      int64_t e = CapProd(f, dm[s[0]]);
      for (size_t i = 1; i < s.size(); ++i) {
        f = CapAdd(f, fdem[s[i - 1]]);
        CapAddTo(CapProd(f, dm[static_cast<size_t>(s[i - 1]) * n + s[i]]), &e);
      }
      f = CapAdd(f, fdem[s.back()]);
      CapAddTo(CapProd(f, dm[static_cast<size_t>(s.back()) * n]), &e);
      return CapProd(e, above[v]);
    }
    Arc(t, f, dm[s[0]], &eb, &ea);
    for (size_t i = 1; i < s.size(); ++i) {
      f = CapAdd(f, fdem[s[i - 1]]);
      Arc(t, f, dm[static_cast<size_t>(s[i - 1]) * n + s[i]], &eb, &ea);
    }
    f = CapAdd(f, fdem[s.back()]);
    Arc(t, f, dm[static_cast<size_t>(s.back()) * n], &eb, &ea);
    return Cost(v, eb, ea);
  }
  // Energy of the empty route of v (counted only when used when empty).
  int64_t Empty(int v) const {
    if (!on[v]) return 0;
    int64_t eb = 0, ea = 0;
    Arc(thr[v], f0[v], D(v)[0], &eb, &ea);
    return Cost(v, eb, ea);
  }
};

}  // namespace
