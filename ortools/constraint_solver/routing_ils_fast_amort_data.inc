// Fragment of routing_ils.cc (textual include): [d23b] extra route costs of
// the fast path (member FastIlsData::xc), as RoutingModel::CloseModel builds
// them (routing.cc):
//  * amortized costs (SetAmortizedCostFactorsOfVehicle): a route of v with
//    n > 0 visits costs linear[v] - quadratic[v] * n^2 (empty route: 0, even
//    when used when empty);
//  * path energy costs (FastIlsXcEnergy, routing_ils_fast_energy_data.inc);
//  * vehicles used when empty (SetVehicleUsedWhenEmpty): the empty route of v
//    costs K[v] = GetArcCostForVehicle(Start, End, v) (no fixed cost) + its
//    energy.
// Folding: linear[v] - K[v] goes into FastIlsData::fixed[v] (paid by the
// non-empty routes only, like the fixed cost) and sum K[v] into cost_offset,
// so these need no search code. Only the quadratic and energy terms need the
// exact per-route term Route() (`on`), added where the search computes exact
// route costs (Init, Run, FullCost). Filled by FastIlsBuildXc.
namespace {

struct FastIlsXc {
  bool on = false;               // some quadratic or energy term
  std::vector<int64_t> fold;     // per vehicle: added to fixed (check)
  std::vector<int64_t> quad;     // per vehicle (empty: none)
  std::vector<FastIlsXcEnergy> en;  // one per (force, distance) pair

  // Exact quadratic + energy cost of route s of vehicle v (0 when empty).
  int64_t Route(int v, const std::vector<int>& s) const {
    if (s.empty()) return 0;
    int64_t c = 0;
    if (!quad.empty()) {
      const int64_t n = static_cast<int64_t>(s.size());
      c = CapOpp(CapProd(quad[v], CapProd(n, n)));
    }
    for (const FastIlsXcEnergy& e : en) CapAddTo(e.Route(v, s), &c);
    return c;
  }
};

}  // namespace
