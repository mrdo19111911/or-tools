// Fragment of routing_ils.cc (textual include): [d23b] ORT_ILS_FAST_CHECK
// diagnostic of the amortized costs, path energy costs and empty used routes:
// recomputes them from the model only (getters, dimension callbacks), cross-
// checks the fast path's own FastIlsXc::Route per route, and returns the
// extra cost to add to the recomputed total (FastIlsCheckRoute counts the
// real arc and fixed costs of the non-empty routes only).
namespace {

// Energy of path (start, visits..., end) of v under one pair, as
// PathEnergyCostConstraint::PropagatePath with bound variables.
int64_t FastIlsCheckEnergyPath(
    const RoutingModel& model, const RoutingDimension* force,
    const RoutingDimension* dist,
    const Solver::PathEnergyCostConstraintSpecification::EnergyCost& c, int v,
    const std::vector<int64_t>& path) {
  int64_t f = force->CumulVar(model.Start(v))->Min();
  int64_t eb = 0, ea = 0;
  for (size_t i = 0; i + 1 < path.size(); ++i) {
    const int64_t from = path[i], to = path[i + 1];
    f = CapAdd(f, force->GetUnaryTransitEvaluator(v)(from));
    const int64_t d = dist->transit_evaluator(v)(from, to);
    CapAddTo(CapProd(std::min(c.threshold, f), d), &eb);
    CapAddTo(CapProd(std::max<int64_t>(0, CapSub(f, c.threshold)), d), &ea);
  }
  return CapAdd(CapProd(eb, c.cost_per_unit_below_threshold),
                CapProd(ea, c.cost_per_unit_above_threshold));
}

int64_t FastIlsCheckXc(const RoutingModel& model, const FastIlsData& data,
                       const FastIlsResult& result, int& problems) {
  int64_t extra = 0;
  const auto& lin = model.GetAmortizedLinearCostFactorOfVehicles();
  const auto& quad = model.GetAmortizedQuadraticCostFactorOfVehicles();
  for (int v = 0; v < model.vehicles(); ++v) {
    const std::vector<int64_t>& r = result.routes[v];
    const bool used = !r.empty() || model.IsVehicleUsedWhenEmpty(v);
    int64_t route = 0;  // quadratic + energy (FastIlsXc::Route)
    if (!r.empty()) {
      const int64_t n = static_cast<int64_t>(r.size());
      CapAddTo(lin[v], &extra);
      route = CapOpp(CapProd(quad[v], CapProd(n, n)));
    } else if (used) {
      CapAddTo(model.GetArcCostForVehicle(model.Start(v), model.End(v), v),
               &extra);
    }
    if (used) {
      std::vector<int64_t> path = {model.Start(v)};
      path.insert(path.end(), r.begin(), r.end());
      path.push_back(model.End(v));
      for (const auto& [names, costs] : FastIlsEnergyCosts(model)) {
        if (costs[v].IsNull()) continue;
        const int64_t e = FastIlsCheckEnergyPath(
            model, &model.GetDimensionOrDie(names.first),
            &model.GetDimensionOrDie(names.second), costs[v], v, path);
        if (r.empty()) {
          CapAddTo(e, &extra);
        } else {
          CapAddTo(e, &route);
        }
      }
    }
    CapAddTo(route, &extra);
    if (!data.xc.on || r.empty()) continue;
    std::vector<int> s;
    for (const int64_t i : r) s.push_back(data.index_to_local[i]);
    const int64_t fast = data.xc.Route(v, s);
    if (fast != route) {
      ++problems;
      fprintf(stderr, "fastils check: vehicle %d amortized/energy %lld, "
                      "fast %lld\n",
              v, static_cast<long long>(route), static_cast<long long>(fast));
    }
  }
  return extra;
}

}  // namespace
