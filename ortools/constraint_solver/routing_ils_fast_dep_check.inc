// Fragment of routing_ils.cc (textual include), [d23d]: ORT_ILS_FAST_CHECK of
// the schedules under dimension-dependent transits, independent of the
// fast-path data (model callbacks and variables only). Included before
// routing_ils_fast_check.inc (FastIlsCheck calls FastIlsCheckDep).
//
// For each dimension B whose transits depend on another dimension A and each
// route: loads x_start = min cumul_A(start), x_j = x_i + demand_A(i) (zero
// slacks on A); earliest schedule t_start = min cumul_B(start), t_j =
// max(min cumul_B(j), t_i + transit_B(i, j) + f_ij(x_i)), each t_j <=
// min(max cumul_B(j), capacity). A feasible earliest schedule is a schedule
// CP accepts (free waiting, FastIlsTdtComboBad excluded the rest).
namespace {

void FastIlsCheckDep(const RoutingModel& model, const FastIlsResult& result,
                     int& problems) {
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (!FastIlsDepIs(dim)) continue;
    const RoutingDimension* a = dim->base_dimension();
    int routes = 0, late = 0;
    for (int v = 0; v < model.vehicles(); ++v) {
      if (v >= static_cast<int>(result.routes.size())) break;
      const std::vector<int64_t>& r = result.routes[v];
      if (r.empty()) continue;
      ++routes;
      const int ev = FastIlsDepEval(dim, v);
      const auto& dem = a->GetUnaryTransitEvaluator(v);
      const int64_t cap = dim->vehicle_capacities()[v];
      std::vector<int64_t> path = {model.Start(v)};
      path.insert(path.end(), r.begin(), r.end());
      path.push_back(model.End(v));
      int64_t x = a->CumulVar(path[0])->Min();
      int64_t t = std::max<int64_t>(0, dim->CumulVar(path[0])->Min());
      for (size_t k = 0; k + 1 < path.size(); ++k) {
        const int64_t i = path[k], j = path[k + 1];
        const RangeIntToIntFunction* f = FastIlsDepFn(model, ev, i, j);
        const int64_t g = f == nullptr ? 0 : f->Query(x);
        t = std::max(dim->CumulVar(j)->Min(),
                     CapAdd(CapAdd(t, dim->GetTransitValue(i, j, v)), g));
        x = CapAdd(x, dem == nullptr ? 0 : dem(i));
        if (t > std::min(dim->CumulVar(j)->Max(), cap)) {
          ++late;
          if (late <= 5) {
            fprintf(stderr,
                    "fastils check: %s: vehicle %d late at index %lld "
                    "(load-dependent transit, t=%lld > %lld)\n",
                    dim->name().c_str(), v, static_cast<long long>(j),
                    static_cast<long long>(t),
                    static_cast<long long>(
                        std::min(dim->CumulVar(j)->Max(), cap)));
          }
          break;
        }
      }
    }
    problems += late;
    if (late == 0 && std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
      fprintf(stderr, "fastils check: %s: %d routes ok under load-dependent "
                      "transits\n", dim->name().c_str(), routes);
    }
  }
}

}  // namespace
