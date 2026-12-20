// Fragment of routing_ils.cc (textual include), [d22a]: ORT_ILS_FAST_CHECK of
// the schedules under time-dependent (cumul-dependent) transits, independent
// of the fast-path data (model callbacks, FloatSlopePiecewiseLinearFunction::
// ComputeConvexValue and variables only). Included before
// routing_ils_fast_check.inc (FastIlsCheck calls FastIlsCheckTdt).
//
// For each dimension with cumul-dependent transits and each route: earliest
// schedule from the start cumul minimum, t_j = max(min cumul_j, t_i +
// transit(i, j) + f_ij(t_i)), each t_j <= min(max cumul_j, capacity). FIFO
// functions (FastIlsTdtDimOk) make the earliest schedule the best one.
namespace {

void FastIlsCheckTdt(const RoutingModel& model, const FastIlsResult& result,
                     int& problems) {
  for (const RoutingDimension* dim : model.GetDimensions()) {
    bool any = false;
    for (int v = 0; v < model.vehicles(); ++v) {
      any |= dim->vehicle_to_cumul_dependent_class(v) >= 0;
    }
    if (!any) continue;
    int routes = 0, late = 0;
    for (int v = 0; v < model.vehicles(); ++v) {
      if (v >= static_cast<int>(result.routes.size())) break;
      const std::vector<int64_t>& r = result.routes[v];
      if (r.empty()) continue;
      ++routes;
      const auto* cb = FastIlsTdtCb(model, dim, v);
      const int64_t cap = dim->vehicle_capacities()[v];
      std::vector<int64_t> path = {model.Start(v)};
      path.insert(path.end(), r.begin(), r.end());
      path.push_back(model.End(v));
      int64_t t = std::max<int64_t>(0, dim->CumulVar(path[0])->Min());
      for (size_t k = 0; k + 1 < path.size(); ++k) {
        const int64_t i = path[k], j = path[k + 1];
        int64_t f = 0;
        if (cb != nullptr) {
          const FloatSlopePiecewiseLinearFunction* pf = (*cb)(i, j);
          if (pf != nullptr) f = pf->ComputeConvexValue(t);
        }
        t = std::max(dim->CumulVar(j)->Min(),
                     CapAdd(CapAdd(t, dim->GetTransitValue(i, j, v)), f));
        if (t > std::min(dim->CumulVar(j)->Max(), cap)) {
          ++late;
          if (late <= 5) {
            fprintf(stderr,
                    "fastils check: %s: vehicle %d late at index %lld "
                    "(time-dependent transit, t=%lld > %lld)\n",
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
      fprintf(stderr, "fastils check: %s: %d routes ok under time-dependent "
                      "transits\n", dim->name().c_str(), routes);
    }
  }
}

}  // namespace
