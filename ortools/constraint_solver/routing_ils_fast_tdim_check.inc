// Fragment of routing_ils.cc (textual include): [d24a] ORT_ILS_FAST_CHECK
// diagnostic of the extra length dimensions (span upper bounds, not checked by
// the generic dimension check) and of the second time dimension (earliest
// schedule with the model's own callbacks).
namespace {

void FastIlsCheckTdim(const RoutingModel& model, const FastIlsResult& result,
                      int& problems) {
  FastIlsDimensions dims;
  if (!GetFastIlsDimensions(model, &dims)) return;
  std::vector<const RoutingDimension*> all = dims.xlen;
  if (dims.time2 != nullptr) all.push_back(dims.time2);
  for (const RoutingDimension* dim : all) {
    const bool is_time = dim == dims.time2;
    int routes = 0, bad = 0;
    for (int v = 0; v < model.vehicles(); ++v) {
      if (v >= static_cast<int>(result.routes.size())) break;
      const std::vector<int64_t>& r = result.routes[v];
      if (r.empty()) continue;
      ++routes;
      std::vector<int64_t> path = {model.Start(v)};
      path.insert(path.end(), r.begin(), r.end());
      path.push_back(model.End(v));
      const int64_t t0 = std::max<int64_t>(0, dim->CumulVar(path[0])->Min());
      int64_t t = t0;
      bool ok = true;
      for (size_t k = 0; k + 1 < path.size(); ++k) {
        const int64_t i = path[k], j = path[k + 1];
        t = CapAdd(t, dim->GetTransitValue(i, j, v));
        if (is_time) t = std::max(t, dim->CumulVar(j)->Min());
        ok &= t <= dim->CumulVar(j)->Max();
      }
      ok &= t <= dim->vehicle_capacities()[v];
      // Lengths: span; times: span of the earliest schedule (upper bound of
      // the span, enough for the bound check since span ub >= capacity).
      ok &= CapSub(t, t0) <= dim->GetSpanUpperBoundForVehicle(v);
      if (!ok) ++bad;
    }
    if (bad > 0) {
      ++problems;
      fprintf(stderr, "fastils check: %s %s: %d / %d routes infeasible\n",
              is_time ? "second time" : "extra length", dim->name().c_str(), bad,
              routes);
    }
  }
}

}  // namespace
