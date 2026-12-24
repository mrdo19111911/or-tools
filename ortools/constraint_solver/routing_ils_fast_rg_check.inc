// Fragment of routing_ils.cc (textual include): [d25b] ORT_ILS_FAST_CHECK
// diagnostic of the range dimensions and of the soft bounds on route ends, from
// the model only (not FastIlsData). A route is a chain of difference
// constraints, feasible iff no pair of positions a <= b contradicts:
//   Min(a) + sum of the smallest steps a -> b <= Max(b) and
//   Min(b) <= Max(a) + sum of the largest steps a -> b.
namespace {

int64_t FastIlsCheckRg(const RoutingModel& model, const FastIlsResult& result,
                       int& problems) {
  FastIlsDimensions dims;
  if (!GetFastIlsDimensions(model, &dims)) return 0;
  constexpr int64_t kTop = int64_t{1} << 58;
  for (const RoutingDimension* dim : dims.rg) {
    int bad = 0;
    for (int v = 0; v < model.vehicles(); ++v) {
      std::vector<int64_t> path = {model.Start(v)};
      path.insert(path.end(), result.routes[v].begin(), result.routes[v].end());
      path.push_back(model.End(v));
      const int64_t cap = dim->vehicle_capacities()[v];
      bool ok = true;
      for (size_t a = 0; a < path.size() && ok; ++a) {
        int64_t lo = std::max<int64_t>(0, dim->CumulVar(path[a])->Min());
        int64_t hi = std::min({kTop, cap, dim->CumulVar(path[a])->Max()});
        ok = lo <= hi;
        for (size_t b = a + 1; b < path.size() && ok; ++b) {
          const int64_t t = dim->GetTransitValue(path[b - 1], path[b], v);
          const IntVar* slack = dim->SlackVar(path[b - 1]);
          lo += t + slack->Min();
          hi = std::min(kTop, hi + t + std::min(kTop, slack->Max()));
          ok = lo <= std::min(cap, dim->CumulVar(path[b])->Max()) &&
               hi >= std::max<int64_t>(0, dim->CumulVar(path[b])->Min());
        }
      }
      bad += !ok;
    }
    fprintf(stderr, "fastils check: range dimension %s: %d routes infeasible\n",
            dim->name().c_str(), bad);
    problems += bad > 0;
  }
  // Soft bounds on the end cumuls of the load dimensions (used vehicles only).
  int64_t cost = 0;
  for (const RoutingDimension* dim : dims.capacity) {
    for (int v = 0; v < model.vehicles(); ++v) {
      const int64_t end = model.End(v);
      if (result.routes[v].empty()) continue;
      const bool ub = dim->HasCumulVarSoftUpperBound(end);
      const bool lb = dim->HasCumulVarSoftLowerBound(end);
      if (!ub && !lb) continue;
      int64_t x = 0, q = model.Start(v);
      for (const int64_t i : result.routes[v]) {
        x = CapAdd(x, dim->GetTransitValue(q, i, v));
        q = i;
      }
      x = CapAdd(x, dim->GetTransitValue(q, end, v));
      if (ub) {
        CapAddTo(CapProd(std::max<int64_t>(0, x - dim->GetCumulVarSoftUpperBound(end)),
                         dim->GetCumulVarSoftUpperBoundCoefficient(end)),
                 &cost);
      }
      if (lb) {
        CapAddTo(CapProd(std::max<int64_t>(0, dim->GetCumulVarSoftLowerBound(end) - x),
                         dim->GetCumulVarSoftLowerBoundCoefficient(end)),
                 &cost);
      }
    }
  }
  return cost;
}

}  // namespace
