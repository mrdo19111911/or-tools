// Fragment of routing_ils.cc (textual include): [d25d] FastIlsCqOk, model-level
// checks of routing_ils_fast_cq_model.inc that need the locks. Included right
// before routing_ils_fast_reload_ok.inc.
namespace {

// FastIlsReloadOk (reload_ok.inc) with dimensions taken by FastIlsCqDims: what
// FastIlsBuildRg would only refuse with the data.
bool FastIlsCqOk(const RoutingModel& model) {
  if (FastIlsCqReloadOpinion(model) == 0) return FastIlsReloadResetOk(model);
  FastIlsLocks locks;
  const char* why = nullptr;
  if (FastIlsReadLocks(model, &locks, &why) && locks.any) {
    return FastIlsWhy("linked start cumuls or partial unloads with locks");
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i)) continue;
    if (model.GetSameVehicleIndicesOfIndex(i).size() > 1 ||
        model.GetSameActivityIndicesOfIndex(i).size() > 1) {
      return FastIlsWhy("linked start cumuls or partial unloads with "
                        "same-vehicle or same-activity groups");
    }
    // Unload visits are added and dropped one by one.
    if (!FastIlsDisjMultiIndex(model, i)) continue;
    for (const RoutingDimension* dim : model.GetDimensions()) {
      if (dim->SlackVar(i)->Max() > 0 && FastIlsCqNegative(model, dim)) {
        return FastIlsWhy("unload visit in a disjunction of several indices");
      }
    }
  }
  return true;
}

// [d25m] What FastIlsBuildCq needs: with linked start cumuls, the transits of the
// range dimensions depend on the origin only.
bool FastIlsCqLinksOk(const RoutingModel& model, const FastIlsDimensions& dims) {
  if (dims.rg.empty() || FastIlsCqLinks(model).empty()) return true;
  std::vector<int64_t> visits;
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (!model.IsStart(i) && model.ActiveVar(i)->Max() > 0) visits.push_back(i);
  }
  for (const RoutingDimension* dim : dims.rg) {
    if (dim->IsUnary()) continue;
    std::vector<int> seen;
    for (int v = 0; v < model.vehicles(); ++v) {
      const auto& f = dim->transit_evaluator(v);
      const int64_t start = model.Start(v), end = model.End(v);
      const int64_t out = f(start, end);
      const int cls = dim->vehicle_to_class(v);
      const bool all = !absl::c_linear_search(seen, cls);
      if (all) seen.push_back(cls);
      bool ok = true;
      for (size_t a = 0; a < visits.size() && ok; ++a) {
        const int64_t i = visits[a], step = f(i, end);
        ok = f(start, i) == out;
        for (size_t b = 0; b < (all ? visits.size() : 1) && ok; ++b) {
          ok = visits[b] == i || f(i, visits[b]) == step;
        }
      }
      if (!ok) {
        return FastIlsWhy("linked start cumuls with transits that depend on the arc");
      }
    }
  }
  return true;
}

}  // namespace
