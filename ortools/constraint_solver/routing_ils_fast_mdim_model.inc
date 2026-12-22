// Fragment of routing_ils.cc (textual include): [d23c] model checks of
// FastIlsIsApplicable for several running load dimensions (a), many vehicle
// classes with allowed vehicles (b). Included after model_checks.inc.
namespace {

// [d23c] Largest number of vehicle groups (arc matrices) of one kind, see
// FastIlsGroupVehicles (was kFastIlsMaxArcClasses = 128; the total size of
// the matrices stays capped by kFastIlsMaxMatrixBytes).
// (kFastIlsMdimMaxGroups itself is defined in arcs.inc by a hook.)

// [d23c] (a) Largest number of capacity dimensions with negative demands.
constexpr int kFastIlsMdimMaxRunning = 8;

// [d23c] (a) Several capacity dimensions with negative demands: accepted up
// to kFastIlsMdimMaxRunning (each is checked like the single running
// dimension, see routing_ils_fast_mdim_search.inc); combinations with
// reloads, locked half pairs and resources are rejected later
// (FastIlsMdimFinalize).
bool FastIlsMdimRunOk(int num_running) {
  if (num_running > kFastIlsMdimMaxRunning) {
    return FastIlsWhy("too many capacity dimensions with negative demands");
  }
  return true;
}

// [d23c] (b) Number of distinct allowed columns (which visits a vehicle may
// serve) over the vehicles, stopping above `cap`.
int FastIlsMdimAllowColumns(const RoutingModel& model, int cap) {
  const int64_t size = model.Size();
  std::vector<int64_t> visits;
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i) && !FastIlsInactive(model, i)) visits.push_back(i);
  }
  std::vector<std::vector<char>> cols;
  std::vector<char> col(visits.size());
  for (int v = 0; v < model.vehicles(); ++v) {
    for (size_t k = 0; k < visits.size(); ++k) {
      col[k] = FastIlsVehicleAllowed(model, v, visits[k]) ? 1 : 0;
    }
    if (std::find(cols.begin(), cols.end(), col) == cols.end()) {
      cols.push_back(col);
      if (static_cast<int>(cols.size()) > cap) break;
    }
  }
  return cols.size();
}

// [d23c] (b) Vehicle classes with allowed vehicles: up to 64 classes as
// before; more if at most 64 distinct allowed columns (the classes with one
// column share a mask bit, FastIlsMdimFinalize).
bool FastIlsMdimClassesOk(const RoutingModel& model,
                          const std::vector<int>& cost_group,
                          const std::vector<int>& len_group,
                          const std::vector<int>& time_group) {
  if (FastIlsVehicleClassBound(model, cost_group, len_group, time_group) <=
      kFastIlsMaxMaskClasses) {
    return true;
  }
  if (FastIlsMdimAllowColumns(model, kFastIlsMaxMaskClasses) >
      kFastIlsMaxMaskClasses) {
    return FastIlsWhy("too many distinct allowed vehicle sets (over 64)");
  }
  return true;
}

}  // namespace
