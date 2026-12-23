// Fragment of routing_ils.cc (textual include): [d24b] model check for
// "wide allowed vehicles": more than 64 distinct allowed-vehicle columns
// (SetAllowedVehiclesForIndex / VehicleVar domains). Included before
// routing_ils_fast_mdim_model.inc, whose FastIlsMdimClassesOk calls
// FastIlsWaColumnsOk (hook) in place of its old 64-column cap.
// Data: routing_ils_fast_wa_data.inc, build: routing_ils_fast_wa_build.inc,
// search: routing_ils_fast_wa_search.inc.
namespace {

// [d24b] Largest number of distinct allowed columns (column of vehicle v:
// which visits v may serve). Each column is its own vehicle class, so the
// per-class loops of the search grow with it; past this the old path runs.
constexpr int kFastIlsWaMaxColumns = 4096;

// [d24b] Number of distinct allowed columns over the vehicles, counted with
// a hash of the columns (O(vehicles * visits)), stopping above `cap`.
int FastIlsWaCountColumns(const RoutingModel& model, int cap) {
  const int64_t size = model.Size();
  std::vector<int64_t> visits;
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i) && !FastIlsInactive(model, i)) visits.push_back(i);
  }
  std::unordered_map<std::string, int> cols;
  std::string col(visits.size(), '\0');
  for (int v = 0; v < model.vehicles(); ++v) {
    for (size_t k = 0; k < visits.size(); ++k) {
      col[k] = FastIlsVehicleAllowed(model, v, visits[k]) ? '1' : '0';
    }
    cols.emplace(col, v);
    if (static_cast<int>(cols.size()) > cap) break;
  }
  return cols.size();
}

// [d24b] True if the allowed columns fit the wide mode (exact checks, see
// routing_ils_fast_wa_search.inc); else false with a reason.
bool FastIlsWaColumnsOk(const RoutingModel& model) {
  if (FastIlsWaCountColumns(model, kFastIlsWaMaxColumns) >
      kFastIlsWaMaxColumns) {
    return FastIlsWhy("too many distinct allowed vehicle sets (over 4096)");
  }
  return true;
}

}  // namespace
