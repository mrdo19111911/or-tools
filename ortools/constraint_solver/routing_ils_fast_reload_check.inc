// Fragment of routing_ils.cc (textual include): [d22c] ORT_ILS_FAST_CHECK
// diagnostic of the reloads, independent of the search: the load of every
// trip (between reload nodes) of every route, with the model's callbacks,
// stays in the cumul ranges and <= the vehicle capacity. Included before
// check_dims.inc (FastIlsReloadReset skips its running-cumul check, which
// does not know the slack of reload nodes).
namespace {

// True if dim is a capacity dimension emptied at the reload nodes.
bool FastIlsReloadReset(const FastIlsData& data, const FastIlsDimensions& dims,
                        const RoutingDimension* dim) {
  if (!data.rl.on) return false;
  for (size_t k = 0; k < dims.capacity.size(); ++k) {
    if (dims.capacity[k] == dim) return data.rl.reset_dim[k] != 0;
  }
  return false;
}

// Returns the number of routes with reloads; problems as the other checks.
int FastIlsCheckReload(const RoutingModel& model, const FastIlsData& data,
                       const FastIlsResult& result, int& problems) {
  if (!data.rl.on) return 0;
  FastIlsDimensions dims;
  GetFastIlsDimensions(model, &dims);
  int routes = 0;
  for (int v = 0; v < static_cast<int>(result.routes.size()); ++v) {
    const std::vector<int64_t>& r = result.routes[v];
    bool has = false;
    for (const int64_t i : r) {
      has |= FastIlsReloadCand(model, i);
    }
    routes += has;
    for (size_t k = 0; k < dims.capacity.size(); ++k) {
      if (!data.rl.reset_dim[k]) continue;
      const RoutingDimension* dim = dims.capacity[k];
      const int64_t cap = dim->vehicle_capacities()[v];
      int64_t x = 0;  // cumul at the current index
      int64_t p = model.Start(v);
      bool p_reload = false;
      for (size_t j = 0; j <= r.size(); ++j) {
        const int64_t i = j < r.size() ? r[j] : model.End(v);
        x = p_reload ? std::max<int64_t>(0, dim->CumulVar(i)->Min())
                     : CapAdd(x, dim->GetTransitValue(p, i, v));
        if (x < dim->CumulVar(i)->Min() || x > dim->CumulVar(i)->Max() ||
            x > cap || x < 0) {
          ++problems;
          fprintf(stderr,
                  "fastils check: vehicle %d dim %s index %lld trip load "
                  "%lld out of range\n",
                  v, dim->name().c_str(), static_cast<long long>(i),
                  static_cast<long long>(x));
          break;
        }
        p_reload = j < r.size() && FastIlsReloadNode(model, dim, i);
        p = i;
      }
    }
  }
  return routes;
}

}  // namespace
