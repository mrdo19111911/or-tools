// Fragment of routing_ils.cc (textual include): ORT_ILS_FAST_CHECK diagnostic
// of RunFastIls: [dot13] route duration limits (SetSpanUpperBoundForVehicle
// on the time dimension), from the model only.
namespace {

// Routes of `result` whose time dimension span (end cumul - start cumul)
// cannot be kept <= the vehicle's span upper bound: every departure
// breakpoint (start min / max, cumul min / max of a visit minus the time
// to reach it, end max minus the route time) is simulated with the model's
// transits and cumul ranges (earliest schedule from that departure, end
// raised to its min). Returns the number of routes checked.
int FastIlsCheckSpans(const RoutingModel& model, const FastIlsDimensions& dims,
                      const FastIlsResult& result, int& problems) {
  const RoutingDimension* td = dims.time;
  if (td == nullptr) return 0;
  int checked = 0;
  for (int v = 0; v < model.vehicles(); ++v) {
    const int64_t ub = td->GetSpanUpperBoundForVehicle(v);
    const int64_t cap = td->vehicle_capacities()[v];
    if (ub >= cap) continue;
    ++checked;
    std::vector<int64_t> path = {model.Start(v)};
    path.insert(path.end(), result.routes[v].begin(), result.routes[v].end());
    path.push_back(model.End(v));
    std::vector<int64_t> tr;
    for (size_t k = 0; k + 1 < path.size(); ++k) {
      tr.push_back(td->GetTransitValue(path[k], path[k + 1], v));
    }
    const IntVar* sc = td->CumulVar(model.Start(v));
    const IntVar* ec = td->CumulVar(model.End(v));
    const int64_t lo = std::max<int64_t>(0, sc->Min());
    const int64_t hi = std::min(cap, sc->Max());
    std::vector<int64_t> cands = {lo, hi};
    int64_t pre = 0;
    for (size_t k = 1; k + 1 < path.size(); ++k) {
      pre += tr[k - 1];
      const IntVar* cumul = td->CumulVar(path[k]);
      cands.push_back(cumul->Min() - pre);
      cands.push_back(cumul->Max() - pre);
    }
    cands.push_back(std::min(cap, ec->Max()) - pre - tr.back());
    int64_t best = -1;
    for (const int64_t s0 : cands) {
      if (s0 < lo || s0 > hi) continue;
      int64_t t = s0;
      bool ok = true;
      for (size_t k = 1; k + 1 < path.size() && ok; ++k) {
        const IntVar* cumul = td->CumulVar(path[k]);
        t = std::max(t + tr[k - 1], cumul->Min());
        ok = t <= cumul->Max() && t <= cap;
      }
      t = std::max(t + tr.back(), ec->Min());
      if (!ok || t > std::min(cap, ec->Max())) continue;
      if (best < 0 || t - s0 < best) best = t - s0;
    }
    if (best < 0 || best > ub) {
      ++problems;
      fprintf(stderr,
              "fastils check: vehicle %d shortest span %lld > upper bound "
              "%lld\n",
              v, static_cast<long long>(best), static_cast<long long>(ub));
    }
  }
  return checked;
}

// [dot13] Same-vehicle groups (GetSameVehicleIndicesOfIndex): all members
// on one route, or all unperformed. Returns the number of grouped indices.
int FastIlsCheckGroups(const RoutingModel& model, const FastIlsResult& result,
                       int& problems) {
  std::vector<int> vehicle(model.Size(), -1);
  for (int v = 0; v < static_cast<int>(result.routes.size()); ++v) {
    for (const int64_t i : result.routes[v]) vehicle[i] = v;
  }
  int grouped = 0;
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i)) continue;
    const auto& same = model.GetSameVehicleIndicesOfIndex(i);
    if (same.size() <= 1) continue;
    ++grouped;
    for (const int j : same) {
      if (vehicle[j] != vehicle[i]) {
        ++problems;
        fprintf(stderr,
                "fastils check: same-vehicle indices %lld (vehicle %d) and %d "
                "(vehicle %d)\n",
                static_cast<long long>(i), vehicle[i], j, vehicle[j]);
      }
    }
  }
  return grouped;
}

// [dot14] Locks, straight from the pre-assignment (not from FastIlsData):
// every fixed NextVar(i) value is the successor of i in the routes (an
// unvisited index is its own successor). Returns the number of fixed values.
int FastIlsCheckLocks(const RoutingModel& model, const FastIlsResult& result,
                      int& problems) {
  const Assignment* pre = model.PreAssignment();
  if (pre == nullptr) return 0;
  std::vector<int64_t> next(model.Size());
  for (int64_t i = 0; i < model.Size(); ++i) next[i] = i;
  for (int v = 0; v < static_cast<int>(result.routes.size()); ++v) {
    int64_t prev = model.Start(v);
    for (const int64_t i : result.routes[v]) prev = next[prev] = i;
    next[prev] = model.End(v);
  }
  int checked = 0;
  for (int64_t i = 0; i < model.Size(); ++i) {
    const IntVar* var = model.NextVar(i);
    if (!pre->Contains(var) || !pre->Activated(var)) continue;
    const int64_t lo = pre->Min(var), hi = pre->Max(var);
    if (lo <= var->Min() && hi >= var->Max()) continue;
    ++checked;
    if (next[i] < lo || next[i] > hi) {
      ++problems;
      fprintf(stderr, "fastils check: lock Next(%lld) in [%lld, %lld] broken (%lld)\n",
              static_cast<long long>(i), static_cast<long long>(lo),
              static_cast<long long>(hi), static_cast<long long>(next[i]));
    }
  }
  return checked;
}

}  // namespace
