// Fragment of routing_ils.cc (textual include): [d22b] resources of fast
// path routes, computed from the model (not from FastIlsData): matching of
// the used routes to the resources (FastIlsResAssign), resource variables
// of the restored assignment (FastIlsSetResourceVars, routing_ils.h) and
// the ORT_ILS_FAST_CHECK diagnostic (FastIlsCheckRes).
namespace {

// Classes of resources (bit mask) that the route of v fits, from the model.
uint32_t FastIlsResRouteMask(const RoutingModel& model,
                             const RoutingDimension* time,
                             const std::vector<FastIlsResClass>& cls,
                             const std::vector<int64_t>& route, int v) {
  FastIlsRes r;  // one-vehicle view (vehicle 0 = v)
  r.k = cls.size();
  r.vmask.assign(1, 0);
  for (int c = 0; c < r.k; ++c) {
    if (cls[c].veh[v]) r.vmask[0] |= uint32_t{1} << c;
    r.s_lo.push_back(cls[c].s_lo);
    r.s_hi.push_back(cls[c].s_hi);
    r.e_lo.push_back(cls[c].e_lo);
    r.e_hi.push_back(cls[c].e_hi);
  }
  if (time == nullptr || !FastIlsResTimed(cls)) return r.vmask[0];
  const int64_t cap = time->vehicle_capacities()[v];
  const IntVar* const start = time->CumulVar(model.Start(v));
  const IntVar* const end = time->CumulVar(model.End(v));
  r.t0 = {std::max<int64_t>(0, start->Min())};
  r.smax = {std::min(cap, start->Max())};
  r.emin = {end->Min()};
  r.t1 = {std::min(cap, end->Max())};
  int64_t e = 0, total = 0, latest = kFastIlsResInf;
  int64_t prev = model.Start(v);
  for (const int64_t i : route) {
    const int64_t t = time->GetTransitValue(prev, i, v);
    const IntVar* const cumul = time->CumulVar(i);
    e = prev == model.Start(v) ? cumul->Min() : std::max(cumul->Min(), e + t);
    total += t;
    if (e > cumul->Max()) return 0;
    latest = std::min(latest, cumul->Max() - total);
    prev = i;
  }
  const int64_t t = time->GetTransitValue(prev, model.End(v), v);
  return r.Fits(0, e + t, total + t, latest);
}

bool FastIlsResAugment(int v, const std::vector<std::vector<int>>& adj,
                       std::vector<int>* owner, std::vector<char>* seen) {
  for (const int res : adj[v]) {
    if ((*seen)[res]) continue;
    (*seen)[res] = 1;
    if ((*owner)[res] < 0 || FastIlsResAugment((*owner)[res], adj, owner, seen)) {
      (*owner)[res] = v;
      return true;
    }
  }
  return false;
}

// held[v] = resource of group 0 held by v (-1: none). False if the used
// routes cannot all get one (or the model is not one of the fast path).
bool FastIlsResAssign(const RoutingModel& model,
                      const std::vector<std::vector<int64_t>>& routes,
                      std::vector<int>* held) {
  const int nv = model.vehicles();
  held->assign(nv, -1);
  const auto& groups = model.GetResourceGroups();
  if (groups.empty()) return true;
  const RoutingModel::ResourceGroup& g = *groups[0];
  FastIlsDimensions dims;
  std::vector<FastIlsResClass> cls;
  const char* why = nullptr;
  if (groups.size() > 1 || !GetFastIlsDimensions(model, &dims) ||
      !FastIlsResClasses(model, dims.time, &cls, &why)) {
    return false;
  }
  std::vector<std::vector<int>> adj(nv);
  for (int v = 0; v < nv && v < static_cast<int>(routes.size()); ++v) {
    if (!g.VehicleRequiresAResource(v) || routes[v].empty()) continue;
    const uint32_t mask =
        FastIlsResRouteMask(model, dims.time, cls, routes[v], v);
    for (int c = 0; c < static_cast<int>(cls.size()); ++c) {
      if (!(mask >> c & 1)) continue;
      adj[v].insert(adj[v].end(), cls[c].res.begin(), cls[c].res.end());
    }
  }
  std::vector<int> owner(g.Size(), -1);
  std::vector<char> seen(g.Size());
  for (int v = 0; v < nv && v < static_cast<int>(routes.size()); ++v) {
    if (!g.VehicleRequiresAResource(v) || routes[v].empty()) continue;
    std::fill(seen.begin(), seen.end(), 0);
    if (!FastIlsResAugment(v, adj, &owner, &seen)) return false;
  }
  for (int res = 0; res < g.Size(); ++res) {
    if (owner[res] >= 0) (*held)[owner[res]] = res;
  }
  return true;
}

// ORT_ILS_FAST_CHECK: the used routes can get distinct resources.
void FastIlsCheckRes(const RoutingModel& model, const FastIlsResult& result,
                     int& problems) {
  if (model.GetResourceGroups().empty()) return;
  std::vector<int> held;
  if (!FastIlsResAssign(model, result.routes, &held)) {
    fprintf(stderr, "fastils check: resources: the used routes cannot all "
                    "get a resource\n");
    ++problems;
  }
}

}  // namespace

bool FastIlsSetResourceVars(const RoutingModel& model,
                            const std::vector<std::vector<int64_t>>& routes,
                            Assignment* assignment) {
  if (model.GetResourceGroups().empty()) return true;
  std::vector<int> held;
  if (!FastIlsResAssign(model, routes, &held)) return false;
  for (int v = 0; v < model.vehicles(); ++v) {
    IntVar* const var = model.ResourceVar(v, 0);
    if (!assignment->Contains(var)) assignment->Add(var);
    assignment->SetValue(var, held[v]);
  }
  return true;
}
