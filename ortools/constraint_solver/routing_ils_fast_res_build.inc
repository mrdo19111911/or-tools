// Fragment of routing_ils.cc (textual include): [d22b] FastIlsBuildRes, the
// shared resources of the model in FastIlsData::res (FastIlsResOk accepted
// the model). Called by BuildFastIlsData once the windows are set, before
// FinalizeFastIlsData (vehicle classes, see FastIlsRes::SameVeh).
namespace {

void FastIlsBuildRes(const RoutingModel& model, const RoutingDimension* time,
                     FastIlsData* d) {
  FastIlsRes& r = d->res;
  const auto& groups = model.GetResourceGroups();
  if (groups.empty()) return;
  const RoutingModel::ResourceGroup& g = *groups[0];
  if (g.GetVehiclesRequiringAResource().empty()) return;
  std::vector<FastIlsResClass> cls;
  const char* why = nullptr;
  if (groups.size() > 1 || g.Size() == 0 ||
      !FastIlsResClasses(model, time, &cls, &why)) {
    d->valid = false;
    return;
  }
  const int nv = d->num_vehicles;
  r.on = true;
  r.timed = FastIlsResTimed(cls);
  // Exactness of the per-route check (FastIlsResTimeWhy refused the rest).
  if (r.timed && (!d->has_tw || d->has_mtw || d->has_tcost || d->has_brk ||
                  d->has_sub)) {
    d->valid = false;
    return;
  }
  r.k = cls.size();
  for (const FastIlsResClass& k : cls) {
    r.s_lo.push_back(k.s_lo);
    r.s_hi.push_back(k.s_hi);
    r.e_lo.push_back(k.e_lo);
    r.e_hi.push_back(k.e_hi);
    r.n.push_back(k.res.size());
  }
  r.SetCaps();
  r.need.assign(nv, 0);
  r.vmask.assign(nv, 0);
  r.t0.assign(nv, -kFastIlsResInf);
  r.smax.assign(nv, kFastIlsResInf);
  r.emin.assign(nv, -kFastIlsResInf);
  r.t1.assign(nv, kFastIlsResInf);
  int free_vehicles = 0;
  for (int v = 0; v < nv; ++v) {
    r.need[v] = g.VehicleRequiresAResource(v);
    free_vehicles += !r.need[v];
    for (int c = 0; c < r.k; ++c) {
      if (cls[c].veh[v]) r.vmask[v] |= uint32_t{1} << c;
    }
    if (!r.timed) continue;
    const int64_t cap = time->vehicle_capacities()[v];
    r.t0[v] = d->tstart[v];
    r.t1[v] = d->tend[v];
    r.smax[v] = std::min(cap, time->CumulVar(model.Start(v))->Max());
    r.emin[v] = time->CumulVar(model.End(v))->Min();
    if (!r.need[v] || r.vmask[v] == 0) continue;
    // The search keeps the routes back by the latest end of the classes of
    // v. The start stays (the checks schedule from the model's start min;
    // ResOk refuses the routes no class can start).
    int64_t hi = -kFastIlsResInf;
    for (int c = 0; c < r.k; ++c) {
      if (r.vmask[v] >> c & 1) hi = std::max(hi, r.e_hi[c]);
    }
    d->tend[v] = std::min(d->tend[v], hi);
  }
  // At most one used route per resource (and per vehicle without one).
  d->max_routes = std::min(d->max_routes, free_vehicles + g.Size());
  if (d->max_routes <= 0) d->valid = false;
}

}  // namespace
