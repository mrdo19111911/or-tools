// Fragment of routing_ils.cc (textual include): [merge23] break classes of
// the time dimension into FastIlsData (moved out of BuildFastIlsData to keep
// routing_ils_fast_build.inc under 300 lines).
namespace {

// [patch brk] Breaks of each vehicle, grouped into classes. False: unsupported.
bool FastIlsBuildBrkClasses(const RoutingModel& model,
                            const RoutingDimension* dim, FastIlsData* d) {
  const int n = d->m + 1;
  if (dim->HasBreakConstraints()) {
    d->brk_class.assign(d->num_vehicles, -1);
    FastIlsBreaks br;
    for (int v = 0; v < d->num_vehicles; ++v) {
      if (!FastIlsBreaksOfVehicle(model, dim, v, &br)) {
        d->valid = false;
        return false;
      }
      if (br.Empty()) continue;
      br.smax = std::min(dim->vehicle_capacities()[v],
                         dim->CumulVar(model.Start(v))->Max());
      br.emin = dim->CumulVar(model.End(v))->Min();
      br.svc.assign(n, 0);
      const int ev = dim->GetPreTravelEvaluatorOfVehicle(v);
      if (ev >= 0) {
        const auto& cb = model.TransitCallback(ev);
        const int64_t end = model.End(v);
        br.svc[0] = cb(model.Start(v), end);
        for (int a = 1; a < n; ++a) br.svc[a] = cb(d->local_to_index[a], end);
      }
      int cls = -1;
      for (int k = 0; k < static_cast<int>(d->brk.size()) && cls < 0; ++k) {
        if (d->brk[k].SameAs(br)) cls = k;
      }
      if (cls < 0) {
        if (static_cast<int>(d->brk.size()) >= kFastIlsMaxArcClasses) {
          d->valid = false;
          return false;
        }
        cls = d->brk.size();
        d->brk.push_back(br);
      }
      d->brk_class[v] = cls;
    }
    d->has_brk = !d->brk.empty();
  }
  return true;
}

}  // namespace
