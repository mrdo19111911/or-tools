// Fragment of routing_ils.cc (textual include): [dot19] extra time costs of
// the time dimension into FastIlsData (see the has_x19 fields).
namespace {

void FastIlsBuildTime19(const RoutingModel& model, const RoutingDimension* dim,
                        FastIlsData* d) {
  int64_t cap_max = 0;
  for (const int64_t c : dim->vehicle_capacities()) cap_max = std::max(cap_max, c);
  bool x19 = false, early = false;
  if (!FastIlsTime19Ok(model, dim, cap_max, &x19, &early) || !x19) return;
  const int n = d->m + 1;
  const int nv = d->num_vehicles;
  const int64_t inf = kFastIlsInfinity;
  d->has_x19 = true;
  d->has_tcost = true;
  d->elo.assign(n, 0);
  d->early.assign(n, 0);
  d->wmax.assign(n, inf);
  auto soft_lo = [&](int64_t i, int64_t* bound, int64_t* coef) {
    if (!dim->HasCumulVarSoftLowerBound(i)) return;
    *coef = dim->GetCumulVarSoftLowerBoundCoefficient(i);
    *bound = dim->GetCumulVarSoftLowerBound(i);
    if (*coef > 0 && !model.IsStart(i)) d->has_early = true;
  };
  auto soft_up = [&](int64_t i, int64_t* bound, int64_t* coef) {
    if (!dim->HasCumulVarSoftUpperBound(i)) return;
    *coef = dim->GetCumulVarSoftUpperBoundCoefficient(i);
    *bound = dim->GetCumulVarSoftUpperBound(i);
  };
  auto slack_max = [&](int64_t i) {
    const int64_t w = dim->SlackVar(i)->Max();
    return w >= cap_max ? inf : w;
  };
  for (int a = 1; a < n; ++a) {
    const int64_t ia = d->local_to_index[a];
    soft_lo(ia, &d->elo[a], &d->early[a]);
    d->wmax[a] = slack_max(ia);
    d->has_wmax |= d->wmax[a] < inf;
  }
  for (auto* x : {&d->s_lo, &d->s_loc, &d->s_up, &d->s_upc, &d->e_lo,
                  &d->e_loc, &d->e_up, &d->e_upc, &d->emin, &d->wmax0,
                  &d->ot_b, &d->ot_c}) {
    x->assign(nv, 0);
  }
  for (int v = 0; v < nv; ++v) {
    const int64_t start = model.Start(v), end = model.End(v);
    d->wage[v] = CapAdd(CapAdd(dim->GetSpanCostCoefficientForVehicle(v),
                               dim->GetSlackCostCoefficientForVehicle(v)),
                        FastIlsGspan1(model, dim));
    soft_lo(start, &d->s_lo[v], &d->s_loc[v]);
    soft_up(start, &d->s_up[v], &d->s_upc[v]);
    soft_lo(end, &d->e_lo[v], &d->e_loc[v]);
    soft_up(end, &d->e_up[v], &d->e_upc[v]);
    d->emin[v] = std::max<int64_t>(0, dim->CumulVar(end)->Min());
    d->wmax0[v] = slack_max(start);
    d->has_wmax |= d->wmax0[v] < inf;
    d->ot_b[v] = inf;
    if (dim->HasSoftSpanUpperBounds()) {
      const auto bc = dim->GetSoftSpanUpperBoundForVehicle(v);
      if (bc.cost > 0 && bc.bound < std::numeric_limits<int64_t>::max()) {
        d->ot_b[v] = bc.bound;
        d->ot_c[v] = bc.cost;
        d->has_ot = true;
      }
    }
  }
  // Classes of the per-vehicle values.
  d->x19_class.assign(nv, -1);
  int num = 0;
  for (int v = 0; v < nv; ++v) {
    for (int w = 0; w < v && d->x19_class[v] < 0; ++w) {
      bool same = true;
      for (const auto* x : {&d->s_lo, &d->s_loc, &d->s_up, &d->s_upc, &d->e_lo,
                            &d->e_loc, &d->e_up, &d->e_upc, &d->emin,
                            &d->wmax0, &d->ot_b, &d->ot_c}) {
        same &= (*x)[v] == (*x)[w];
      }
      if (same) d->x19_class[v] = d->x19_class[w];
    }
    if (d->x19_class[v] < 0) d->x19_class[v] = num++;
  }
}

}  // namespace
