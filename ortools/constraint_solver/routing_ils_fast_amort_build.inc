// Fragment of routing_ils.cc (textual include): [d23b] FastIlsBuildXc fills
// FastIlsData::xc (routing_ils_fast_amort_data.inc) and folds the linear
// amortized costs and the costs of the empty used routes into fixed /
// cost_offset. Called by BuildFastIlsData before FinalizeFastIlsData (the
// vehicle classes then see the folded fixed costs). Sets d->valid = false
// (with a "fastils: ..." reason) when the data cannot be handled.
namespace {

bool FastIlsXcFail(FastIlsData* d, const char* why) {
  FastIlsWhy(why);
  d->valid = false;
  return false;
}

// Energy data of one (force, distance) pair.
bool FastIlsBuildEnergy(const RoutingModel& model,
                        const FastIlsDimensions& dims,
                        const RoutingDimension* force,
                        const RoutingDimension* dist,
                        const std::vector<Solver::PathEnergyCostConstraintSpecification::EnergyCost>&
                            costs,
                        FastIlsData* d, FastIlsXcEnergy* e) {
  const int n = d->m + 1;
  const int nv = d->num_vehicles;
  e->n = n;
  e->fdem.assign(n, 0);
  const auto& unary = force->GetUnaryTransitEvaluator(0);
  for (int a = 1; a < n; ++a) e->fdem[a] = unary(d->local_to_index[a]);
  e->f0.assign(nv, 0);
  e->thr.assign(nv, 0);
  e->below.assign(nv, 0);
  e->above.assign(nv, 0);
  e->on.assign(nv, 0);
  int64_t max_f = 0;
  for (int a = 1; a < n; ++a) max_f = CapAdd(max_f, std::abs(e->fdem[a]));
  for (int v = 0; v < nv; ++v) {
    const int64_t s = model.Start(v);
    e->f0[v] = CapAdd(force->CumulVar(s)->Min(),
                      force->GetUnaryTransitEvaluator(v)(s));
    e->thr[v] = costs[v].threshold;
    e->below[v] = costs[v].cost_per_unit_below_threshold;
    e->above[v] = costs[v].cost_per_unit_above_threshold;
    e->on[v] = !costs[v].IsNull();
  }
  std::vector<int64_t> customers(d->local_to_index.begin() + 1,
                                 d->local_to_index.end());
  std::vector<int> group, rep, keys;
  if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dist),
                            FastIlsTransitFn(dist), true, &group, &rep,
                            &keys)) {
    return FastIlsXcFail(d, "energy: too many distance matrices");
  }
  FastIlsBuildMatrices(model, d->local_to_index, group, rep, keys,
                       FastIlsTransitFn(dist), true, &e->dist, &e->dclass);
  int64_t max_d = 0;
  for (const int64_t x : e->dist) {
    if (x < 0) return FastIlsXcFail(d, "energy: negative distance transit");
    max_d = std::max(max_d, x);
  }
  // Exact sums: energy of the longest route far from int64 overflows.
  int64_t rate = 0;
  for (int v = 0; v < nv; ++v) {
    if (e->on[v]) rate = std::max({rate, e->below[v], e->above[v]});
  }
  const int64_t bound = CapProd(
      CapProd(CapProd(CapAdd(max_f, max_f), max_d), n + 1), rate);
  if (bound >= (int64_t{1} << 58)) {
    return FastIlsXcFail(d, "energy: costs too large (overflow risk)");
  }
  (void)dims;
  return true;
}

void FastIlsBuildXc(const RoutingModel& model, const FastIlsDimensions& dims,
                    FastIlsData* d) {
  if (!d->valid) return;
  const int nv = d->num_vehicles;
  FastIlsXc& xc = d->xc;
  const auto& lin = model.GetAmortizedLinearCostFactorOfVehicles();
  const auto& quad = model.GetAmortizedQuadraticCostFactorOfVehicles();
  bool any_quad = false, any_lin = false, any_empty = false;
  for (int v = 0; v < nv; ++v) {
    any_quad |= quad[v] != 0;
    any_lin |= lin[v] != 0;
    any_empty |= model.IsVehicleUsedWhenEmpty(v);
  }
  for (const auto& [names, costs] : FastIlsEnergyCosts(model)) {
    if (!FastIlsEnergyActive(costs)) continue;
    xc.en.emplace_back();
    if (!FastIlsBuildEnergy(model, dims, &model.GetDimensionOrDie(names.first),
                            &model.GetDimensionOrDie(names.second), costs, d,
                            &xc.en.back())) {
      return;
    }
  }
  if (!any_quad && !any_lin && !any_empty && xc.en.empty()) return;
  // Reload copies (several trips) are visits of their own for the amortized
  // costs and reset the load (force): not handled together.
  if (d->rl.on) {
    FastIlsXcFail(d, "amortized/energy/used when empty: depot reload copies");
    return;
  }
  if (any_quad) xc.quad.assign(quad.begin(), quad.end());
  xc.on = any_quad || !xc.en.empty();
  xc.fold.assign(nv, 0);
  for (int v = 0; v < nv; ++v) {
    int64_t k = 0;
    if (model.IsVehicleUsedWhenEmpty(v)) {
      if (d->res.on || d->tdt.on || d->has_brk || d->has_gs || d->has_tcost) {
        FastIlsXcFail(d, "used when empty: time costs, breaks, resources, "
                         "global span or time-dependent transits");
        return;
      }
      // The empty route must be feasible as it is.
      if (d->has_tw && d->tstart[v] + d->Tt(d->time_class[v])[0] > d->tend[v]) {
        FastIlsXcFail(d, "used when empty: empty route breaks time windows");
        return;
      }
      if (dims.length != nullptr &&
          dims.length->transit_evaluator(v)(model.Start(v), model.End(v)) >
              d->limit[v]) {
        FastIlsXcFail(d, "used when empty: empty route breaks length limit");
        return;
      }
      for (int k2 = 0; k2 < d->num_dims; ++k2) {
        if (d->capacity[v * d->num_dims + k2] < 0) {
          FastIlsXcFail(d, "used when empty: start load above capacity");
          return;
        }
      }
      k = model.GetArcCostForVehicle(model.Start(v), model.End(v), v);
      for (const FastIlsXcEnergy& e : xc.en) k = CapAdd(k, e.Empty(v));
    }
    xc.fold[v] = CapSub(lin[v], k);
    d->fixed[v] = CapAdd(d->fixed[v], xc.fold[v]);
    d->cost_offset = CapAdd(d->cost_offset, k);
  }
}

}  // namespace
