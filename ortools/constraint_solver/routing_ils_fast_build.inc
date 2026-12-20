// Fragment of routing_ils.cc (textual include): BuildFastIlsData.
namespace {

FastIlsData BuildFastIlsData(const RoutingModel& model) {
  FastIlsData d;
  const int64_t size = model.Size();
  d.num_vehicles = model.vehicles();
  d.index_to_local.assign(size, -1);
  d.local_to_index.push_back(-1);
  FastIlsLocks locks;  // [dot14] routing_ils_fast_locks.inc
  const char* locks_why = nullptr;
  if (!FastIlsReadLocks(model, &locks, &locks_why)) {
    d.valid = false;
    return d;
  }
  for (int64_t i = 0; i < size; ++i) {
    if (model.IsStart(i)) continue;
    // [patch md] Forced-inactive indices ([dot14] locked inactive too):
    // constant penalty.
    if (FastIlsInactive(model, i) || locks.out[i]) {
      d.cost_offset += std::max<int64_t>(0, FastIlsPenalty(model, i));
      continue;
    }
    d.index_to_local[i] = d.local_to_index.size();
    d.local_to_index.push_back(i);
  }
  d.m = d.local_to_index.size() - 1;
  const int n = d.m + 1;
  const size_t nn = static_cast<size_t>(n) * n;
  // [patch md] One cost matrix per (cost class, start, end) group of
  // vehicles, identical matrices merged.
  const std::vector<int64_t> customers(d.local_to_index.begin() + 1,
                                       d.local_to_index.end());
  std::vector<int> group, rep, keys;
  if (!FastIlsGroupVehicles(model, customers, FastIlsCostKey(model),
                            FastIlsCostFn(model), false, &group, &rep,
                            &keys)) {
    d.valid = false;
    return d;
  }
  // Several depots: more groups than keys.
  auto more_groups_than_keys = [&keys]() {
    std::vector<int> k = keys;
    std::sort(k.begin(), k.end());
    return std::unique(k.begin(), k.end()) != k.end();
  };
  d.multi_depot |= more_groups_than_keys();
  d.num_cost_classes =
      FastIlsBuildMatrices(model, d.local_to_index, group, rep, keys,
                           FastIlsCostFn(model), false, &d.dist, &d.cost_class);
  d.fixed.resize(d.num_vehicles);
  for (int v = 0; v < d.num_vehicles; ++v) {
    d.fixed[v] = model.GetFixedCostOfVehicle(v);
  }
  // [patch] Optional visits, allowed vehicles, number of routes.
  d.penalty.assign(n, -1);
  d.allowed.assign(static_cast<size_t>(n) * d.num_vehicles, 1);
  for (int a = 1; a < n; ++a) {
    const int64_t ia = d.local_to_index[a];
    d.penalty[a] = FastIlsPenalty(model, ia);
    d.has_optional |= d.penalty[a] >= 0;
    for (int v = 0; v < d.num_vehicles; ++v) {
      if (!FastIlsVehicleAllowed(model, v, ia)) {
        d.allowed[static_cast<size_t>(a) * d.num_vehicles + v] = 0;
        d.has_allowed = true;
      }
    }
  }
  if (!d.has_allowed) d.allowed.clear();
  d.max_routes = std::min(model.GetMaximumNumberOfActiveVehicles(),
                          d.num_vehicles);
  FastIlsDimensions dims;
  CHECK(GetFastIlsDimensions(model, &dims));
  d.num_dims = dims.capacity.size();
  d.demand.assign(static_cast<size_t>(n) * d.num_dims, 0);
  d.capacity.assign(static_cast<size_t>(d.num_vehicles) * d.num_dims, 0);
  d.demand_key.assign(n, 0.0);
  for (int k = 0; k < d.num_dims; ++k) {
    const RoutingDimension* dim = dims.capacity[k];
    int64_t max_cap = 1;
    for (int v = 0; v < d.num_vehicles; ++v) {
      int64_t cap = dim->vehicle_capacities()[v];
      cap = std::min(cap, dim->CumulVar(model.End(v))->Max());
      cap = std::min(cap, dim->GetSpanUpperBoundForVehicle(v));
      // [dot17] Start demand (AddConstantDimension) paid by every route.
      cap -= dim->GetUnaryTransitEvaluator(v)(model.Start(v));
      d.capacity[v * d.num_dims + k] = cap;
      max_cap = std::max(max_cap, cap);
    }
    const auto& evaluator = dim->GetUnaryTransitEvaluator(0);
    for (int a = 1; a < n; ++a) {
      const int64_t dem = evaluator(d.local_to_index[a]);
      d.demand[a * d.num_dims + k] = dem;
      d.demand_key[a] += static_cast<double>(dem) / max_cap;
      // [patch pd] Negative demands (deliveries): running load dimension
      // (FastIlsIsApplicable allows at most one).
      if (dem < 0) d.run_dim = k;
    }
  }
  // [patch pd] Pickup & delivery pairs (one pickup, one delivery each).
  for (const auto& pair : model.GetPickupAndDeliveryPairs()) {
    const int p = d.index_to_local[pair.pickup_alternatives[0]];
    const int q = d.index_to_local[pair.delivery_alternatives[0]];
    if (p <= 0 || q <= 0) {
      d.valid = false;
      return d;
    }
    if (!d.has_pd) {
      d.has_pd = true;
      d.sibling.assign(n, 0);
      d.pd_role.assign(n, 0);
    }
    d.sibling[p] = q;
    d.sibling[q] = p;
    d.pd_role[p] = 1;
    d.pd_role[q] = 2;
  }
  // [patch lifo] Pair order policy of each vehicle.
  if (d.has_pd) {
    d.policy.assign(d.num_vehicles, 0);
    for (int v = 0; v < d.num_vehicles; ++v) {
      switch (model.GetPickupAndDeliveryPolicyOfVehicle(v)) {
        case RoutingModel::PICKUP_AND_DELIVERY_NO_ORDER:
          break;
        case RoutingModel::PICKUP_AND_DELIVERY_LIFO:
          d.policy[v] = 1;
          break;
        case RoutingModel::PICKUP_AND_DELIVERY_FIFO:
          d.policy[v] = 2;
          break;
        default:
          d.valid = false;
          return d;
      }
      d.has_pol |= d.policy[v] != 0;
    }
  }
  // [patch inc] Incompatible visit types (FastIlsTypeMasks).
  if (model.HasTypeRegulations()) {
    std::vector<int64_t> sib;
    std::vector<uint64_t> bit, bad;
    const char* why = nullptr;
    if (!FastIlsPairsSupported(model, &sib) ||
        !FastIlsTypeMasks(model, sib, &bit, &bad, &why)) {
      d.valid = false;
      return d;
    }
    d.ibit.assign(n, 0);
    d.ibad.assign(n, 0);
    for (int a = 1; a < n; ++a) {
      const int64_t ia = d.local_to_index[a];
      d.ibit[a] = bit[ia];
      d.ibad[a] = bad[ia];
      d.has_inc |= bad[ia] != 0;
    }
    if (!d.has_inc) {
      d.ibit.clear();
      d.ibad.clear();
    }
  }
  d.limit.assign(d.num_vehicles, kFastIlsInfinity);
  // [patch bal] Global span cost: route lengths under its own matrices.
  if (const RoutingDimension* dim = dims.gspan) {
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dim),
                              FastIlsTransitFn(dim), false, &group, &rep,
                              &keys)) {
      d.valid = false;
      return d;
    }
    d.multi_depot |= more_groups_than_keys();
    FastIlsBuildMatrices(model, d.local_to_index, group, rep, keys,
                         FastIlsTransitFn(dim), false, &d.gs, &d.gs_class);
    d.has_gs = true;
    d.gs_coef = dim->global_span_cost_coefficient();
  }
  if (const RoutingDimension* dim = dims.length) {
    // [patch md] One matrix per (transit class, start, end).
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dim),
                              FastIlsTransitFn(dim), false, &group, &rep,
                              &keys)) {
      d.valid = false;
      return d;
    }
    d.multi_depot |= more_groups_than_keys();
    FastIlsBuildMatrices(model, d.local_to_index, group, rep, keys,
                         FastIlsTransitFn(dim), false, &d.len, &d.len_class);
    for (int v = 0; v < d.num_vehicles; ++v) {
      int64_t lim = dim->vehicle_capacities()[v];
      lim = std::min(lim, dim->CumulVar(model.End(v))->Max());
      lim = std::min(lim, dim->GetSpanUpperBoundForVehicle(v));
      d.limit[v] = lim;
    }
  }
  if (const RoutingDimension* dim = dims.time) {
    d.has_tw = true;
    // [patch md] One matrix per (transit class, start, end): per-vehicle
    // speeds and depots.
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dim),
                              FastIlsTransitFn(dim), true, &group, &rep,
                              &keys)) {
      d.valid = false;
      return d;
    }
    d.multi_depot |= more_groups_than_keys();
    FastIlsBuildMatrices(model, d.local_to_index, group, rep, keys,
                         FastIlsTransitFn(dim), true, &d.tt, &d.time_class);
    int64_t cap_min = std::numeric_limits<int64_t>::max();
    for (const int64_t c : dim->vehicle_capacities()) {
      cap_min = std::min(cap_min, c);
    }
    FastIlsBuildWindows(dim, cap_min, &d);  // [dot12] multi-interval
    d.tstart.resize(d.num_vehicles);
    d.tend.resize(d.num_vehicles);
    for (int v = 0; v < d.num_vehicles; ++v) {
      const int64_t cap = dim->vehicle_capacities()[v];
      d.tstart[v] = std::max<int64_t>(0, dim->CumulVar(model.Start(v))->Min());
      d.tend[v] = std::min(cap, dim->CumulVar(model.End(v))->Max());
    }
    // [patch soft] Span costs and soft upper bounds (time costs).
    d.wage.assign(d.num_vehicles, 0);
    d.tsmax.assign(d.num_vehicles, 0);
    for (int v = 0; v < d.num_vehicles; ++v) {
      d.wage[v] = dim->GetSpanCostCoefficientForVehicle(v);
      d.tsmax[v] = std::min(dim->vehicle_capacities()[v],
                            dim->CumulVar(model.Start(v))->Max());
      d.has_tcost |= d.wage[v] > 0;
    }
    // [dot13] Route duration limits (see FastIlsSpanUbSupported).
    d.sub.assign(d.num_vehicles, kFastIlsInfinity);
    d.sdep = d.tsmax;
    for (int v = 0; v < d.num_vehicles; ++v) {
      const int64_t ub = dim->GetSpanUpperBoundForVehicle(v);
      if (ub < dim->vehicle_capacities()[v]) d.sub[v] = ub;
      d.has_sub |= d.sub[v] < kFastIlsInfinity;
    }
    d.soft.assign(n, kFastIlsInfinity);
    d.late.assign(n, 0);
    for (int a = 1; a < n; ++a) {
      const int64_t ia = d.local_to_index[a];
      if (!dim->HasCumulVarSoftUpperBound(ia)) continue;
      const int64_t coef = dim->GetCumulVarSoftUpperBoundCoefficient(ia);
      if (coef <= 0) continue;
      d.soft[a] = dim->GetCumulVarSoftUpperBound(ia);
      d.late[a] = coef;
      d.has_tcost = true;
    }
    FastIlsBuildTime19(model, dim, &d);  // [dot19]
    // [patch brk] Breaks of each vehicle, grouped into classes.
    if (dim->HasBreakConstraints()) {
      d.brk_class.assign(d.num_vehicles, -1);
      FastIlsBreaks br;
      for (int v = 0; v < d.num_vehicles; ++v) {
        if (!FastIlsBreaksOfVehicle(model, dim, v, &br)) {
          d.valid = false;
          return d;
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
          for (int a = 1; a < n; ++a) br.svc[a] = cb(d.local_to_index[a], end);
        }
        int cls = -1;
        for (int k = 0; k < static_cast<int>(d.brk.size()) && cls < 0; ++k) {
          if (d.brk[k].SameAs(br)) cls = k;
        }
        if (cls < 0) {
          if (static_cast<int>(d.brk.size()) >= kFastIlsMaxArcClasses) {
            d.valid = false;
            return d;
          }
          cls = d.brk.size();
          d.brk.push_back(br);
        }
        d.brk_class[v] = cls;
      }
      d.has_brk = !d.brk.empty();
    }
  }
  FastIlsBuildStn(model, dims.time, &d);  // [c21]
  FastIlsBuildTdt(model, dims.time, &d);  // [d22a]
  FastIlsBuildGroups(model, &d);  // [dot13]
  FastIlsSetLocks(locks, &d);      // [dot14]
  FastIlsBuildDisj(model, &d);     // [dot20]
  FastIlsBuildPa(model, &d);       // [dot20 pdalt]
  FastIlsBuildReload(model, dims, &d);  // [d22c]
  FastIlsBuildRes(model, dims.time, &d);  // [d22b]
  FinalizeFastIlsData(&d);
  return d;
}

}  // namespace
