// Fragment of routing_ils.cc (textual include): fast-path capacity / length /
// global span dimension checks.
namespace {

// Checks shared by both kinds of dimensions: no cost, no soft bound, no
// break, no precedence, zero slack, non-restricted contiguous customer cumuls
// containing [0, max_capacity].
bool IsPlainFastIlsDimension(const RoutingModel& model,
                             const RoutingDimension* dim) {
  const int num_vehicles = model.vehicles();
  const int64_t size = model.Size();
  if (dim->base_dimension() != nullptr) return false;
  if (dim->vehicle_to_cumul_dependent_class(0) != -1) return false;
  if (dim->HasBreakConstraints()) return false;
  if (dim->HasSoftSpanUpperBounds()) return false;
  if (dim->HasQuadraticCostSoftSpanUpperBounds()) return false;
  if (dim->HasPickupToDeliveryLimits()) return false;
  if (!dim->GetNodePrecedences().empty()) return false;
  // [patch bal] Global span cost: binary dimension, coefficient > 0, start
  // cumuls fixed to 0 and zero slacks everywhere (route starts included), so
  // that every cumul is fixed by the routes: the end cumul of a route is its
  // length and the global span (max end cumul - min start cumul over the
  // non-empty routes, RoutingDimension::SetupGlobalSpanCost) is the length of
  // the longest route.
  if (dim->global_span_cost_coefficient() != 0) {
    // [dot19] Unary: a capacity dimension (route load, see
    // GetFastIlsDimensions).
    if (dim->global_span_cost_coefficient() < 0) return false;
    for (int v = 0; v < num_vehicles; ++v) {
      const IntVar* start_cumul = dim->CumulVar(model.Start(v));
      if (start_cumul->Min() != 0 || start_cumul->Max() != 0) return false;
      const IntVar* start_slack = dim->SlackVar(model.Start(v));
      if (start_slack->Min() != 0 || start_slack->Max() != 0) return false;
    }
  }
  for (int v = 0; v < num_vehicles; ++v) {
    // [patch soft] A span cost is accepted on a binary dimension whose slacks
    // are all zero (route length): the model then puts coefficient x transit
    // in the arc costs (and the slack cost is 0), so the fast-path arc
    // matrices already hold it.
    const int64_t span_cost = dim->GetSpanCostCoefficientForVehicle(v);
    if (span_cost != 0 &&
        (span_cost < 0 || dim->IsUnary() ||
         dim->SlackVar(model.Start(v))->Max() != 0)) {
      return false;
    }
    if (dim->GetSlackCostCoefficientForVehicle(v) != 0) return false;
    const IntVar* start_cumul = dim->CumulVar(model.Start(v));
    const IntVar* end_cumul = dim->CumulVar(model.End(v));
    if (end_cumul->Min() > 0) return false;
    if (start_cumul->Min() > 0 && !FastIlsSlIs(model, dim)) return false;  // [d25e]
  }
  int64_t max_capacity = 0;
  for (const int64_t c : dim->vehicle_capacities()) {
    max_capacity = std::max(max_capacity, c);
  }
  const int num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls; ++i) {
    if (dim->HasCumulVarPiecewiseLinearCost(i)) return false;
    if ((dim->HasCumulVarSoftUpperBound(i) || dim->HasCumulVarSoftLowerBound(i)) &&
        !FastIlsEbIndex(model, dim, i)) return false;  // [d25b] end loads
    if (i < static_cast<int64_t>(dim->forbidden_intervals().size()) &&
        dim->forbidden_intervals()[i].NumIntervals() > 0) {
      return false;
    }
  }
  for (int64_t i = 0; i < size; ++i) {
    if (model.IsStart(i)) continue;
    if (FastIlsReloadNode(model, dim, i)) continue;  // [d22c]
    if (dim->SlackVar(i)->Max() != 0 || dim->SlackVar(i)->Min() != 0) {
      return false;
    }
    const IntVar* cumul = dim->CumulVar(i);
    if (cumul->Min() > 0 || cumul->Max() < max_capacity) return false;
    if (cumul->Size() !=
        static_cast<uint64_t>(cumul->Max() - cumul->Min() + 1)) {
      return false;
    }
  }
  return true;
}

// Unary capacity dimension: demands >= 0, identical for all vehicles, zero at
// the starts.
bool IsCapacityFastIlsDimension(const RoutingModel& model,
                                const RoutingDimension* dim) {
  if (!dim->IsUnary()) return false;
  if (FastIlsSlIs(model, dim)) return true;  // [d25e] loaded starts
  const int num_vehicles = model.vehicles();
  const int64_t size = model.Size();
  // [dot17] A demand s >= 0 at the start (AddConstantDimension: every node,
  // the start included, counts) is paid by every route, empty or not (the
  // start -> end transit): the fast path uses the capacity minus s (see
  // BuildFastIlsData); s above the capacity is rejected.
  for (int v = 0; v < num_vehicles; ++v) {
    if (dim->GetUnaryTransitEvaluator(v) == nullptr) return false;
    const int64_t s = dim->GetUnaryTransitEvaluator(v)(model.Start(v));
    int64_t cap = dim->vehicle_capacities()[v];
    cap = std::min(cap, dim->CumulVar(model.End(v))->Max());
    cap = std::min(cap, dim->GetSpanUpperBoundForVehicle(v));
    if (s < 0 || s > cap) return false;
  }
  const auto& evaluator0 = dim->GetUnaryTransitEvaluator(0);
  std::vector<int> seen_classes;
  for (int v = 0; v < num_vehicles; ++v) {
    const int cls = dim->vehicle_to_class(v);
    if (std::find(seen_classes.begin(), seen_classes.end(), cls) !=
        seen_classes.end()) {
      continue;
    }
    seen_classes.push_back(cls);
    const auto& evaluator = dim->GetUnaryTransitEvaluator(v);
    for (int64_t i = 0; i < size; ++i) {
      if (model.IsStart(i)) continue;
      if (evaluator(i) != evaluator0(i)) return false;
    }
  }
  // [patch pd] A negative demand is only allowed at the delivery d of a pickup
  // & delivery pair (p, d) with demand(p) + demand(d) >= 0: as the fast path
  // serves p before d on the same route, the running load never goes below 0.
  for (int64_t i = 0; i < size; ++i) {
    if (model.IsStart(i)) continue;
    if (evaluator0(i) >= 0) continue;
    if (FastIlsReloadNode(model, dim, i)) continue;  // [d22c]
    if (!model.IsDelivery(i)) return false;
    const auto position = model.GetDeliveryPosition(i);
    if (!position.has_value()) return false;
    const auto& pair = model.GetPickupAndDeliveryPairs()[position->pd_pair_index];
    for (const int64_t p : pair.pickup_alternatives) {  // [dot20 pdalt]
      if (CapAdd(evaluator0(p), evaluator0(i)) < 0) return false;
    }
  }
  return true;
}

// Binary "route length" dimension: transits >= 0, empty routes feasible.
// [patch md] Transits may depend on the vehicle (transit class and own
// start/end); the fast path keeps one matrix per (transit class, start, end).
bool IsLengthFastIlsDimension(const RoutingModel& model,
                              const RoutingDimension* dim) {
  const int num_vehicles = model.vehicles();
  const int64_t size = model.Size();
  std::vector<int64_t> customers;
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i)) customers.push_back(i);
  }
  std::vector<int> seen_classes;
  for (int v = 0; v < num_vehicles; ++v) {
    const auto& tv = dim->transit_evaluator(v);
    const int64_t start = model.Start(v);
    const int64_t end = model.End(v);
    const int64_t start_end = tv(start, end);
    if (start_end < 0) return false;
    if (start_end != 0 && start_end > dim->vehicle_capacities()[v]) {
      return false;
    }
    for (const int64_t i : customers) {
      if (tv(start, i) < 0 || tv(i, end) < 0) return false;
    }
    const int cls = dim->vehicle_to_class(v);
    if (std::find(seen_classes.begin(), seen_classes.end(), cls) !=
        seen_classes.end()) {
      continue;
    }
    seen_classes.push_back(cls);
    for (const int64_t i : customers) {
      for (const int64_t j : customers) {
        if (i != j && tv(i, j) < 0) return false;
      }
    }
  }
  return true;
}

// Classifies the dimensions of the model; returns false if one of them is
// not handled by the fast path.
// [patch bal] True if no route of a length dimension can reach the bound of
// any vehicle (min of capacity, end cumul max and span upper bound): a route
// leaves each node at most once, so its length is at most the largest start
// arc plus, over the visits, their largest outgoing arc.
bool FastIlsLengthUnbounded(const RoutingModel& model,
                            const RoutingDimension* dim) {
  const int64_t size = model.Size();
  std::vector<int64_t> customers;
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i) && model.ActiveVar(i)->Max() != 0) {
      customers.push_back(i);
    }
  }
  std::vector<int> seen_classes;
  std::vector<int64_t> class_out;  // per seen class: sum of the largest arcs
  std::vector<int64_t> row_max(customers.size());
  for (int v = 0; v < model.vehicles(); ++v) {
    const auto& tv = dim->transit_evaluator(v);
    const int cls = dim->vehicle_to_class(v);
    const auto it = std::find(seen_classes.begin(), seen_classes.end(), cls);
    int64_t inner = 0;  // sum over visits of the largest arc to a visit
    if (it == seen_classes.end()) {
      for (size_t a = 0; a < customers.size(); ++a) {
        int64_t mx = 0;
        for (const int64_t j : customers) {
          if (j != customers[a]) mx = std::max(mx, tv(customers[a], j));
        }
        inner = CapAdd(inner, mx);
      }
      seen_classes.push_back(cls);
      class_out.push_back(inner);
    } else {
      inner = class_out[it - seen_classes.begin()];
    }
    const int64_t start = model.Start(v);
    const int64_t end = model.End(v);
    int64_t start_max = tv(start, end);
    int64_t end_max = 0;
    for (const int64_t i : customers) {
      start_max = std::max(start_max, tv(start, i));
      end_max = std::max(end_max, tv(i, end));
    }
    // Start arc, arcs between visits (each <= its tail's largest arc to a
    // visit), end arc.
    const int64_t bound = CapAdd(CapAdd(start_max, inner), end_max);
    int64_t lim = dim->vehicle_capacities()[v];
    lim = std::min(lim, dim->CumulVar(end)->Max());
    lim = std::min(lim, dim->GetSpanUpperBoundForVehicle(v));
    if (bound > lim) return false;
  }
  return true;
}

bool GetFastIlsDimensions(const RoutingModel& model, FastIlsDimensions* dims) {
  const std::vector<const RoutingDimension*> cq = FastIlsCqDims(model);  // [d25d]
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (FastIlsUcTwinOf(model, dim) != nullptr) continue;  // [d25c] linked slacks
    if (std::find(cq.begin(), cq.end(), dim) != cq.end()) {  // [d25d]
      if (!FastIlsCqTake(model, dim, dims)) return false;
      continue;
    }
    if (!IsPlainFastIlsDimension(model, dim)) {
      if (dims->time == nullptr && IsTimeFastIlsDimension(model, dim)) {
        dims->time = dim;
        // [dot19] Global span on the time dimension (FastIlsTimeGspanOk):
        // route transits under its own matrices.
        if (dim->global_span_cost_coefficient() != 0) {
          if (dims->gspan != nullptr) return false;
          dims->gspan = dim;
        }
        continue;
      }
      if (FastIlsTdimTakeTime(model, dim, dims)) continue;  // [d24a]
      if (FastIlsRgTake(model, dim, dims)) continue;  // [d25b]
      return false;
    }
    // [patch bal] Global span cost (see IsPlainFastIlsDimension): at most one
    // such dimension; it takes the length slot only if its bounds can be
    // reached (a second length limit is not handled).
    if (dim->global_span_cost_coefficient() != 0) {
      if (dims->gspan != nullptr) return false;
      // [dot19] On a capacity dimension: the route load (start cumul 0, zero
      // slacks), checked as a capacity.
      if (dim->IsUnary()) {
        if (!IsCapacityFastIlsDimension(model, dim)) return false;
        dims->capacity.push_back(dim);
        dims->gspan = dim;
        continue;
      }
      if (!IsLengthFastIlsDimension(model, dim)) {
        return false;
      }
      dims->gspan = dim;
      if (!FastIlsLengthUnbounded(model, dim)) {
        if (dims->length != nullptr) {
          dims->xlen.push_back(dim);  // [d24a] extra length limit
        } else {
          dims->length = dim;
        }
      }
      continue;
    }
    if (FastIlsEnergyFreeDim(model, dim)) continue;  // [d23b]
    if (IsCapacityFastIlsDimension(model, dim)) {
      dims->capacity.push_back(dim);
    } else if (dims->length == nullptr && !dim->IsUnary() &&
               IsLengthFastIlsDimension(model, dim)) {
      dims->length = dim;
    } else if (!FastIlsTdimTakeLen(model, dim, dims) &&  // [d24a]
               !FastIlsRgTake(model, dim, dims)) {        // [d25d]
      return false;
    }
  }
  return FastIlsTdimFinish(model, dims);  // [d24a]
}

}  // namespace
