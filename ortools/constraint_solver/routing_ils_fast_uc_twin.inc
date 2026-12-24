// Fragment of routing_ils.cc (textual include): [d25c] twin dimensions, linked
// by SlackVar(a, i) == SlackVar(b, i) at every visit (cvrptw with open start
// times): `a` is the time dimension with free starts, `b` has the same
// transits and starts at 0. Then b's cumul at a visit is a's cumul minus a's
// departure (its own start slack taken as 0, which only lowers the cumuls), so
// b only says: duration of the route <= capacity of b. b is dropped and its
// capacity becomes a span upper bound of a.
namespace {

bool FastIlsUcTwinOk(const RoutingModel& model, const FastIlsUcModel& uc,
                     int ia, int ib) {
  const RoutingDimension* const a = model.GetDimensions()[ia];
  const RoutingDimension* const b = model.GetDimensions()[ib];
  const int64_t size = model.Size();
  const int nv = model.vehicles();
  std::vector<char> linked(size, 0);
  for (const FastIlsUcTwin& t : uc.twins) {
    if ((t.a == ia && t.b == ib) || (t.a == ib && t.b == ia)) linked[t.i] = 1;
  }
  for (const RoutingDimension* d : {a, b}) {
    if (d->base_dimension() != nullptr || d->HasBreakConstraints() ||
        d->vehicle_to_cumul_dependent_class(0) != -1 || d->IsUnary() ||
        !d->GetNodePrecedences().empty() || d->HasPickupToDeliveryLimits()) {
      return false;
    }
  }
  // b: no cost, no window, starts at 0.
  if (b->global_span_cost_coefficient() != 0 || b->HasSoftSpanUpperBounds() ||
      b->HasQuadraticCostSoftSpanUpperBounds()) {
    return false;
  }
  int64_t cap_max = 0;
  for (const int64_t c : b->vehicle_capacities()) cap_max = std::max(cap_max, c);
  for (int64_t i = 0; i < size + nv; ++i) {
    const IntVar* const c = b->CumulVar(i);
    if (b->HasCumulVarSoftUpperBound(i) || b->HasCumulVarSoftLowerBound(i) ||
        b->HasCumulVarPiecewiseLinearCost(i) || c->Min() != 0 ||
        a->HasCumulVarSoftLowerBound(i)) {
      return false;
    }
    const int v = model.IsStart(i) || model.IsEnd(i) ? model.VehicleIndex(i) : -1;
    if (model.IsStart(i) ? c->Max() != 0
                         : c->Max() < (v >= 0 ? b->vehicle_capacities()[v] : cap_max)) {
      return false;
    }
    if (model.IsEnd(i) && a->CumulVar(i)->Min() != 0) return false;
    if (i >= size) continue;
    if (static_cast<int64_t>(b->forbidden_intervals().size()) > i &&
        b->forbidden_intervals()[i].NumIntervals() > 0) {
      return false;
    }
    if (b->SlackVar(i)->Min() != 0) return false;
    if (v >= 0) {
      if (!linked[i] && a->SlackVar(i)->Max() != 0) return false;
    } else if (!linked[i] && model.ActiveVar(i)->Max() != 0) {
      return false;
    }
    if (linked[i] && b->SlackVar(i)->Max() < a->SlackVar(i)->Max()) return false;
  }
  for (int v = 0; v < nv; ++v) {
    if (b->GetSpanCostCoefficientForVehicle(v) != 0 ||
        b->GetSlackCostCoefficientForVehicle(v) != 0 ||
        b->GetSpanUpperBoundForVehicle(v) < b->vehicle_capacities()[v] ||
        a->GetSpanCostCoefficientForVehicle(v) != 0) {
      return false;
    }
    const auto& ta = a->transit_evaluator(v);
    const auto& tb = b->transit_evaluator(v);
    bool same_class = v > 0;  // same evaluators as vehicle 0: checked once
    same_class = same_class && a->vehicle_to_class(v) == a->vehicle_to_class(0) &&
                 b->vehicle_to_class(v) == b->vehicle_to_class(0);
    for (int64_t i = 0; i < size; ++i) {
      if (model.IsStart(i) && i != model.Start(v)) continue;
      for (int64_t j = 0; j < size + nv; ++j) {
        if (j < size ? model.IsStart(j) : j != model.End(v)) continue;
        if (same_class && i != model.Start(v) && j < size) continue;
        if (i != j && ta(i, j) != tb(i, j)) return false;
      }
    }
  }
  return true;
}

// The dimension dim is replaced by its twin (nullptr: no).
const RoutingDimension* FastIlsUcTwinOf(const RoutingModel& model,
                                        const RoutingDimension* dim) {
  const auto uc = FastIlsUcGet(model);
  if (uc == nullptr || uc->twins.empty()) return nullptr;
  const auto& dims = model.GetDimensions();
  for (const FastIlsUcTwin& t : uc->twins) {
    for (const auto& [a, b] : {std::pair{t.a, t.b}, std::pair{t.b, t.a}}) {
      if (dims[b] == dim) {
        return FastIlsUcTwinOk(model, *uc, a, b) ? dims[a] : nullptr;
      }
    }
  }
  return nullptr;
}

// Span upper bound of vehicle v on dim, the capacity of a twin included.
int64_t FastIlsUcSpanUb(const RoutingModel& model, const RoutingDimension* dim,
                        int v) {
  int64_t ub = dim->GetSpanUpperBoundForVehicle(v);
  const auto uc = FastIlsUcGet(model);
  if (uc == nullptr || uc->twins.empty()) return ub;
  for (const RoutingDimension* other : model.GetDimensions()) {
    if (other != dim && FastIlsUcTwinOf(model, other) == dim) {
      ub = std::min(ub, other->vehicle_capacities()[v]);
    }
  }
  return ub;
}

}  // namespace
