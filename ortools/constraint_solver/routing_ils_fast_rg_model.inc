// Fragment of routing_ils.cc (textual include): [d25b] which "range" dimensions
// (fuel with refuel stations, second time dimension with bounded waiting...)
// and which soft bounds on route ends the fast path takes.
// Range dimension: x[next] = x[i] + slack[i] + transit(i, next), slack[i] in a
// contiguous range per node, x[i] in a contiguous range and <= the capacity of
// the vehicle; x[i] + slack[i] itself is not bounded. Transits of any sign.
// The cumuls reachable at a node form an integer interval, so forward /
// backward intervals decide every insertion exactly
// (routing_ils_fast_rg_search.inc).
// Included before routing_ils_fast_dim_kinds.inc (GetFastIlsDimensions).
namespace {

constexpr int kFastIlsRgMaxDims = 8;  // [d25d] was 3
constexpr int64_t kFastIlsRgMaxValue = int64_t{1} << 40;  // |transit|, slack min

bool FastIlsRgContiguous(const IntVar* var) {
  return var->Size() == static_cast<uint64_t>(var->Max() - var->Min() + 1);
}

// True if `dim` is a range dimension without any cost.
bool FastIlsRgDimOk(const RoutingModel& model, const RoutingDimension* dim,
                    bool* negative) {
  if (dim->base_dimension() != nullptr ||
      dim->vehicle_to_cumul_dependent_class(0) != -1 ||
      dim->HasBreakConstraints() || dim->HasSoftSpanUpperBounds() ||
      dim->HasQuadraticCostSoftSpanUpperBounds() ||
      dim->HasPickupToDeliveryLimits() || !dim->GetNodePrecedences().empty() ||
      dim->global_span_cost_coefficient() != 0 ||
      FastIlsTdimIsBase(model, dim)) {
    return false;
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    const int64_t cap = dim->vehicle_capacities()[v];
    if (cap < 0 || dim->GetSpanCostCoefficientForVehicle(v) != 0 ||
        dim->GetSlackCostCoefficientForVehicle(v) != 0 ||
        dim->GetSpanUpperBoundForVehicle(v) < cap) {
      return false;
    }
    const IntVar* sc = dim->CumulVar(model.Start(v));
    if (sc->Min() > std::min(cap, sc->Max())) return false;
  }
  const int64_t num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls; ++i) {
    if (dim->HasCumulVarPiecewiseLinearCost(i) ||
        dim->HasCumulVarSoftUpperBound(i) || dim->HasCumulVarSoftLowerBound(i) ||
        !FastIlsRgContiguous(dim->CumulVar(i)) ||
        dim->CumulVar(i)->Min() > kFastIlsRgMaxValue) {
      return false;
    }
    if (i < static_cast<int64_t>(dim->forbidden_intervals().size()) &&
        dim->forbidden_intervals()[i].NumIntervals() > 0) {
      return false;
    }
  }
  const int64_t size = model.Size();
  for (int64_t i = 0; i < size; ++i) {
    const IntVar* slack = dim->SlackVar(i);
    if (!FastIlsRgContiguous(slack) || slack->Min() < 0 ||
        slack->Min() > kFastIlsRgMaxValue) {
      return false;
    }
  }
  // Transits: every class between visits, every vehicle at its ends.
  *negative = false;
  auto bad = [negative](int64_t t) {
    *negative |= t < 0;
    return t > kFastIlsRgMaxValue || t < -kFastIlsRgMaxValue;
  };
  std::vector<int> seen;
  for (int v = 0; v < model.vehicles(); ++v) {
    const auto& tv = dim->transit_evaluator(v);
    const int64_t start = model.Start(v), end = model.End(v);
    if (bad(tv(start, end))) return false;
    for (int64_t i = 0; i < size; ++i) {
      if (!model.IsStart(i) && (bad(tv(start, i)) || bad(tv(i, end)))) return false;
    }
    const int cls = dim->vehicle_to_class(v);
    if (std::find(seen.begin(), seen.end(), cls) != seen.end()) continue;
    seen.push_back(cls);
    for (int64_t i = 0; i < size; ++i) {
      if (model.IsStart(i)) continue;
      for (int64_t j = 0; j < size; ++j) {
        if (j != i && !model.IsStart(j) && bad(tv(i, j))) return false;
      }
    }
  }
  return true;
}

// GetFastIlsDimensions, for a dimension that is neither plain nor a time
// dimension. Without negative transits only next to the first time dimension.
bool FastIlsRgTake(const RoutingModel& model, const RoutingDimension* dim,
                   FastIlsDimensions* dims) {
  if (static_cast<int>(dims->rg.size()) >= kFastIlsRgMaxDims) return false;
  bool negative = false;
  if (!FastIlsRgDimOk(model, dim, &negative)) return false;
  if (!negative && dims->time == nullptr) return false;
  dims->rg.push_back(dim);
  return true;
}

bool FastIlsRgIs(const FastIlsDimensions& dims, const RoutingDimension* dim) {
  return std::find(dims.rg.begin(), dims.rg.end(), dim) != dims.rg.end();
}

// FastIlsIsApplicable: what a range dimension is not combined with (the parts
// only known with the data are refused by FastIlsBuildRg).
bool FastIlsRgOk(const RoutingModel& model, const FastIlsDimensions& dims) {
  if (dims.rg.empty()) return true;
  if (!model.GetPickupAndDeliveryPairs().empty()) {
    return FastIlsWhy("range dimension (fuel) with pickup and delivery pairs");
  }
  if (model.HasTypeRegulations()) {
    return FastIlsWhy("range dimension (fuel) with visit type rules");
  }
  if (!model.GetResourceGroups().empty()) {
    return FastIlsWhy("range dimension (fuel) with resource groups");
  }
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (dim->HasBreakConstraints() || dim->base_dimension() != nullptr ||
        !dim->GetNodePrecedences().empty()) {
      return FastIlsWhy("range dimension (fuel) with breaks, node precedences "
                        "or dependent transits");
    }
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (model.IsVehicleUsedWhenEmpty(v)) {
      return FastIlsWhy("range dimension (fuel) with a vehicle used when empty");
    }
  }
  return true;
}

// Soft bound at index i of a load / count dimension that the fast path prices
// (FastIlsData::eb): i is a route end, the end cumul is start demand + route
// load (unary, start cumul 0, no start slack, no negative demand).
bool FastIlsEbIndex(const RoutingModel& model, const RoutingDimension* dim,
                    int64_t i) {
  if (!model.IsEnd(i) || !dim->IsUnary()) return false;
  const int v = model.VehicleIndex(i);
  const int64_t start = model.Start(v);
  if (dim->CumulVar(start)->Min() != 0 || dim->CumulVar(start)->Max() != 0 ||
      dim->SlackVar(start)->Min() != 0 || dim->SlackVar(start)->Max() != 0) {
    return false;
  }
  auto ok = [](int64_t bound, int64_t coef) {
    return coef >= 0 && coef <= kFastIlsRgMaxValue &&
           bound <= kFastIlsRgMaxValue && bound >= -kFastIlsRgMaxValue;
  };
  if (dim->HasCumulVarSoftUpperBound(i) &&
      !ok(dim->GetCumulVarSoftUpperBound(i),
          dim->GetCumulVarSoftUpperBoundCoefficient(i))) {
    return false;
  }
  if (dim->HasCumulVarSoftLowerBound(i) &&
      !ok(dim->GetCumulVarSoftLowerBound(i),
          dim->GetCumulVarSoftLowerBoundCoefficient(i))) {
    return false;
  }
  const auto& demand = dim->GetUnaryTransitEvaluator(v);
  if (demand == nullptr) return false;
  int64_t sum = 0;
  for (int64_t a = 0; a < model.Size(); ++a) {
    if (model.IsStart(a) && a != start) continue;
    const int64_t q = demand(a);
    if (q < 0) return false;
    sum = CapAdd(sum, q);
  }
  // Costs far from overflows.
  sum = std::min(sum, dim->vehicle_capacities()[v]);
  int64_t cu = 0, cl = 0;
  if (dim->HasCumulVarSoftUpperBound(i)) {
    cu = CapProd(CapAdd(sum, std::abs(dim->GetCumulVarSoftUpperBound(i))),
                 dim->GetCumulVarSoftUpperBoundCoefficient(i));
  }
  if (dim->HasCumulVarSoftLowerBound(i)) {
    cl = CapProd(std::abs(dim->GetCumulVarSoftLowerBound(i)),
                 dim->GetCumulVarSoftLowerBoundCoefficient(i));
  }
  return cu < (int64_t{1} << 56) && cl < (int64_t{1} << 56);
}

// Index i is in several disjunctions, all of i alone with max cardinality 1:
// the same as one disjunction whose penalty is their sum (mandatory if one of
// them is), handled as a plain optional visit.
bool FastIlsSingleDisjs(const RoutingModel& model, int64_t i) {
  const auto& djs = model.GetDisjunctionIndices(i);
  for (const auto dj : djs) {
    if (model.GetDisjunctionNodeIndices(dj).size() != 1 ||
        model.GetDisjunctionMaxCardinality(dj) != 1) {
      return false;
    }
  }
  return djs.size() > 1;
}

}  // namespace
