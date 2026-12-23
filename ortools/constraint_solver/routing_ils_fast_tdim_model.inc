// Fragment of routing_ils.cc (textual include): [d24a] which dimensions the
// fast path takes besides one length and one time dimension:
// - extra length limits (FastIlsDimensions::xlen, at most kFastIlsTdimMaxLen):
//   plain binary dimensions (IsPlainFastIlsDimension: zero slacks, no soft
//   bound, no cost but a span cost, which the model already puts in the arc
//   costs) with transits >= 0 whose limit (capacity, end cumul max, span upper
//   bound) can be reached; a dimension whose limit can never be reached is
//   left out (it never binds);
// - a second time dimension (FastIlsDimensions::time2): windows and free
//   waiting only, its own earliest / latest schedule per route; see
//   FastIlsTime2Ok for what is refused.
// Included before routing_ils_fast_dim_kinds.inc (GetFastIlsDimensions).
namespace {

constexpr int kFastIlsTdimMaxLen = 4;  // [d24a] extra length dimensions

bool IsPlainFastIlsDimension(const RoutingModel& model,
                             const RoutingDimension* dim);
bool FastIlsLengthUnbounded(const RoutingModel& model,
                            const RoutingDimension* dim);

// [d24a] True if another dimension is built on top of `dim` (its transits
// depend on the cumuls of `dim`): such a dimension is not handled here.
bool FastIlsTdimIsBase(const RoutingModel& model, const RoutingDimension* dim) {
  for (const RoutingDimension* other : model.GetDimensions()) {
    if (other != dim && other->base_dimension() == dim) return true;
  }
  return false;
}

// [d24a] Plain-branch dimension that is neither a capacity nor the first
// length dimension: an extra length limit (or ignored when it can never bind).
// False: not handled (GetFastIlsDimensions refuses the model).
bool FastIlsTdimTakeLen(const RoutingModel& model, const RoutingDimension* dim,
                        FastIlsDimensions* dims) {
  if (dim->IsUnary() || dim->global_span_cost_coefficient() != 0) return false;
  if (FastIlsTdimIsBase(model, dim)) return false;
  if (!IsLengthFastIlsDimension(model, dim)) return false;
  if (FastIlsLengthUnbounded(model, dim)) return true;  // never binds
  dims->xlen.push_back(dim);
  return true;
}

// [d24a] Second time dimension: binary transits >= 0 (as a length
// dimension), free waiting everywhere (slack in [0, >= max capacity]), hard
// contiguous cumul ranges, every empty route feasible. Refused: unary or
// dependent transits (base dimension, cumul-dependent), breaks, soft span
// bounds, pickup & delivery limits, node precedences, global span cost, span
// cost, slack cost, span upper bounds below the capacity, piecewise / soft
// cumul costs, forbidden intervals, dimensions others are built on.
bool FastIlsTime2Ok(const RoutingModel& model, const RoutingDimension* dim) {
  if (dim->IsUnary() || dim->base_dimension() != nullptr) return false;
  if (dim->vehicle_to_cumul_dependent_class(0) != -1) return false;
  if (dim->HasBreakConstraints() || dim->HasSoftSpanUpperBounds() ||
      dim->HasQuadraticCostSoftSpanUpperBounds() ||
      dim->HasPickupToDeliveryLimits() || !dim->GetNodePrecedences().empty() ||
      dim->global_span_cost_coefficient() != 0) {
    return false;
  }
  if (FastIlsTdimIsBase(model, dim)) return false;
  auto contiguous = [](const IntVar* var) {
    return var->Size() == static_cast<uint64_t>(var->Max() - var->Min() + 1);
  };
  int64_t cap_max = 0;
  for (int v = 0; v < model.vehicles(); ++v) {
    const int64_t cap = dim->vehicle_capacities()[v];
    if (cap < 0) return false;
    cap_max = std::max(cap_max, cap);
    if (dim->GetSpanCostCoefficientForVehicle(v) != 0) return false;
    if (dim->GetSlackCostCoefficientForVehicle(v) != 0) return false;
    if (dim->GetSpanUpperBoundForVehicle(v) < cap) return false;
    const IntVar* sc = dim->CumulVar(model.Start(v));
    const IntVar* ec = dim->CumulVar(model.End(v));
    if (!contiguous(sc) || !contiguous(ec)) return false;
    const int64_t t0 = std::max<int64_t>(0, sc->Min());
    const int64_t t1 = std::min(cap, ec->Max());
    if (t0 > std::min(cap, sc->Max())) return false;
    if (CapAdd(t0, dim->GetTransitValue(model.Start(v), model.End(v), v)) > t1 ||
        ec->Min() > t1) {
      return false;  // empty route infeasible
    }
  }
  const int64_t num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls; ++i) {
    if (dim->HasCumulVarPiecewiseLinearCost(i) ||
        dim->HasCumulVarSoftUpperBound(i) || dim->HasCumulVarSoftLowerBound(i)) {
      return false;
    }
    if (i < static_cast<int64_t>(dim->forbidden_intervals().size()) &&
        dim->forbidden_intervals()[i].NumIntervals() > 0) {
      return false;
    }
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    const IntVar* slack = dim->SlackVar(i);
    if (slack->Min() != 0 || slack->Max() < cap_max) return false;
    if (model.IsStart(i)) continue;
    const IntVar* cumul = dim->CumulVar(i);
    if (!contiguous(cumul) || cumul->Min() < 0) return false;
  }
  return IsLengthFastIlsDimension(model, dim);
}

// [d24a] Non-plain dimension met while the time slot is taken: the second
// time dimension if FastIlsTime2Ok (only one).
bool FastIlsTdimTakeTime(const RoutingModel& model, const RoutingDimension* dim,
                         FastIlsDimensions* dims) {
  if (dims->time == nullptr || dims->time2 != nullptr) return false;
  if (!FastIlsTime2Ok(model, dim)) return false;
  dims->time2 = dim;
  return true;
}

// [d24a] End of GetFastIlsDimensions: bounded number of extra lengths.
bool FastIlsTdimFinish(const RoutingModel& model, FastIlsDimensions* dims) {
  (void)model;
  if (static_cast<int>(dims->xlen.size()) > kFastIlsTdimMaxLen) {
    return FastIlsWhy("more than 4 extra length dimensions");
  }
  return true;
}

}  // namespace
