// Fragment of routing_ils.cc (textual include), [c21]: model checks of the
// pickup-to-delivery limits (RoutingDimension::
// SetPickupToDeliveryLimitFunctionForPair) on the time dimension. Included
// after routing_ils_fast_sub_model.inc (FastIlsWhy), before
// routing_ils_fast_dims.inc (IsTimeFastIlsDimension calls
// FastIlsPdLimitDimOk).
//
// Meaning (routing_filters.cc PropagatePickupToDeliveryLimits,
// routing_lp_scheduling.cc): cumul(delivery) - cumul(pickup) <= limit, the
// cumuls being the visit start times, waiting (slack) allowed anywhere, so a
// vehicle may wait before the pickup to shorten the ride. The CP model has no
// such constraint (only the filters and the LP scheduler use it): the fast
// path checks it exactly (routing_ils_fast_pdlimit_core.inc) and
// ORT_ILS_FAST_CHECK checks it independently (routing_ils_fast_pdlimit_check
// .inc).
namespace {

// Features of the time dimension `dim` the pair bounds are not combined with
// (the schedule there is no longer "earliest times + free waiting"): costs on
// the times (span, slack, soft bounds, piecewise, global span), breaks, route
// duration limits, bounded waiting, visit domains with gaps. Returns the
// first one found, or nullptr.
const char* FastIlsStnConflict(const RoutingModel& model,
                               const RoutingDimension* dim) {
  const int num_vehicles = model.vehicles();
  if (dim->HasBreakConstraints()) return "breaks";
  if (dim->global_span_cost_coefficient() != 0) return "global span cost";
  if (dim->HasSoftSpanUpperBounds() ||
      dim->HasQuadraticCostSoftSpanUpperBounds()) {
    return "soft span upper bounds";
  }
  int64_t cap_max = 0;
  for (const int64_t c : dim->vehicle_capacities()) {
    cap_max = std::max(cap_max, c);
  }
  for (int v = 0; v < num_vehicles; ++v) {
    if (dim->GetSpanCostCoefficientForVehicle(v) != 0) return "span cost";
    if (dim->GetSlackCostCoefficientForVehicle(v) != 0) return "slack cost";
    if (dim->GetSpanUpperBoundForVehicle(v) < dim->vehicle_capacities()[v]) {
      return "span upper bound";
    }
  }
  const int64_t num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls; ++i) {
    if (dim->HasCumulVarSoftUpperBound(i) &&
        dim->GetCumulVarSoftUpperBoundCoefficient(i) != 0) {
      return "soft upper bounds";
    }
    if (dim->HasCumulVarSoftLowerBound(i) &&
        dim->GetCumulVarSoftLowerBoundCoefficient(i) != 0) {
      return "soft lower bounds";
    }
    if (dim->HasCumulVarPiecewiseLinearCost(i)) return "piecewise cumul cost";
    const IntVar* cumul = dim->CumulVar(i);
    if (cumul->Size() !=
        static_cast<uint64_t>(cumul->Max() - cumul->Min() + 1)) {
      return "windows with gaps";
    }
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (dim->SlackVar(i)->Max() < cap_max) return "bounded waiting";
  }
  return nullptr;
}

// Prints "fastils: <what> with <conflict>" (ORT_ILS_FAST_WHY): false.
bool FastIlsStnWhy(const char* what, const char* conflict) {
  FastIlsNote(what, conflict);  // [d25a]
  if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: %s with %s\n", what, conflict);
  }
  return false;
}

// True if the pickup-to-delivery limits of the time dimension `dim` (if any)
// are supported: pairs with one pickup and one delivery alternative, none of
// the features of FastIlsStnConflict.
bool FastIlsPdLimitDimOk(const RoutingModel& model,
                         const RoutingDimension* dim) {
  if (!dim->HasPickupToDeliveryLimits()) return true;
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  bool any = false;
  for (int k = 0; k < static_cast<int>(pairs.size()); ++k) {
    const int np = pairs[k].pickup_alternatives.size();
    const int nd = pairs[k].delivery_alternatives.size();
    for (int a = 0; a < np; ++a) {
      for (int b = 0; b < nd; ++b) {
        if (dim->GetPickupToDeliveryLimitForPair(k, a, b) ==
            std::numeric_limits<int64_t>::max()) {
          continue;
        }
        if (np != 1 || nd != 1) {
          return FastIlsWhy("pickup-delivery limit on a pair with alternatives");
        }
        any = true;
      }
    }
  }
  if (!any) return true;
  if (const char* c = FastIlsStnConflict(model, dim)) {
    return FastIlsStnWhy("pickup-delivery limit", c);
  }
  return true;
}

}  // namespace
