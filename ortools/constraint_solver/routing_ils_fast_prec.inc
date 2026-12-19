// Fragment of routing_ils.cc (textual include), [c21]: model checks of the
// node precedences (RoutingDimension::AddNodePrecedence) on the time
// dimension. Included after routing_ils_fast_pdlimit.inc, before
// routing_ils_fast_dims.inc (IsTimeFastIlsDimension calls
// FastIlsPrecDimOk).
//
// Meaning (routing.cc, CP constraint posted in CloseModel): when both visits
// are performed (performed_constraint decides which activity combinations
// are allowed), cumul(second) >= cumul(first) + offset, also across routes.
// The CP model enforces it (the restore check sees a violation).
//
// Supported:
//  - first and second are the two visits of one pickup-delivery pair (one
//    alternative each): a bound on t(delivery) - t(pickup) of FastIlsStnData
//    (routing_ils_fast_pdlimit_build.inc), with no feature of
//    FastIlsStnConflict. The pair forces equal activity, so every
//    performed_constraint holds.
//  - any other two visits (maybe on two routes), both visits of the model
//    (no start / end), windows without gaps, void activity rule
//    (kFirstAndSecondIndependent, or both visits mandatory): if the windows
//    do not already imply it, the fast path NARROWS the two windows at a
//    split time m (first starts by m - offset, second from m;
//    FastIlsNarrowPrec, routing_ils_fast_pdlimit_build.inc). Safe (every
//    schedule then meets the precedence, on one route or two) but may lose
//    solutions that need another split; m is the middle of the allowed range.
// Rejected otherwise ("fastils: node precedence ...").
namespace {

// Pair index of the pickup / delivery visits (index, as in the model) if
// they are the two visits of one pair; -1 otherwise.
int FastIlsPrecPair(const RoutingModel& model, int64_t pickup,
                    int64_t delivery) {
  const auto p = model.GetPickupPosition(pickup);
  const auto d = model.GetDeliveryPosition(delivery);
  if (!p.has_value() || !d.has_value()) return -1;
  if (p->pd_pair_index != d->pd_pair_index) return -1;
  return p->pd_pair_index;
}

// Costs of the time dimension that depend on the schedule (the fast path
// prices schedules inside windows narrowed by FastIlsNarrowPrec, the CP
// finalizer inside the model's ones): the first one found, or nullptr.
const char* FastIlsTimeCostConflict(const RoutingModel& model,
                                    const RoutingDimension* dim) {
  if (dim->global_span_cost_coefficient() != 0) return "global span cost";
  if (dim->HasSoftSpanUpperBounds() ||
      dim->HasQuadraticCostSoftSpanUpperBounds()) {
    return "soft span upper bounds";
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (dim->GetSpanCostCoefficientForVehicle(v) != 0) return "span cost";
    if (dim->GetSlackCostCoefficientForVehicle(v) != 0) return "slack cost";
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
  }
  return nullptr;
}

bool FastIlsPrecDimOk(const RoutingModel& model, const RoutingDimension* dim) {
  const auto& precs = dim->GetNodePrecedences();
  if (precs.empty()) return true;
  using PC = RoutingDimension::NodePrecedence::PerformedConstraint;
  const int64_t size = model.Size();
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  bool in_pair = false;
  for (const auto& pr : precs) {
    const int64_t f = pr.first_node;
    const int64_t s = pr.second_node;
    if (f < 0 || s < 0 || f >= size || s >= size || model.IsStart(f) ||
        model.IsStart(s) || f == s) {
      return FastIlsWhy("node precedence on a route start or end");
    }
    int k = FastIlsPrecPair(model, f, s);
    if (k < 0) k = FastIlsPrecPair(model, s, f);
    if (k >= 0) {
      if (pairs[k].pickup_alternatives.size() != 1 ||
          pairs[k].delivery_alternatives.size() != 1) {
        return FastIlsWhy("node precedence on a pair with alternatives");
      }
      in_pair = true;
      continue;
    }
    const IntVar* cf = dim->CumulVar(f);
    const IntVar* cs = dim->CumulVar(s);
    if (CapAdd(cf->Max(), pr.offset) > cs->Min()) {  // not implied: narrowed
      if (cf->Size() != static_cast<uint64_t>(cf->Max() - cf->Min() + 1) ||
          cs->Size() != static_cast<uint64_t>(cs->Max() - cs->Min() + 1)) {
        return FastIlsWhy("node precedence on windows with gaps");
      }
      if (CapAdd(cf->Min(), pr.offset) > cs->Max()) {
        return FastIlsWhy("node precedence that no schedule meets");
      }
      // Narrowed windows change the cost of a schedule: no time costs.
      if (const char* c = FastIlsTimeCostConflict(model, dim)) {
        return FastIlsStnWhy("node precedence across routes", c);
      }
    }
    const bool mandatory = model.GetDisjunctionIndices(f).empty() &&
                           model.GetDisjunctionIndices(s).empty();
    if (pr.performed_constraint != PC::kFirstAndSecondIndependent &&
        !mandatory) {
      return FastIlsWhy("node precedence with an activity rule");
    }
  }
  if (!in_pair) return true;
  if (const char* c = FastIlsStnConflict(model, dim)) {
    return FastIlsStnWhy("node precedence in a pair", c);
  }
  return true;
}

}  // namespace
