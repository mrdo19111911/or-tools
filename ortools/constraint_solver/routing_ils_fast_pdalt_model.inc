// Fragment of routing_ils.cc (textual include, after
// routing_ils_fast_arcs.inc, before routing_ils_fast_model_checks.inc):
// [dot20 pdalt] which pickup and delivery pairs with alternatives
// (AddPickupAndDeliverySets) the fast path takes (data:
// routing_ils_fast_pdalt_data.inc; build and self-check:
// routing_ils_fast_pdalt_build.inc; search: routing_ils_fast_pdalt.inc).
namespace {

// True if index i is an alternative of a pair with several pickup or
// delivery indices (its penalty is counted per request, not per index).
bool FastIlsPaIndex(const RoutingModel& model, int64_t i) {
  const auto pp = model.GetPickupPosition(i);
  const auto dp = model.GetDeliveryPosition(i);
  if (!pp.has_value() && !dp.has_value()) return false;
  const auto& pair = model.GetPickupAndDeliveryPairs()[
      pp.has_value() ? pp->pd_pair_index : dp->pd_pair_index];
  return pair.pickup_alternatives.size() > 1 ||
         pair.delivery_alternatives.size() > 1;
}

// Called by FastIlsPairsSupported for a pair with several pickup or delivery
// indices: on success marks its indices in *sibling (pickups -> first
// delivery, deliveries -> first pickup). Taken: each side is one max
// cardinality 1 disjunction holding exactly its indices (as
// AddPickupAndDeliverySets makes it), each index in no other disjunction,
// pair, same-vehicle or same-activity group, not forced active / inactive,
// no LIFO / FIFO policy, no visit type regulation; a mandatory request needs
// a vehicle allowed for one of its (pickup, delivery).
bool FastIlsPaPairOk(const RoutingModel& model, const PickupDeliveryPair& pair,
                     std::vector<int64_t>* sibling, const char** why) {
  const int64_t size = model.Size();
  const auto& ps = pair.pickup_alternatives;
  const auto& ds = pair.delivery_alternatives;
  *why = "unsupported pair indices";
  if (ps.empty() || ds.empty() || ps[0] < 0 || ps[0] >= size) return false;
  const auto pos = model.GetPickupPosition(ps[0]);
  if (!pos.has_value()) return false;
  const auto& pdd = model.GetPickupAndDeliveryDisjunctions();
  if (pos->pd_pair_index >= static_cast<int>(pdd.size())) return false;
  const auto [dp, dd] = pdd[pos->pd_pair_index];
  *why = "pickup and delivery alternatives without their disjunctions";
  if (dp == RoutingModel::kNoDisjunction || dd == RoutingModel::kNoDisjunction) {
    return false;
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (model.GetPickupAndDeliveryPolicyOfVehicle(v) !=
        RoutingModel::PICKUP_AND_DELIVERY_NO_ORDER) {
      *why = "pickup and delivery alternatives with LIFO or FIFO";
      return false;
    }
  }
  if (model.HasTypeRegulations()) {
    *why = "pickup and delivery alternatives with visit types";
    return false;
  }
  for (int side = 0; side < 2; ++side) {
    const auto& alts = side == 0 ? ps : ds;
    const RoutingModel::DisjunctionIndex dj = side == 0 ? dp : dd;
    if (model.GetDisjunctionMaxCardinality(dj) != 1 ||
        model.GetDisjunctionNodeIndices(dj) != alts) {
      *why = "pickup and delivery alternatives: disjunction other than "
             "its alternatives with max cardinality 1";
      return false;
    }
    for (const int64_t i : alts) {
      *why = "unsupported pair indices";
      if (i < 0 || i >= size || model.IsStart(i) || model.IsEnd(i)) return false;
      if ((*sibling)[i] >= 0) return false;
      (*sibling)[i] = side == 0 ? ds[0] : ps[0];
      if (model.GetDisjunctionIndices(i).size() != 1) {
        *why = "pickup or delivery alternative in several disjunctions";
        return false;
      }
      // A lone mandatory alternative is active anyway (the whole request is
      // mandatory then, see FastIlsBuildPa).
      const bool lone_mandatory =
          alts.size() == 1 && model.GetDisjunctionPenalty(dj) < 0;
      if (FastIlsInactive(model, i) ||
          (model.ActiveVar(i)->Min() == 1 && !lone_mandatory)) {
        *why = "pickup or delivery alternative forced inactive or active";
        return false;
      }
      if (model.GetSameVehicleIndicesOfIndex(i).size() > 1 ||
          model.GetSameActivityIndicesOfIndex(i).size() > 1) {
        *why = "pickup or delivery alternative in a same-vehicle or "
               "same-activity group";
        return false;
      }
    }
  }
  if (model.GetDisjunctionPenalty(dp) >= 0 &&
      model.GetDisjunctionPenalty(dd) >= 0) {
    return true;  // optional: left out if no vehicle fits
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    for (const int64_t p : ps) {
      if (!FastIlsVehicleAllowed(model, v, p)) continue;
      for (const int64_t q : ds) {
        if (FastIlsVehicleAllowed(model, v, q)) return true;
      }
    }
  }
  *why = "mandatory pair without a vehicle allowed for both indices";
  return false;
}

}  // namespace
