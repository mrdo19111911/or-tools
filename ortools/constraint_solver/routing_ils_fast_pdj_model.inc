// Fragment of routing_ils.cc (textual include, after
// routing_ils_fast_dim_kinds.inc, before routing_ils_fast_disj_model.inc):
// [d25e] a pickup p and its delivery d in one disjunction
// (AddDisjunction({p, d}, penalty, 2)), and path precedences on length-like
// dimensions.
// Semantics (RoutingModel::CreateDisjunction): with n of {p, d} active,
// PENALIZE_ONCE costs penalty x (n != 2), PENALIZE_PER_INACTIVE costs
// penalty x (2 - n), a negative penalty forces n == 2. When the model ties the
// activity of p and d (VehicleVar(p) == VehicleVar(d), a same-activity group
// or a negative penalty) n is 0 or 2, so the pair is an optional pair of the
// fast path ([patch pdo]) left out at cost penalty (ONCE) or 2 x penalty
// (PER_INACTIVE). Without a tie the CP model also accepts half a pair, maybe
// at a lower cost: refused.
namespace {

// Disjunction dj is {i, j} with max cardinality 2.
bool FastIlsPdjPairDj(const RoutingModel& model,
                      RoutingModel::DisjunctionIndex dj, int64_t i, int64_t j) {
  const auto& nodes = model.GetDisjunctionNodeIndices(dj);
  return nodes.size() == 2 && model.GetDisjunctionMaxCardinality(dj) == 2 &&
         ((nodes[0] == i && nodes[1] == j) || (nodes[0] == j && nodes[1] == i));
}

// The other index of the pair of i (one pickup, one delivery), or -1.
int64_t FastIlsPdjSibling(const RoutingModel& model, int64_t i) {
  const auto pp = model.GetPickupPosition(i);
  const auto dp = model.GetDeliveryPosition(i);
  if (pp.has_value() == dp.has_value()) return -1;
  const auto& pair = model.GetPickupAndDeliveryPairs()[
      pp.has_value() ? pp->pd_pair_index : dp->pd_pair_index];
  if (pair.pickup_alternatives.size() != 1 ||
      pair.delivery_alternatives.size() != 1) {
    return -1;
  }
  return pp.has_value() ? pair.delivery_alternatives[0]
                        : pair.pickup_alternatives[0];
}

// p and d are both active or both inactive in every solution of the model.
bool FastIlsPdjTied(const RoutingModel& model, int64_t p, int64_t d) {
  const auto has = [d](const std::vector<int>& group) {
    return std::find(group.begin(), group.end(), d) != group.end();
  };
  if (has(model.GetSameVehicleIndicesOfIndex(p)) ||
      has(model.GetSameActivityIndicesOfIndex(p))) {
    return true;
  }
  for (const auto dj : model.GetDisjunctionIndices(p)) {
    if (FastIlsPdjPairDj(model, dj, p, d) && model.GetDisjunctionPenalty(dj) < 0) {
      return true;
    }
  }
  return false;
}

// True if i is in a pair whose disjunctions are all {i} / {sibling} (max
// cardinality 1) or {i, sibling} (max cardinality 2), at least one of the
// latter, with a tied activity: handled as an optional pair.
bool FastIlsPdjNode(const RoutingModel& model, int64_t i) {
  if (i < 0 || i >= model.Size() || model.IsStart(i)) return false;
  const int64_t j = FastIlsPdjSibling(model, i);
  if (j < 0 || j >= model.Size() || j == i) return false;
  bool any = false;
  for (const int64_t a : {i, j}) {
    for (const auto dj : model.GetDisjunctionIndices(a)) {
      if (FastIlsPdjPairDj(model, dj, i, j)) {
        any = true;
      } else if (model.GetDisjunctionNodeIndices(dj).size() != 1 ||
                 model.GetDisjunctionMaxCardinality(dj) != 1) {
        return false;
      }
    }
  }
  return any && FastIlsPdjTied(model, i, j);
}

// True if disjunction k belongs to such a pair (not a "multi" disjunction).
bool FastIlsPdjIs(const RoutingModel& model, int k) {
  const auto& nodes =
      model.GetDisjunctionNodeIndices(RoutingModel::DisjunctionIndex(k));
  return !nodes.empty() && FastIlsPdjNode(model, nodes[0]);
}

// Part of the penalty (>= 0) of disjunction dj counted at index i by
// FastIlsPenalty: PENALIZE_ONCE on a pair is counted at its pickup only.
int64_t FastIlsPdjShare(const RoutingModel& model,
                        RoutingModel::DisjunctionIndex dj, int64_t i) {
  if (model.GetDisjunctionNodeIndices(dj).size() == 2 &&
      model.GetDisjunctionMaxCardinality(dj) == 2 &&
      model.GetDisjunctionPenaltyCostBehavior(dj) ==
          RoutingModel::PenaltyCostBehavior::PENALIZE_ONCE &&
      model.IsDelivery(i)) {
    return 0;
  }
  return model.GetDisjunctionPenalty(dj);
}

// Reason printed when a disjunction holding a pickup or a delivery is refused.
const char* FastIlsPdjWhy(const RoutingModel& model,
                          RoutingModel::DisjunctionIndex dj) {
  const auto& nodes = model.GetDisjunctionNodeIndices(dj);
  if (nodes.size() == 2 && FastIlsPdjSibling(model, nodes[0]) == nodes[1]) {
    if (model.GetDisjunctionMaxCardinality(dj) != 2) {
      return "disjunction {pickup, delivery} with max cardinality other than 2";
    }
    if (!FastIlsPdjTied(model, nodes[0], nodes[1])) {
      return "disjunction {pickup, delivery} without VehicleVar(pickup) == "
             "VehicleVar(delivery) (half a pair is allowed)";
    }
  }
  return "pickup or delivery in a disjunction of several indices";
}

// CumulVar(p) <= CumulVar(d) follows from "p before d on one route" when no
// transit is negative (slacks never are): length limits, extra length limits,
// the global span dimension, dimensions whose limits never bind.
bool FastIlsPdjMonotone(const RoutingModel& model, const RoutingDimension* dim) {
  return !dim->IsUnary() && dim->base_dimension() == nullptr &&
         dim->vehicle_to_cumul_dependent_class(0) == -1 &&
         IsLengthFastIlsDimension(model, dim);
}

}  // namespace
