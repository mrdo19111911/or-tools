// Fragment of routing_ils.cc (textual include): fast-path vehicle classes,
// pairs, policies, visit types.
namespace {

// [patch] Upper bound on the number of vehicle classes of the fast path:
// number of distinct (cost class, fixed cost, dimension data, allowed visits)
// over the vehicles. [patch md] The groups (cost, length, time matrices) of
// the vehicles are part of the signature.
int FastIlsVehicleClassBound(const RoutingModel& model,
                             const std::vector<int>& cost_group,
                             const std::vector<int>& len_group,
                             const std::vector<int>& time_group) {
  const int num_vehicles = model.vehicles();
  const int64_t size = model.Size();
  std::vector<std::vector<int64_t>> signatures;
  for (int v = 0; v < num_vehicles; ++v) {
    std::vector<int64_t> s = {model.GetCostClassIndexOfVehicle(v).value(),
                              model.GetFixedCostOfVehicle(v), cost_group[v],
                              len_group[v], time_group[v]};
    for (const RoutingDimension* dim : model.GetDimensions()) {
      s.push_back(dim->vehicle_capacities()[v]);
      s.push_back(dim->GetSpanUpperBoundForVehicle(v));
      s.push_back(dim->CumulVar(model.Start(v))->Min());
      s.push_back(dim->CumulVar(model.Start(v))->Max());
      s.push_back(dim->CumulVar(model.End(v))->Min());
      s.push_back(dim->CumulVar(model.End(v))->Max());
      s.push_back(dim->GetSpanCostCoefficientForVehicle(v));  // [patch soft]
      s.push_back(dim->GetSlackCostCoefficientForVehicle(v));  // [dot19]
      s.push_back(dim->SlackVar(model.Start(v))->Max());
      if (dim->HasSoftSpanUpperBounds()) {
        s.push_back(dim->GetSoftSpanUpperBoundForVehicle(v).bound);
        s.push_back(dim->GetSoftSpanUpperBoundForVehicle(v).cost);
      }
      for (const int64_t i : {model.Start(v), model.End(v)}) {
        s.push_back(dim->GetCumulVarSoftUpperBound(i));
        s.push_back(dim->GetCumulVarSoftUpperBoundCoefficient(i));
        s.push_back(dim->GetCumulVarSoftLowerBound(i));
        s.push_back(dim->GetCumulVarSoftLowerBoundCoefficient(i));
      }
      if (dim->HasBreakConstraints()) {  // [patch brk]
        s.push_back(dim->GetPreTravelEvaluatorOfVehicle(v));
        for (const IntervalVar* iv : dim->GetBreakIntervalsOfVehicle(v)) {
          s.push_back(iv->StartMin());
          s.push_back(iv->StartMax());
          s.push_back(iv->DurationMin());
        }
      }
    }
    for (int64_t i = 0; i < size; ++i) {
      if (!model.IsStart(i) && !FastIlsInactive(model, i)) {
        s.push_back(FastIlsVehicleAllowed(model, v, i));
      }
    }
    if (std::find(signatures.begin(), signatures.end(), s) ==
        signatures.end()) {
      signatures.push_back(std::move(s));
      if (static_cast<int>(signatures.size()) > kFastIlsMaxMaskClasses) break;
    }
  }
  return signatures.size();
}

// [patch pd] Pickup & delivery pairs handled by the fast path: one pickup
// and one delivery alternative per pair, each index in at most one pair,
// never forced inactive, policy PICKUP_AND_DELIVERY_NO_ORDER for every
// vehicle. Sets (*sibling)[i] (size Size()) to the other index of the pair of
// i, -1 if none.
// [patch pdo] Optional pairs: p and / or d may be in a single-index
// disjunction with a penalty (checked by FastIlsIsApplicable). Semantics
// (routing.cc, routing_filters.cc): the CP model only gets the path
// precedence p -> d (MakePathPrecedenceConstraint: d may not come before p on
// a path, an inactive node is unconstrained), but PickupDeliveryFilter (the
// local search filter of every pair model) rejects a path holding an
// "assigned" pair (both nodes on a path or inactive, i.e. next == self) that
// is not opened by p and closed by d on that path, i.e. it rejects a pair
// with one node served and the other inactive; models usually also add
// VehicleVar(p) == VehicleVar(d) (vehicle -1 when inactive), which forces the
// same. So a pair is either served on one route, p before d, or left out
// with both disjunction penalties paid (X + Y, each disjunction is costed on
// its own). If either node is mandatory (no disjunction, or a negative
// penalty) the pair is mandatory (FinalizeFastIlsData). A pair without a
// vehicle allowed for both is accepted only when it is optional (always left
// out). Rejected (why set): alternatives, forced-inactive nodes.
// [patch lifo] Policies LIFO / FIFO (per vehicle, possibly mixed with
// NO_ORDER and with each other) are supported. Semantics: the CP model gets
// MakePathPrecedenceConstraint(nexts, precedences, lifo starts, fifo starts)
// (routing.cc CloseModel; PathTransitPrecedenceConstraint in
// graph_constraints.cc: along a path every pickup is pushed on a stack (LIFO)
// / queue (FIFO), every delivery must match its top / front, then it is
// popped), and PickupDeliveryFilter::AcceptPathOrdered (routing_filters.cc)
// does the same with the pairs both of whose nodes are assigned, requiring an
// empty stack / queue at the end. Visits outside pairs are free. Since the
// fast path serves a pair whole on one route (or leaves it out whole), a
// route is accepted by both iff its pairs are nested (LIFO) / never nested
// (FIFO), see FastSisrSearch::InsertPair.
bool FastIlsPairsSupported(const RoutingModel& model,
                           std::vector<int64_t>* sibling,
                           const char** why = nullptr) {
  const char* unused = nullptr;
  if (why == nullptr) why = &unused;
  const int64_t size = model.Size();
  sibling->assign(size, -1);
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  if (pairs.empty()) return true;
  for (int v = 0; v < model.vehicles(); ++v) {
    const RoutingModel::PickupAndDeliveryPolicy policy =
        model.GetPickupAndDeliveryPolicyOfVehicle(v);
    if (policy != RoutingModel::PICKUP_AND_DELIVERY_NO_ORDER &&
        policy != RoutingModel::PICKUP_AND_DELIVERY_LIFO &&
        policy != RoutingModel::PICKUP_AND_DELIVERY_FIFO) {
      *why = "unknown pickup and delivery policy";
      return false;
    }
  }
  for (const auto& pair : pairs) {
    if (pair.pickup_alternatives.size() != 1 ||
        pair.delivery_alternatives.size() != 1) {
      // [dot20 pdalt] routing_ils_fast_pdalt_model.inc
      if (!FastIlsPaPairOk(model, pair, sibling, why)) return false;
      continue;
    }
    const int64_t p = pair.pickup_alternatives[0];
    const int64_t d = pair.delivery_alternatives[0];
    *why = "unsupported pair indices";
    if (p == d || p < 0 || d < 0 || p >= size || d >= size) return false;
    if (model.IsStart(p) || model.IsStart(d)) return false;
    if ((*sibling)[p] >= 0 || (*sibling)[d] >= 0) return false;
    (*sibling)[p] = d;
    (*sibling)[d] = p;
    for (const int64_t i : {p, d}) {
      if (FastIlsInactive(model, i)) {
        *why = "pair with a forced-inactive index";
        return false;
      }
    }
    bool some_vehicle = false;
    for (int v = 0; v < model.vehicles() && !some_vehicle; ++v) {
      some_vehicle =
          FastIlsVehicleAllowed(model, v, p) && FastIlsVehicleAllowed(model, v, d);
    }
    // [patch pdo] An optional pair without vehicle is always left out.
    if (!some_vehicle &&
        (FastIlsPenalty(model, p) < 0 || FastIlsPenalty(model, d) < 0)) {
      *why = "mandatory pair without a vehicle allowed for both indices";
      return false;
    }
  }
  *why = nullptr;
  return true;
}

// [patch inc] Visit types with incompatibilities only (no requirement). The
// semantics, from TypeIncompatibilityChecker (CP constraint
// TypeRegulationsConstraint, check_hard_incompatibilities = true) and
// TypeRegulationsFilter (routing.cc, routing_filters.cc):
// - hard (a, b): a visit of type a and one of type b whose policies are not
//   ADDED_TYPE_REMOVED_FROM_VEHICLE never share a route (positions and the
//   policies TYPE_ADDED_TO_VEHICLE, TYPE_SIMULTANEOUSLY_ADDED_AND_REMOVED,
//   TYPE_ON_VEHICLE_UP_TO_VISIT do not matter: the checker sees the earlier
//   one as added, or the UP_TO_VISIT one anywhere on the route; the filter
//   counts all of them); ADDED_TYPE_REMOVED_FROM_VEHICLE visits are ignored
//   by both. hard (a, a) is rejected: the filter refuses even one visit of
//   type a, the checker only two of them.
// - temporal (a, b): a visit of type a may not be visited while type b is
//   "on the vehicle" (added and not removed yet, or an UP_TO_VISIT visit of
//   b later on the route). When every visit of the types having temporal
//   incompatibilities is TYPE_ADDED_TO_VEHICLE, nothing is ever removed, so
//   b is on the vehicle from its visit to the end of the route: (a, b) then
//   forbids a and b on one route (the later one fails), exactly as hard, and
//   (a, a) forbids a second visit of type a on a route. Other policies are
//   rejected for those types.
// - visits without type (-1) or whose type has no incompatibility: free.
// Rejected: type requirements, starts of routes with a type that has
// incompatibilities, more than 64 such types, a pickup and delivery pair
// whose visits are incompatible. On success bit / bad are filled per index
// (empty when there are no regulations, all 0 when nothing applies).
bool FastIlsTypeMasks(const RoutingModel& model,
                      const std::vector<int64_t>& sibling,
                      std::vector<uint64_t>* bit, std::vector<uint64_t>* bad,
                      const char** why) {
  bit->clear();
  bad->clear();
  if (!model.HasTypeRegulations()) return true;
  if (model.HasSameVehicleTypeRequirements() ||
      model.HasTemporalTypeRequirements()) {
    *why = "type requirements";
    return false;
  }
  const int num_types = model.GetNumberOfVisitTypes();
  std::vector<int> type_bit(std::max(num_types, 0), -1);
  std::vector<char> temporal(std::max(num_types, 0), 0);
  int num_bits = 0;
  for (int t = 0; t < num_types; ++t) {
    const auto& hard = model.GetHardTypeIncompatibilitiesOfType(t);
    const auto& temp = model.GetTemporalTypeIncompatibilitiesOfType(t);
    if (hard.contains(t)) {
      *why = "hard incompatibility of a type with itself";
      return false;
    }
    temporal[t] = !temp.empty();
    if (hard.empty() && temp.empty()) continue;
    if (num_bits >= 64) {
      *why = "more than 64 incompatible types";
      return false;
    }
    type_bit[t] = num_bits++;
  }
  std::vector<uint64_t> type_bad(std::max(num_types, 0), 0);
  for (int t = 0; t < num_types; ++t) {
    if (type_bit[t] < 0) continue;
    for (const int u : model.GetHardTypeIncompatibilitiesOfType(t)) {
      if (u >= 0 && u < num_types && type_bit[u] >= 0) {
        type_bad[t] |= uint64_t{1} << type_bit[u];
      }
    }
    for (const int u : model.GetTemporalTypeIncompatibilitiesOfType(t)) {
      if (u >= 0 && u < num_types && type_bit[u] >= 0) {
        type_bad[t] |= uint64_t{1} << type_bit[u];
      }
    }
  }
  const int64_t size = model.Size();
  bit->assign(size, 0);
  bad->assign(size, 0);
  for (int64_t i = 0; i < size; ++i) {
    const int t = model.GetVisitType(i);
    if (t < 0 || t >= num_types || type_bit[t] < 0) continue;
    const RoutingModel::VisitTypePolicy policy = model.GetVisitTypePolicy(i);
    if (temporal[t] && policy != RoutingModel::TYPE_ADDED_TO_VEHICLE) {
      *why = "temporal incompatibility with a policy other than "
             "TYPE_ADDED_TO_VEHICLE";
      return false;
    }
    if (policy == RoutingModel::ADDED_TYPE_REMOVED_FROM_VEHICLE) continue;
    if (model.IsStart(i)) {
      *why = "start of a route with an incompatible type";
      return false;
    }
    (*bit)[i] = uint64_t{1} << type_bit[t];
    (*bad)[i] = type_bad[t];
  }
  for (int64_t i = 0; i < size; ++i) {
    if (sibling[i] >= 0 && ((*bad)[i] & (*bit)[sibling[i]]) != 0) {
      *why = "incompatible pickup and delivery";
      return false;
    }
  }
  return true;
}

}  // namespace
