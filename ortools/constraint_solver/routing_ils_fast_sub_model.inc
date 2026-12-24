// Fragment of routing_ils.cc (textual include): [dot13] route duration
// limits on the time dimension, model checks (data: routing_ils_fast_sub.inc).
namespace {

// [dot13] Rejection with its reason (printed with ORT_ILS_FAST_WHY): false.
bool FastIlsWhy(const char* why) {
  FastIlsLastWhy() = why != nullptr ? why : "";  // [d25a]
  if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: %s\n", why);
  }
  return false;
}

// SetSpanUpperBoundForVehicle(ub, v) on the time dimension `dim`: the CP
// model posts CumulVar(End(v)) - CumulVar(Start(v)) <= ub (span of the route,
// waiting included; the start cumul may be raised up to its max, the slack
// of the start absorbing the wait). The fast path keeps a route iff its
// shortest duration (departure as late as possible) is <= ub, which is exact
// when the cost does not depend on the schedule, or depends on it only
// through the span cost (wage x duration: the cheapest schedule is then a
// shortest one); [dot17] with lateness costs the cheapest departure meeting
// ub (TimeCostOf), with gaps GapScan (not with span costs), [dot18] with
// breaks FastIlsBrkDp. Rejected (false, reason with ORT_ILS_FAST_WHY): a
// break distance rule, an end cumul min above the start (forced
// waiting at the end), an empty route longer than ub.
int64_t FastIlsUcSpanUb(const RoutingModel& model, const RoutingDimension* dim,
                        int v);  // [d25c] routing_ils_fast_uc_twin.inc
bool FastIlsSpanUbSupported(const RoutingModel& model,
                            const RoutingDimension* dim) {
  const char* why = nullptr;
  bool any = false;
  for (int v = 0; v < model.vehicles() && why == nullptr; ++v) {
    const int64_t ub = FastIlsUcSpanUb(model, dim, v);  // [d25c]
    if (ub >= dim->vehicle_capacities()[v]) continue;
    any = true;
    const IntVar* start_cumul = dim->CumulVar(model.Start(v));
    if (ub < 0) {
      why = "negative span upper bound";
    } else if (dim->CumulVar(model.End(v))->Min() >
               std::max<int64_t>(0, start_cumul->Min())) {
      why = "span upper bound with an end cumul min above the start";
    } else if (dim->GetTransitValue(model.Start(v), model.End(v), v) > ub) {
      why = "span upper bound below the empty route";
    }
  }
  if (!any) return true;
  // [dot18] Breaks: exact check (FastIlsBrkDp), not with an interbreak
  // rule (its breaks are a relaxation). (The rules are only sized once
  // breaks are set.)
  for (int v = 0; v < model.vehicles() && why == nullptr &&
                  dim->HasBreakConstraints();
       ++v) {
    if (!dim->GetBreakDistanceDurationOfVehicle(v).empty()) {
      why = "span upper bound with a break distance rule";
    }
  }
  // [dot17] Gaps + span cost (wage) + span limit: the restore check found
  // fast costs below CP's objective (t17 T7a): refused.
  bool wage = false;
  for (int v = 0; v < model.vehicles(); ++v) {
    wage |= dim->GetSpanCostCoefficientForVehicle(v) > 0;
  }
  const int num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls && why == nullptr && wage; ++i) {
    const IntVar* cumul = dim->CumulVar(i);
    if (!model.IsStart(i) && !model.IsEnd(i) &&
        cumul->Size() != static_cast<uint64_t>(cumul->Max() - cumul->Min() + 1)) {
      why = "span upper bound with multi-interval time windows and span costs";
    }
  }
  if (why != nullptr) FastIlsNote(why);  // [d25a]
  if (why != nullptr && std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: %s\n", why);
  }
  return why == nullptr;
}

// [dot13] Same-vehicle groups ([dot14] locks: routing_ils_fast_locks.inc).
// Same-vehicle groups (VehicleVar(a) == VehicleVar(b) found
// by the model inspection, GetSameVehicleIndicesOfIndex) other than the two
// indices of a pickup & delivery pair are kept on one route by the fast path
// (FastIlsBuildGroups, routing_ils_fast_group.inc) when their members are
// not forced inactive and not in a pair; else rejected ("same-vehicle group
// with inactive or paired indices"). [dot17] Optional members: the group is
// served or left out whole (VehicleVar -1 when inactive), see GroupPenalty.
bool FastIlsLocksAndGroupsOk(const RoutingModel& model,
                             const std::vector<int64_t>& sibling) {
  const char* why = nullptr;  // [dot14] locks: FastIlsLocksOk
  for (int64_t i = 0; i < model.Size() && why == nullptr; ++i) {
    if (model.IsStart(i)) continue;
    const auto& same = model.GetSameVehicleIndicesOfIndex(i);
    if (same.size() <= 1) continue;
    const int64_t sib = sibling[i];
    if (same.size() == 2 && sib >= 0 &&
        ((same[0] == i && same[1] == sib) || (same[1] == i && same[0] == sib))) {
      continue;  // the pair itself
    }
    for (const int j : same) {
      if (j < 0 || j >= model.Size() || model.IsStart(j) || sibling[j] >= 0 ||
          model.ActiveVar(j)->Max() == 0) {
        why = "same-vehicle group with inactive or paired indices";
      }
    }
  }
  if (why != nullptr) FastIlsNote(why);  // [d25a] group
  if (why != nullptr && std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: %s\n", why);
  }
  return why == nullptr;
}

}  // namespace
