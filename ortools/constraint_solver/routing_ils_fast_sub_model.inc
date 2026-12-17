// Fragment of routing_ils.cc (textual include): [dot13] route duration
// limits on the time dimension, model checks (data: routing_ils_fast_sub.inc).
namespace {

// [dot13] Rejection with its reason (printed with ORT_ILS_FAST_WHY): false.
bool FastIlsWhy(const char* why) {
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
// shortest one). Rejected (false, reason with ORT_ILS_FAST_WHY): lateness
// costs (soft upper bounds: the cheapest schedule may be longer than ub
// allows), breaks, multi-interval visit windows, an end cumul min above the
// start (forced waiting at the end), an empty route longer than ub.
bool FastIlsSpanUbSupported(const RoutingModel& model,
                            const RoutingDimension* dim) {
  const char* why = nullptr;
  bool any = false;
  for (int v = 0; v < model.vehicles() && why == nullptr; ++v) {
    const int64_t ub = dim->GetSpanUpperBoundForVehicle(v);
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
  if (why == nullptr && dim->HasBreakConstraints()) {
    why = "span upper bound with breaks";
  }
  const int num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls && why == nullptr; ++i) {
    if (dim->HasCumulVarSoftUpperBound(i) &&
        dim->GetCumulVarSoftUpperBoundCoefficient(i) > 0) {
      why = "span upper bound with soft upper bounds (lateness)";
    }
    const IntVar* cumul = dim->CumulVar(i);
    if (!model.IsStart(i) && !model.IsEnd(i) &&
        cumul->Size() != static_cast<uint64_t>(cumul->Max() - cumul->Min() + 1)) {
      why = "span upper bound with multi-interval time windows";
    }
  }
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
// mandatory (no disjunction), not forced inactive and not in a pair; else
// rejected ("same-vehicle group with optional, inactive or paired
// indices").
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
          !model.GetDisjunctionIndices(j).empty() ||
          model.ActiveVar(j)->Max() == 0) {
        why = "same-vehicle group with optional, inactive or paired indices";
      }
    }
  }
  if (why != nullptr && std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: %s\n", why);
  }
  return why == nullptr;
}

}  // namespace
