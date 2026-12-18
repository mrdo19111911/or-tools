// Fragment of routing_ils.cc (textual include): [dot13] route duration
// limits (SetSpanUpperBoundForVehicle on the time dimension), data part
// (no RoutingModel; also used by ort_cpp/bench).
namespace {

// Completes the route duration limits of `d` (called by FinalizeFastIlsData
// once the time costs, breaks and windows are final): sub[v] is the span
// upper bound of vehicle v (kFastIlsInfinity: none), sdep[v] its latest
// departure (start cumul max). A route of v is feasible iff its SHORTEST
// duration (arrival at the end - departure, the departure as late as
// possible to cut the waiting) is <= sub[v]. [dot18] With breaks: exact
// check by FastIlsBrkLate (not with an interbreak rule: the data is then
// invalid). [dot17] Multi-interval windows: GapSpan. [dot17] Lateness costs:
// the cheapest departure meeting the limit (TimeCostOf).
void FastIlsFinalizeSub(FastIlsData* d) {
  // [dot17] Gaps + lateness costs: refused (model side with its reason,
  // IsTimeFastIlsDimension; CP's own schedule cost is not exact there).
  if (d->has_mtw) {
    for (const int64_t x : d->late) d->valid &= x == 0;
  }
  if (!d->has_tw) d->has_sub = false;
  if (d->has_sub) {
    d->sub.resize(d->num_vehicles, kFastIlsInfinity);
    d->sdep.resize(d->num_vehicles, kFastIlsInfinity);
    bool any = false;
    for (int v = 0; v < d->num_vehicles; ++v) {
      if (d->sub[v] < 0) d->valid = false;
      if (d->sub[v] >= kFastIlsInfinity) d->sub[v] = kFastIlsInfinity;
      any |= d->sub[v] < kFastIlsInfinity;
    }
    d->has_sub = any;
  }
  if (!d->has_sub) {
    d->sub.clear();
    d->sdep.clear();
    return;
  }
  // [dot17] Lateness: TimeCostOf picks the cheapest departure meeting the
  // limit (the limit is a lower bound on the departure).
  for (const FastIlsBreaks& br : d->brk) d->valid &= br.xlim < 0;  // [dot18]
  // [dot17] Gaps + time cost + span limit: refused (model side, with its
  // reason: FastIlsSpanUbSupported).
  d->valid &= !(d->has_mtw && d->has_tcost);
}

// [dot18] Lateness costs with breaks (FastIlsBrkLate): not with an
// interbreak rule (its breaks are a relaxation) nor with more than
// kFastIlsBrkLateMax breaks (the enumeration of the placements grows as
// visits^breaks). Called by FinalizeFastIlsData once the breaks are final.
void FastIlsFinalizeBrkLate(FastIlsData* d) {
  if (!d->has_brk || !d->has_tcost) return;
  bool any = false;
  for (const int64_t x : d->late) any |= x > 0;
  if (!any) return;
  for (const FastIlsBreaks& br : d->brk) {
    d->valid &= br.xlim < 0 && br.nb <= kFastIlsBrkLateMax;
  }
}

// Same duration limit and latest departure for vehicles v and w.
bool FastIlsSameSub(const FastIlsData& d, int v, int w) {
  return !d.has_sub || (d.sub[v] == d.sub[w] && d.sdep[v] == d.sdep[w]);
}

}  // namespace
