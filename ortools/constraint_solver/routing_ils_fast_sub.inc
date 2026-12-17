// Fragment of routing_ils.cc (textual include): [dot13] route duration
// limits (SetSpanUpperBoundForVehicle on the time dimension), data part
// (no RoutingModel; also used by ort_cpp/bench).
namespace {

// Completes the route duration limits of `d` (called by FinalizeFastIlsData
// once the time costs, breaks and windows are final): sub[v] is the span
// upper bound of vehicle v (kFastIlsInfinity: none), sdep[v] its latest
// departure (start cumul max). A route of v is feasible iff its SHORTEST
// duration (arrival at the end - departure, the departure as late as
// possible to cut the waiting) is <= sub[v]. Not with multi-interval
// windows, breaks or lateness costs (the cheapest schedule of a route could
// then be longer than its shortest one): the data is then invalid.
void FastIlsFinalizeSub(FastIlsData* d) {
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
  d->valid &= !d->has_mtw && !d->has_brk;
  if (d->has_tcost) {
    for (const int64_t l : d->late) d->valid &= l == 0;
  }
}

// Same duration limit and latest departure for vehicles v and w.
bool FastIlsSameSub(const FastIlsData& d, int v, int w) {
  return !d.has_sub || (d.sub[v] == d.sub[w] && d.sdep[v] == d.sdep[w]);
}

}  // namespace
