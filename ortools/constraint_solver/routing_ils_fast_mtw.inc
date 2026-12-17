// Fragment of routing_ils.cc (textual include): [dot12] time windows of the
// fast path, with several intervals (CumulVar()->RemoveInterval / SetValues).
namespace {

// open / close of every visit (cumul range, close capped by the smallest
// vehicle capacity) and, for the visits whose cumul domain has gaps, its
// intervals within [open, close] (FastIlsData::has_mtw, ivb, iv).
// Correctness of the fast path (FastIlsData::Up / Down): starts are pushed
// up to the next interval (forward, waiting allowed), latest starts down to
// the previous one (backward); Up is non-decreasing, so the starts at a
// position from which the rest of a route is feasible are exactly the
// window times <= the latest start L, and as L is a window time,
// Up(t) <= L iff t <= L: an insertion is feasible iff E <= L as before.
void FastIlsBuildWindows(const RoutingDimension* dim, int64_t cap_min,
                         FastIlsData* d) {
  const int n = d->m + 1;
  d->open.assign(n, 0);
  d->close.assign(n, 0);
  d->ivb.assign(n + 1, 0);
  d->iv.clear();
  for (int a = 1; a < n; ++a) {
    const IntVar* cumul = dim->CumulVar(d->local_to_index[a]);
    d->open[a] = cumul->Min();
    d->close[a] = std::min(cumul->Max(), cap_min);
    d->ivb[a] = d->iv.size();
    if (cumul->Size() ==
        static_cast<uint64_t>(cumul->Max() - cumul->Min() + 1)) {
      continue;
    }
    // Runs of consecutive values of the domain (increasing order).
    std::unique_ptr<IntVarIterator> it(cumul->MakeDomainIterator(false));
    const size_t first = d->iv.size();
    for (it->Init(); it->Ok(); it->Next()) {
      const int64_t x = it->Value();
      if (x > d->close[a]) break;
      if (d->iv.size() > first && d->iv.back().second + 1 == x) {
        d->iv.back().second = x;
      } else {
        d->iv.push_back({x, x});
      }
    }
    if (d->iv.size() - first <= 1) d->iv.resize(first);  // no gap left
  }
  d->ivb[0] = 0;
  d->ivb[n] = d->iv.size();
  d->has_mtw = !d->iv.empty();
  if (!d->has_mtw) d->ivb.clear();
}

}  // namespace
