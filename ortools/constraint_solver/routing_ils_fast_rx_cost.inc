// Fragment of routing_ils.cc (textual include): [d25g] cost of one dimension
// over all used routes (FastIlsRxChainCost): global span and span / slack costs
// for the best common choice of the schedules.
namespace {

// A used route: its vehicle, its possible ends, its total transit.
struct FastIlsRxUse {
  int v = -1;
  const std::vector<FastIlsRxEnd>* ends = nullptr;
  int64_t transit = 0;
};
// Chosen schedule: every departure >= from, end `pick` of every used route.
struct FastIlsRxChoice {
  int64_t from = 0;
  std::vector<int> pick;
};

// min over the schedules of gspan * (max end - min start)
//   + sum wage[v] * (end - start) + per_transit[v] * transit.
// With a common earliest departure L, a route reaches max(e, L + d) for an end
// {e, s, d} with s >= L, at duration d. The cost falls or stays when L grows,
// except where some end is lost (L > s): L is one of the s. The latest arrival
// U is one of the max(e, L + d).
inline int64_t FastIlsRxChainCost(const FastIlsRxChain& x,
                                  const std::vector<FastIlsRxUse>& use,
                                  FastIlsRxChoice* choice = nullptr) {
  if (choice != nullptr) {
    choice->from = 0;
    choice->pick.assign(use.size(), 0);
  }
  if (use.empty() || !x.Costs()) return 0;
  const bool paid = !x.wage.empty();
  int64_t base = 0;
  bool single = true;
  for (const FastIlsRxUse& r : use) {
    if (paid) base += x.per_transit[r.v] * r.transit;
    single &= r.ends->size() == 1;
  }
  if (single) {
    int64_t from = kFastIlsRxNone, to = 0;
    for (const FastIlsRxUse& r : use) from = std::min(from, (*r.ends)[0].s);
    for (const FastIlsRxUse& r : use) {
      const FastIlsRxEnd& z = (*r.ends)[0];
      to = std::max(to, std::max(z.e, from + z.d));
      if (paid) base += x.wage[r.v] * z.d;
    }
    if (choice != nullptr) choice->from = from;
    return base + x.gspan * (to - from);
  }
  const auto pick = [&](const FastIlsRxUse& r, int64_t from, int64_t to) {
    int best = -1;
    for (int i = 0; i < static_cast<int>(r.ends->size()); ++i) {
      const FastIlsRxEnd& z = (*r.ends)[i];
      if (z.s < from || std::max(z.e, from + z.d) > to) continue;
      if (best < 0 || z.d < (*r.ends)[best].d) best = i;
    }
    return best;
  };
  const auto total = [&](int64_t from, int64_t to) {
    int64_t sum = base + x.gspan * (to - from);
    for (const FastIlsRxUse& r : use) {
      const int i = pick(r, from, to);
      if (i < 0) return kFastIlsRxNone;
      if (paid) sum += x.wage[r.v] * (*r.ends)[i].d;
    }
    return sum;
  };
  int64_t best = kFastIlsRxNone, best_from = 0, best_to = 0;
  const auto keep = [&](int64_t from, int64_t to) {
    const int64_t cost = total(from, to);
    if (cost < best) best = cost, best_from = from, best_to = to;
  };
  if (x.gspan == 0) {  // independent routes
    keep(-kFastIlsRxInf, kFastIlsRxInf);
  } else {
    for (const FastIlsRxUse& a : use) {
      for (const FastIlsRxEnd& za : *a.ends) {
        const int64_t from = za.s;
        int64_t least = -kFastIlsRxInf;  // smallest latest arrival
        for (const FastIlsRxUse& r : use) {
          int64_t e = kFastIlsRxNone;
          for (const FastIlsRxEnd& z : *r.ends) {
            if (z.s >= from) e = std::min(e, std::max(z.e, from + z.d));
          }
          least = std::max(least, e);
        }
        if (least >= kFastIlsRxNone) continue;
        keep(from, least);
        if (!paid) continue;
        for (const FastIlsRxUse& r : use) {  // later arrivals, shorter routes
          for (const FastIlsRxEnd& z : *r.ends) {
            const int64_t to = std::max(z.e, from + z.d);
            if (z.s >= from && to > least) keep(from, to);
          }
        }
      }
    }
  }
  if (choice != nullptr) {
    choice->from = best_from;
    for (size_t i = 0; i < use.size(); ++i) {
      choice->pick[i] = std::max(0, pick(use[i], best_from, best_to));
    }
  }
  return best;
}

}  // namespace
