// Fragment of routing_ils.cc (textual include): [d25j] cheapest schedule of
// given routes on the dimensions with extra time costs (FastIlsScheduleTimes).
//
// CP has no exact schedule for some of them: StoreDimensionCumulOptimizers
// counts span costs and soft bounds but neither slack costs nor slack maxima,
// so e.g. a slack cost with soft lower bounds gets no route LP and only the
// greedy finalizer (one cost variable after the other): less waiting and less
// earliness pull in opposite directions, and the objective of the restored
// routes is above their cost in the fast path (V20_wait40_cost_early). The
// restores fix the cumuls below first. Computed from the model, not from the
// data of the search, so CP still checks the cost of the search.
namespace {

// One route: position 0 is the start, the last one the end.
struct FastIlsSchedRoute {
  struct Pos {
    int64_t lo = 0, hi = 0;          // cumul range
    int64_t tt = 0;                  // transit from the previous position
    int64_t wmax = 0;                // largest waiting after it
    int64_t elo = 0, early = 0;      // early x max(0, elo - t)
    int64_t soft = 0, late = 0;      // late x max(0, t - soft)
  };
  std::vector<Pos> at;
  int64_t wait = 0;                  // cost of a unit of waiting
  int64_t over = 0, over_from = 0;   // over x max(0, end - start - over_from)
  int64_t span_max = 0;              // largest end - start
};

// Without overtime nor span limit: the dynamic program of TimeCostDp, F_k(t)
// convex, then back from the end: the best t_k given t_{k+1} is the point of
// [t_{k+1} - transit - wmax, t_{k+1} - transit] closest to the minima of F_k.
bool FastIlsSchedDp(const FastIlsSchedRoute& r, std::vector<int64_t>* t) {
  const int len = r.at.size();
  FastIlsSlope f;
  f.Reset();
  std::vector<std::pair<int64_t, int64_t>> best(len);
  for (int k = 0; k < len; ++k) {
    const FastIlsSchedRoute::Pos& p = r.at[k];
    if (k > 0) f.Shift(p.tt, r.at[k - 1].wmax, kFastIlsInfinity);
    f.ClampLo(p.lo);
    f.ClampHi(p.hi);
    if (p.early > 0) f.AddEarly(p.elo, p.early);
    if (p.late > 0) f.AddLate(p.soft, p.late);
    if (k == 0 && r.wait > 0) f.AddLinear(-r.wait);
    if (k + 1 == len && r.wait > 0) f.AddLinear(r.wait);
    if (f.Bad()) return false;
    best[k] = {f.ArgLo(), f.ArgHi()};
  }
  t->resize(len);
  (*t)[len - 1] = best[len - 1].first;
  for (int k = len - 2; k >= 0; --k) {
    const int64_t hi = (*t)[k + 1] - r.at[k + 1].tt;
    const int64_t lo = r.at[k].wmax >= kFastIlsInfinity ? r.at[k].lo
                                                        : hi - r.at[k].wmax;
    (*t)[k] = std::min(hi, std::max(lo, best[k].first));
  }
  return true;
}

// With overtime or a span limit, no cost decreasing in a time after the start:
// the earliest schedule from a start x is the cheapest one (see TimeCost19),
// its cost is piecewise linear in x: every kink is tried.
bool FastIlsSchedStart(const FastIlsSchedRoute& r, std::vector<int64_t>* t) {
  const int len = r.at.size();
  // Earliest starts from which the waiting limits can be met.
  std::vector<int64_t> lo(len);
  for (int k = len - 1; k >= 0; --k) {
    lo[k] = r.at[k].lo;
    if (k + 1 < len && r.at[k].wmax < kFastIlsInfinity) {
      lo[k] = std::max(lo[k], lo[k + 1] - r.at[k + 1].tt - r.at[k].wmax);
    }
  }
  int64_t p = 0, m = std::numeric_limits<int64_t>::min() / 2, hi = r.at[0].hi;
  std::vector<int64_t> tries = {lo[0], r.at[0].elo, r.at[0].soft};
  for (int k = 1; k < len; ++k) {
    p += r.at[k].tt;
    m = std::max(m, lo[k] - p);
    hi = std::min(hi, r.at[k].hi - p);
    tries.push_back(m);
    if (r.at[k].late > 0) tries.push_back(r.at[k].soft - p);
  }
  int64_t from = lo[0];
  if (r.span_max < kFastIlsInfinity) from = std::max(from, m + p - r.span_max);
  if (r.over > 0) tries.push_back(m + p - r.over_from);
  tries.push_back(from);
  tries.push_back(hi);
  if (from > hi) return false;
  for (int64_t& x : tries) x = std::min(std::max(x, from), hi);
  std::sort(tries.begin(), tries.end());
  tries.erase(std::unique(tries.begin(), tries.end()), tries.end());
  int64_t best = std::numeric_limits<int64_t>::max();
  std::vector<int64_t> cur(len);
  for (const int64_t x : tries) {
    bool ok = true;
    int64_t cost = r.at[0].early * std::max<int64_t>(0, r.at[0].elo - x);
    for (int k = 0; k < len; ++k) {
      cur[k] = k == 0 ? x : std::max(lo[k], cur[k - 1] + r.at[k].tt);
      ok &= cur[k] <= r.at[k].hi;
      cost += r.at[k].late * std::max<int64_t>(0, cur[k] - r.at[k].soft);
    }
    const int64_t span = cur[len - 1] - x;
    cost += r.wait * (span - p) + r.over * std::max<int64_t>(0, span - r.over_from);
    if (!ok || span > r.span_max || cost >= best) continue;
    best = cost;
    *t = cur;
  }
  return best < std::numeric_limits<int64_t>::max();
}

// True if `dim` has such costs, or time costs with waiting limits, and its
// routes are independent, with fixed transits, one range per cumul and no other
// rule on the cumuls. Limits without any cost (e.g. a capacity dimension, slack
// 0) have nothing to optimize: left to CP as before.
bool FastIlsSchedTakes(const RoutingModel& model, const RoutingDimension* dim,
                       int64_t cap_max) {
  if (dim->HasBreakConstraints() || !dim->GetNodePrecedences().empty() ||
      dim->HasPickupToDeliveryLimits() || dim->base_dimension() != nullptr ||
      dim->HasQuadraticCostSoftSpanUpperBounds() ||
      !model.GetDimensionResourceGroupIndices(dim).empty() ||
      (model.vehicles() > 1 && dim->global_span_cost_coefficient() != 0)) {
    return false;
  }
  bool any = FastIlsGspan1(model, dim) > 0 || dim->HasSoftSpanUpperBounds();
  bool cost = false, limit = false;
  for (int v = 0; v < model.vehicles(); ++v) {
    if (FastIlsTdtCb(model, dim, v) != nullptr) return false;
    any |= dim->GetSlackCostCoefficientForVehicle(v) > 0;
    cost |= dim->GetSpanCostCoefficientForVehicle(v) > 0;
    any |= dim->HasCumulVarSoftUpperBound(model.Start(v));
    any |= dim->HasCumulVarSoftUpperBound(model.End(v));
  }
  const int64_t num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls; ++i) {
    if (dim->HasCumulVarPiecewiseLinearCost(i)) return false;
    const IntVar* const c = dim->CumulVar(i);
    if (c->Size() != static_cast<uint64_t>(c->Max() - c->Min() + 1)) return false;
    any |= dim->HasCumulVarSoftLowerBound(i);
    cost |= dim->HasCumulVarSoftUpperBound(i);
    if (i < model.Size()) {
      if (dim->SlackVar(i)->Min() != 0) return false;
      limit |= dim->SlackVar(i)->Max() < cap_max;
    }
  }
  return any || (cost && limit);
}

}  // namespace

std::vector<std::pair<IntVar*, int64_t>> FastIlsScheduleTimes(
    const RoutingModel& model,
    const std::vector<std::vector<int64_t>>& routes) {
  std::vector<std::pair<IntVar*, int64_t>> out;
  if (FastIlsState(&model).rx != nullptr) return out;  // FastIlsRxTimes
  std::vector<int64_t> t;
  for (const RoutingDimension* const dim : model.GetDimensions()) {
    int64_t cap_max = 0;
    for (const int64_t c : dim->vehicle_capacities()) cap_max = std::max(cap_max, c);
    if (!FastIlsSchedTakes(model, dim, cap_max)) continue;
    for (int v = 0; v < static_cast<int>(routes.size()); ++v) {
      if (routes[v].empty()) continue;  // no cost to trade
      std::vector<int64_t> seq = {model.Start(v)};
      seq.insert(seq.end(), routes[v].begin(), routes[v].end());
      seq.push_back(model.End(v));
      const int len = seq.size();
      const int64_t cap = std::min(dim->vehicle_capacities()[v], kFastIlsInfinity);
      FastIlsSchedRoute r;
      r.at.resize(len);
      bool early = false;
      for (int k = 0; k < len; ++k) {
        const int64_t i = seq[k];
        FastIlsSchedRoute::Pos& p = r.at[k];
        p.lo = std::max<int64_t>(0, dim->CumulVar(i)->Min());
        p.hi = std::min(dim->CumulVar(i)->Max(), cap);
        if (k > 0) p.tt = dim->GetTransitValue(seq[k - 1], i, v);
        p.wmax = kFastIlsInfinity;
        if (k + 1 < len && dim->SlackVar(i)->Max() < cap_max) {
          p.wmax = std::min(dim->SlackVar(i)->Max(), kFastIlsInfinity);
        }
        if (dim->HasCumulVarSoftLowerBound(i)) {
          p.elo = dim->GetCumulVarSoftLowerBound(i);
          p.early = dim->GetCumulVarSoftLowerBoundCoefficient(i);
          early |= k > 0 && p.early > 0;
        }
        if (dim->HasCumulVarSoftUpperBound(i)) {
          p.soft = dim->GetCumulVarSoftUpperBound(i);
          p.late = dim->GetCumulVarSoftUpperBoundCoefficient(i);
        }
      }
      r.wait = CapAdd(CapAdd(dim->GetSpanCostCoefficientForVehicle(v),
                             dim->GetSlackCostCoefficientForVehicle(v)),
                      FastIlsGspan1(model, dim));
      if (dim->HasSoftSpanUpperBounds()) {
        const BoundCost bc = dim->GetSoftSpanUpperBoundForVehicle(v);
        r.over_from = std::min(bc.bound, kFastIlsInfinity);
        r.over = bc.bound < kFastIlsInfinity ? bc.cost : 0;
      }
      r.span_max = FastIlsUcSpanUb(model, dim, v);
      if (r.span_max >= cap) r.span_max = kFastIlsInfinity;
      const bool plain = r.over == 0 && r.span_max == kFastIlsInfinity;
      if (!plain && early) continue;  // refused by the fast path (dims19)
      if (!(plain ? FastIlsSchedDp(r, &t) : FastIlsSchedStart(r, &t))) return {};
      for (int k = 0; k < len; ++k) {
        out.emplace_back(dim->CumulVar(seq[k]), t[k]);
      }
    }
  }
  return out;
}
