// Fragment of routing_ils.cc (textual include): [dot19] ORT_ILS_FAST_CHECK of
// the extra time costs (early arrival, start / end soft bounds, overtime,
// waiting limits and cost). Independent of the fast path: an exhaustive
// dynamic program over every integer time (the optimum of these schedules
// is integral). (CP's route LP refuses to run once the search limit is
// reached, so it cannot serve here.) Returns false if the time dimension
// has none of these costs.
namespace {

// g[t]: cheapest cost with the current position at time lo + t (kInf: no).
// Next position: min over s in [t - d - w, t - d] (sliding window minimum).
void FastIlsCheck19Step(const std::vector<int64_t>& g, int64_t lo, int64_t d,
                        int64_t w, std::vector<int64_t>* out) {
  const int64_t inf = std::numeric_limits<int64_t>::max() / 4;
  const int64_t h = g.size();
  out->assign(h, inf);
  std::deque<int64_t> q;  // indices of increasing g
  int64_t next = 0;       // next index of g to enter the window
  for (int64_t t = 0; t < h; ++t) {
    const int64_t hi = t - d, low = w >= inf ? 0 : t - d - w;
    while (next <= hi && next < h) {
      while (!q.empty() && g[q.back()] >= g[next]) q.pop_back();
      q.push_back(next++);
    }
    while (!q.empty() && q.front() < low) q.pop_front();
    if (!q.empty() && hi >= 0) (*out)[t] = g[q.front()];
  }
  (void)lo;
}

bool FastIlsCheckTime19(const RoutingModel& model, const RoutingDimension* td,
                        int v, const std::vector<int64_t>& path,
                        int64_t* tc, int& problems) {
  int64_t cap_max = 0;
  for (const int64_t c : td->vehicle_capacities()) cap_max = std::max(cap_max, c);
  bool x19 = false, early = false;
  if (!FastIlsTime19Ok(model, td, cap_max, &x19, &early) || !x19) return false;
  *tc = 0;
  const int64_t inf = std::numeric_limits<int64_t>::max() / 4;
  const int64_t a = td->GetSpanCostCoefficientForVehicle(v) +
                    td->GetSlackCostCoefficientForVehicle(v) +
                    FastIlsGspan1(model, td);
  int64_t ob = inf, oc = 0;
  if (td->HasSoftSpanUpperBounds()) {
    const auto bc = td->GetSoftSpanUpperBoundForVehicle(v);
    if (bc.cost > 0 && bc.bound < std::numeric_limits<int64_t>::max()) {
      ob = bc.bound;
      oc = bc.cost;
    }
  }
  std::vector<int64_t> nodes = {model.Start(v)};
  nodes.insert(nodes.end(), path.begin(), path.end());
  int64_t h = 0;
  for (const int64_t i : nodes) h = std::max(h, td->CumulVar(i)->Max());
  h = std::min(h, cap_max) + 1;
  const int64_t s_lo = td->CumulVar(nodes[0])->Min();
  const int64_t s_hi = std::min(td->CumulVar(nodes[0])->Max(), h - 1);
  const int64_t starts = oc > 0 ? s_hi - s_lo + 1 : 1;
  auto node_cost = [&](int64_t i, int64_t t) {
    int64_t c = 0;
    if (td->HasCumulVarSoftLowerBound(i)) {
      c += td->GetCumulVarSoftLowerBoundCoefficient(i) *
           std::max<int64_t>(0, td->GetCumulVarSoftLowerBound(i) - t);
    }
    if (td->HasCumulVarSoftUpperBound(i)) {
      c += td->GetCumulVarSoftUpperBoundCoefficient(i) *
           std::max<int64_t>(0, t - td->GetCumulVarSoftUpperBound(i));
    }
    return c;
  };
  int64_t p = 0;
  for (size_t k = 0; k + 1 < nodes.size(); ++k) {
    p += td->GetTransitValue(nodes[k], nodes[k + 1], v);
  }
  auto slack_max = [&](int64_t i) {
    const int64_t w = td->SlackVar(i)->Max();
    return w >= cap_max ? inf : w;
  };
  // Overtime without waiting limits nor costs decreasing in a time (soft
  // lower bounds after the start): from a fixed start x the earliest
  // schedule is the cheapest, so simulate it for every integer x.
  bool simple = oc > 0;
  for (size_t k = 0; k < nodes.size(); ++k) {
    const int64_t i = nodes[k];
    // (the end of a route has no slack variable)
    if (k + 1 < nodes.size() && slack_max(i) < inf) simple = false;
    if (k > 0 && td->HasCumulVarSoftLowerBound(i) &&
        td->GetCumulVarSoftLowerBoundCoefficient(i) > 0) {
      simple = false;
    }
  }
  if (simple && starts * static_cast<int64_t>(nodes.size()) <= 4e9) {
    int64_t best = inf;
    for (int64_t x = s_lo; x <= s_hi; ++x) {
      int64_t t = x, c = node_cost(nodes[0], x);
      bool ok = true;
      for (size_t k = 1; k < nodes.size() && ok; ++k) {
        const int64_t i = nodes[k];
        t = std::max(t + td->GetTransitValue(nodes[k - 1], i, v),
                     td->CumulVar(i)->Min());
        ok = t <= td->CumulVar(i)->Max();
        c += node_cost(i, t);
      }
      if (!ok) continue;
      best = std::min(best, c + a * (t - x) + oc * std::max<int64_t>(0, t - x - ob));
    }
    if (best >= inf / 2) {
      ++problems;
      fprintf(stderr, "fastils check: vehicle %d has no schedule\n", v);
      return true;
    }
    *tc = best - a * p;
    return true;
  }
  if (h > 4000000 || starts * h * static_cast<int64_t>(nodes.size()) > 4e9) {
    fprintf(stderr, "fastils check: vehicle %d time cost not checked (horizon)\n", v);
    return false;
  }
  int64_t best = inf;
  std::vector<int64_t> g(h), g2;
  // With overtime: one pass per start time (the cost depends on both ends).
  for (int64_t x = oc > 0 ? s_lo : 0; x < (oc > 0 ? s_hi + 1 : 1); ++x) {
    for (int64_t t = 0; t < h; ++t) {
      const bool ok = oc > 0 ? t == x : (t >= s_lo && t <= s_hi);
      g[t] = ok ? node_cost(nodes[0], t) - a * t : inf;
    }
    for (size_t k = 1; k < nodes.size(); ++k) {
      const int64_t i = nodes[k], prev = nodes[k - 1];
      FastIlsCheck19Step(g, 0, td->GetTransitValue(prev, i, v), slack_max(prev),
                         &g2);
      const int64_t lo = td->CumulVar(i)->Min(), hi = td->CumulVar(i)->Max();
      for (int64_t t = 0; t < h; ++t) {
        if (g2[t] >= inf || t < lo || t > hi) {
          g2[t] = inf;
        } else {
          g2[t] += node_cost(i, t);
          if (k + 1 == nodes.size()) {
            g2[t] += a * t;
            if (oc > 0) g2[t] += oc * std::max<int64_t>(0, t - x - ob);
          }
        }
      }
      g.swap(g2);
    }
    for (int64_t t = 0; t < h; ++t) best = std::min(best, g[t]);
  }
  if (best >= inf / 2) {
    ++problems;
    fprintf(stderr, "fastils check: vehicle %d has no schedule\n", v);
    return true;
  }
  *tc = best - a * p;
  return true;
}

}  // namespace
