// Fragment of routing_ils.cc (textual include): ORT_ILS_FAST_CHECK diagnostic
// of RunFastIls: one route (visits, cost, [patch soft] time cost).
namespace {

// [patch soft] Independent time cost of the route path of vehicle v.
void FastIlsCheckTimeCost(const RoutingModel& model,
                          const FastIlsDimensions& dims, int v,
                          const std::vector<int64_t>& path,
                          FastIlsCheckTotals& x) {
  int& problems = x.problems;
  int64_t& cost = x.cost;
  int64_t& tc_total = x.tc_total;
  int& tc_breakpoint_misses = x.tc_breakpoint_misses;
  int64_t& tc_breakpoint_gap = x.tc_breakpoint_gap;
  // [patch soft] Independent time cost: the model's span cost
  // coefficient x (end - start) plus soft upper bound costs, minimized
  // over the departure by trying every breakpoint of the (convex,
  // piecewise linear) cost: start min, open_k - P_k, soft_k - P_k,
  // close_k - P_k, end max - P_end (earliest schedule from each, with
  // the model's transits and cumul ranges). The arc costs above hold
  // wage x transit (OR-Tools puts the span coefficient x transit in
  // the arc costs), so the waiting part is added.
  const RoutingDimension* td = dims.time;
  const int64_t wage = td->GetSpanCostCoefficientForVehicle(v);
  const int64_t cap = td->vehicle_capacities()[v];
  std::vector<int64_t> tr;
  int64_t q = model.Start(v);
  for (const int64_t i : path) {
    tr.push_back(td->GetTransitValue(q, i, v));
    q = i;
  }
  int64_t tc19 = 0;  // [dot19] CP's route scheduling LP
  if (FastIlsCheckTime19(model, td, v, path, &tc19, problems)) {
    tc_total += tc19;
    cost = CapAdd(cost, tc19);
    return;
  }
  // (vehicle_break_intervals_ is only sized once breaks are set.)
  if (td->HasBreakConstraints() &&
      !td->GetBreakIntervalsOfVehicle(v).empty()) {
    // [dot12] Breaks (span cost only): wage x shortest duration.
    // [dot18] With soft upper bounds: wage x duration + lateness.
    std::vector<int64_t> full = {model.Start(v)};
    full.insert(full.end(), path.begin(), path.end());
    bool soft = false;
    for (const int64_t i : full) soft |= td->HasCumulVarSoftUpperBound(i);
    const int64_t span =
        soft ? FastIlsCheckBrkCost(model, td, v, full, wage, problems)
             : FastIlsCheckBrkSpan(model, td, v, full, problems);
    int64_t transit = 0;
    for (const int64_t t : tr) transit += t;
    if (span < 0) {
      ++problems;
      fprintf(stderr, "fastils check: vehicle %d no break schedule\n", v);
    } else {
      const int64_t tc = soft ? span : wage * span;
      tc_total += tc;
      cost = CapAdd(cost, tc - wage * transit);
    }
    return;
  }
  // [dot17] Span upper bound: a departure whose duration exceeds it is
  // infeasible; then end - ub (same end, waiting cut) is tried too.
  const int64_t ub = td->GetSpanUpperBoundForVehicle(v);
  int64_t last_end = 0;
  auto eval = [&](int64_t s0, int64_t* out) -> bool {
    int64_t t = s0;
    int64_t late = 0;
    for (size_t k = 0; k + 1 < path.size(); ++k) {
      const IntVar* cumul = td->CumulVar(path[k]);
      t = FastIlsCheckUp(cumul, std::max(t + tr[k], cumul->Min()));  // [dot17]
      if (t > cumul->Max() || t > cap) return false;
      if (td->HasCumulVarSoftUpperBound(path[k])) {
        late += td->GetCumulVarSoftUpperBoundCoefficient(path[k]) *
                std::max<int64_t>(
                    0, t - td->GetCumulVarSoftUpperBound(path[k]));
      }
    }
    t += tr.back();
    if (t > std::min(cap, td->CumulVar(model.End(v))->Max())) {
      return false;
    }
    t = std::max(t, td->CumulVar(model.End(v))->Min());
    last_end = t;
    if (ub < cap && t - s0 > ub) return false;
    *out = wage * (t - s0) + late;
    return true;
  };
  const int64_t lo =
      std::max<int64_t>(0, td->CumulVar(model.Start(v))->Min());
  const int64_t hi = std::min(cap, td->CumulVar(model.Start(v))->Max());
  std::vector<int64_t> cands = {lo}, py_cands = {lo};
  int64_t pre = 0;
  for (size_t k = 0; k + 1 < path.size(); ++k) {
    pre += tr[k];
    const IntVar* cumul = td->CumulVar(path[k]);
    FastIlsCheckRunEnds(cumul, pre, &cands);  // [dot17] gaps
    py_cands.push_back(cumul->Min() - pre);
    if (td->HasCumulVarSoftUpperBound(path[k])) {
      cands.push_back(td->GetCumulVarSoftUpperBound(path[k]) - pre);
      py_cands.push_back(td->GetCumulVarSoftUpperBound(path[k]) - pre);
    }
  }
  cands.push_back(std::min(cap, td->CumulVar(model.End(v))->Max()) -
                  pre - tr.back());
  int64_t best_tc = -1;
  int64_t py_tc = -1;
  for (int pass = 0; pass < 2; ++pass) {
    for (const int64_t s0 : pass == 0 ? cands : py_cands) {
      int64_t x = 0;
      if (s0 < lo || s0 > hi) continue;
      last_end = -1;
      bool ok = eval(s0, &x);
      if (!ok && last_end >= 0 && ub < cap && last_end - s0 > ub) {
        const int64_t s1 = last_end - ub;  // [dot17]
        ok = s1 <= hi && eval(s1, &x);
      }
      if (!ok) continue;
      int64_t& b = pass == 0 ? best_tc : py_tc;
      if (b < 0 || x < b) b = x;
    }
  }
  int64_t transit = 0;
  for (const int64_t x : tr) transit += x;
  if (best_tc < 0) {
    ++problems;
    fprintf(stderr, "fastils check: vehicle %d no feasible departure\n",
            v);
  } else {
    tc_total += best_tc;
    cost = CapAdd(cost, best_tc - wage * transit);
    if (py_tc != best_tc) {
      ++tc_breakpoint_misses;
      tc_breakpoint_gap += py_tc - best_tc;
    }
  }
}

// Route of vehicle v in result: visits, allowed vehicles, dimensions (see
// FastIlsCheckDims), cost, [patch soft] time cost.
void FastIlsCheckRoute(const RoutingModel& model, const FastIlsData& data,
                       const FastIlsDimensions& dims,
                       const FastIlsResult& result, int v,
                       std::vector<int>& visits, FastIlsCheckTotals& x) {
  const int n = data.m + 1;
  int& problems = x.problems;
  int64_t& cost = x.cost;
  int& used = x.used;
  const std::vector<int64_t>& r = result.routes[v];
  if (r.empty()) return;
  ++used;
  int64_t prev = model.Start(v);
  std::vector<int64_t> path = r;
  path.push_back(model.End(v));
  for (const int64_t i : r) {
    ++visits[i];
    if (!FastIlsVehicleAllowed(model, v, i)) {
      ++problems;
      fprintf(stderr, "fastils check: vehicle %d not allowed for %lld\n", v,
              static_cast<long long>(i));
    }
  }
  FastIlsCheckDims(model, data, dims, v, r, path, x);
  int64_t route_cost = 0;
  for (const int64_t i : path) {
    route_cost = CapAdd(route_cost, model.GetArcCostForVehicle(prev, i, v));
    prev = i;
  }
  // Same route cost from the fast-path matrix of the cost class.
  const int64_t* dm = data.Dist(data.cost_class[v]);
  int64_t fast_cost = data.fixed[v] - (data.xc.fold.empty() ? 0 : data.xc.fold[v]);  // [d23b]
  int a = 0;
  for (const int64_t i : r) {
    fast_cost += dm[a * n + data.index_to_local[i]];
    a = data.index_to_local[i];
  }
  fast_cost += dm[a * n];
  if (fast_cost != route_cost) {
    ++problems;
    fprintf(stderr, "fastils check: vehicle %d cost %lld, fast %lld\n", v,
            static_cast<long long>(route_cost),
            static_cast<long long>(fast_cost));
  }
  cost = CapAdd(cost, route_cost);
  if (dims.time != nullptr && data.has_tcost) {
    FastIlsCheckTimeCost(model, dims, v, path, x);
  }
}

}  // namespace
