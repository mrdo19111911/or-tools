// Fragment of routing_ils.cc (textual include): ORT_ILS_FAST_CHECK diagnostic
// of RunFastIls.
namespace {

  // Diagnostic: recomputes the cost and the dimension totals / schedules of
  // the best routes with the model's own callbacks (vehicle-dependent
  // transits and own start/end of each vehicle), checks visits, allowed
  // vehicles and the number of routes, and [patch md] cross-checks the
  // per-class arrays of the fast path (cost, length, time) route by route.
void FastIlsCheck(const RoutingModel& model, const FastIlsData& data,
                  const FastIlsResult& result) {
  FastIlsCheckTotals x;
  int& problems = x.problems;
  int64_t& cost = x.cost;
  FastIlsDimensions dims;
  GetFastIlsDimensions(model, &dims);
  std::vector<int> visits(model.Size(), 0);
  for (int v = 0; v < data.num_vehicles; ++v) {
    FastIlsCheckRoute(model, data, dims, result, v, visits, x);
  }
  const int brk_routes =
      FastIlsCheckBreaks(model, data, dims, result, problems);
  const int bd_routes = FastIlsCheckBd(model, dims, result, problems);  // [dot15]
  const int inc_routes = FastIlsCheckTypes(model, data, result, problems);
  const int pairs_out = FastIlsCheckPairs(model, data, result, problems);
  const int pol_routes = FastIlsCheckPolicies(model, data, result, problems);
  const int span_routes = FastIlsCheckSpans(model, dims, result, problems);
  const int grouped = FastIlsCheckGroups(model, result, problems);
  const int locked = FastIlsCheckLocks(model, result, problems);  // [dot14]
  FastIlsCheckReload(model, data, result, problems);  // [d22c]
  FastIlsCheckStn(model, result, problems);  // [c21]
  FastIlsCheckTdt(model, result, problems);  // [d22a]
  FastIlsCheckDep(model, result, problems);  // [d23d]
  FastIlsCheckTdim(model, result, problems);  // [d24a]
  FastIlsCheckRes(model, result, problems);  // [d22b]
  FastIlsCheckDock(model, result, problems);  // [d23e]
  cost = CapAdd(cost, FastIlsCheckXc(model, data, result, problems));  // [d23b]
  cost = CapAdd(cost, FastIlsCheckRg(model, result, problems));  // [d25b]
  FastIlsCheckCq(model, result, problems);  // [d25d]
  const int used = x.used;
  const int64_t gs_max = x.gs_max;
  const int64_t tc_total = x.tc_total;
  const int tc_breakpoint_misses = x.tc_breakpoint_misses;
  const int64_t tc_breakpoint_gap = x.tc_breakpoint_gap;
  if (used > model.GetMaximumNumberOfActiveVehicles()) {
    ++problems;
    fprintf(stderr, "fastils check: %d routes > %d\n", used,
            model.GetMaximumNumberOfActiveVehicles());
  }
  // Penalties of the unvisited optional indices.
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i) || model.IsEnd(i)) continue;
    if (visits[i] > 1 || (visits[i] == 1 && FastIlsInactive(model, i))) {
      ++problems;
      fprintf(stderr, "fastils check: index %lld visited %d times\n",
              static_cast<long long>(i), visits[i]);
    }
    if (visits[i] > 0) continue;
    if (FastIlsPaIndex(model, i)) continue;  // [dot20 pdalt] CheckPa
    const int64_t penalty = FastIlsPenalty(model, i);
    if (penalty < 0) {
      ++problems;
      fprintf(stderr, "fastils check: mandatory index %lld not visited\n",
              static_cast<long long>(i));
    }
    cost = CapAdd(cost, std::max<int64_t>(0, penalty));
  }
  problems += FastIlsCheckDisj(model, visits, &cost);  // [dot20]
  problems += FastIlsCheckPa(model, result, visits, &cost);  // [dot20 pdalt]
  // [patch bal] Global span cost of every dimension that has one (computed
  // from the model: coefficient x (max end cumul - min start cumul) over
  // the non-empty routes, cumuls fixed by the routes, see above).
  for (const RoutingDimension* dim : model.GetDimensions()) {
    const int64_t coef = dim->global_span_cost_coefficient();
    if (coef == 0) continue;
    if (dim != dims.gspan) {
      ++problems;
      fprintf(stderr, "fastils check: unexpected global span on %s\n",
              dim->name().c_str());
      continue;
    }
    cost = CapAdd(cost, CapProd(coef, gs_max));
    fprintf(stderr,
            "fastils check: global span %s longest route %lld cost %lld\n",
            dim->name().c_str(), static_cast<long long>(gs_max),
            static_cast<long long>(CapProd(coef, gs_max)));
  }
  if (cost != result.cost) ++problems;
  fprintf(stderr,
          "fastils check: fast cost %lld recomputed %lld problems %d "
          "(cost classes %d, length classes %d, time classes %d)\n",
          static_cast<long long>(result.cost), static_cast<long long>(cost),
          problems, data.num_cost_classes,
          data.has_limit ? data.num_len_classes : 0,
          data.has_tw ? data.num_time_classes : 0);
  if (brk_routes > 0) {
    fprintf(stderr, "fastils check: %d routes with breaks checked\n",
            brk_routes);
  }
  if (bd_routes > 0) {  // [dot15]
    fprintf(stderr, "fastils check: %d routes with break distance checked\n",
            bd_routes);
  }
  if (!model.GetPickupAndDeliveryPairs().empty()) {  // [patch pdo]
    fprintf(stderr, "fastils check: %d pairs, %d left out\n",
            static_cast<int>(model.GetPickupAndDeliveryPairs().size()),
            pairs_out);
  }
  if (grouped > 0) {  // [dot13]
    fprintf(stderr, "fastils check: %d same-vehicle indices checked\n",
            grouped);
  }
  if (locked > 0) {  // [dot14]
    fprintf(stderr, "fastils check: %d locked next values checked\n", locked);
  }
  if (span_routes > 0) {  // [dot13]
    fprintf(stderr, "fastils check: %d routes with span upper bounds checked\n",
            span_routes);
  }
  if (pol_routes > 0) {  // [patch lifo]
    fprintf(stderr, "fastils check: %d routes with LIFO / FIFO checked\n",
            pol_routes);
  }
  if (inc_routes > 0) {  // [patch inc]
    fprintf(stderr, "fastils check: %d routes with visit types checked\n",
            inc_routes);
  }
  if (data.has_tcost) {
    // [patch soft] Routes whose optimum is missed by the breakpoints
    // start min, open_k - P_k, soft_k - P_k only (the latest feasible
    // departure close_k - P_k / end max - P_end can be the optimum).
    fprintf(stderr,
            "fastils check: time cost %lld (wage x route duration + "
            "lateness); %d routes better than with the open/soft "
            "breakpoints only (by %lld)\n",
            static_cast<long long>(tc_total), tc_breakpoint_misses,
            static_cast<long long>(tc_breakpoint_gap));
  }
}

}  // namespace
