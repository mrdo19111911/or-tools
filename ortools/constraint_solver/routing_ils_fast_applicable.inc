// Fragment of routing_ils.cc (textual include): FastIlsIsApplicable.
// [d25g] FastIlsIsApplicable: this, else routing_ils_fast_rx_build.inc.
static bool FastIlsCoreApplicable(const RoutingModel& model) {
  const int num_vehicles = model.vehicles();
  if (num_vehicles == 0 || model.nodes() == 0) return FastIlsWhy("no vehicle or no node");
  if (!FastIlsUcPrepare(model)) return false;  // [d25c] user constraints, domains
  // [patch pd] Pickup & delivery pairs: see FastIlsPairsSupported.
  std::vector<int64_t> sibling;
  {
    const char* why = nullptr;
    if (!FastIlsPairsSupported(model, &sibling, &why)) {
      FastIlsNote("pairs", why);  // [d25a]
      if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
        fprintf(stderr, "fastils: pairs: %s\n", why != nullptr ? why : "?");
      }
      return false;
    }
  }
  // [dot20] Disjunctions, same-activity / ordered activity groups:
  // routing_ils_fast_disj_model.inc.
  if (!FastIlsDisjOk(model, sibling)) return false;
  if (!FastIlsReloadOk(model)) return false;  // [d22c]
  // [patch inc] Visit types: incompatibilities only (FastIlsTypeMasks).
  {
    std::vector<uint64_t> bit, bad;
    const char* why = nullptr;
    if (!FastIlsTypeMasks(model, sibling, &bit, &bad, &why) &&
        !FastIlsRtAccept(model)) {  // [d23a]
      FastIlsNote("visit types", why);  // [d25a]
      if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
        fprintf(stderr, "fastils: visit types: %s\n", why);
      }
      return false;
    }
  }
  // [patch pd] Same-vehicle groups: only {pickup, delivery} of a pair (e.g.
  // VehicleVar(p) == VehicleVar(d) added by hand), which the fast path
  // enforces anyway. [dot14] Locks: FastIlsLocksOk (routing_ils_fast_locks.inc).
  if (!FastIlsLocksAndGroupsOk(model, sibling) || !FastIlsLocksOk(model) ||
      !FastIlsDisjLocksOk(model, sibling)) {  // [dot20]
    return false;
  }
  if (model.GetNumberOfSoftSameVehicleConstraints() != 0) {
    return FastIlsWhy("soft same-vehicle constraints");
  }
  if (!FastIlsResOk(model)) return false;  // [d22b] routing_ils_fast_res_model.inc
  if (model.GetMaximumNumberOfActiveVehicles() <= 0) {
    return FastIlsWhy("no active vehicle allowed");
  }
  if (!FastIlsXcOk(model)) return false;  // [d23b] routing_ils_fast_amort_model.inc
  if (!FastIlsDockOk(model)) return false;  // [d23e] routing_ils_fast_dock_model.inc
  // [patch md] Vehicles may have their own start/end: the fast path keeps one
  // arc matrix per (cost class, start arcs, end arcs) (see below).
  const int64_t size = model.Size();
  bool restricted = false;
  int num_customers = 0;
  for (int64_t i = 0; i < size; ++i) {
    if (model.IsStart(i)) continue;
    // [patch md] A forced-inactive index (e.g. a depot node without vehicle)
    // must be optional; it is left out of the fast path (constant penalty).
    if (model.ActiveVar(i)->Max() == 0) {
      if (FastIlsPenalty(model, i) < 0) return FastIlsWhy("mandatory inactive index");
      continue;
    }
    ++num_customers;
    // [patch] Allowed vehicles: a mandatory index needs at least one.
    int num_allowed = 0;
    for (int v = 0; v < num_vehicles; ++v) {
      num_allowed += FastIlsVehicleAllowed(model, v, i);
    }
    if (num_allowed < num_vehicles) restricted = true;
    if (num_allowed == 0 && FastIlsPenalty(model, i) < 0) {
      return FastIlsWhy("mandatory index without allowed vehicle");
    }
  }
  if (num_customers == 0) return FastIlsWhy("no visit");
  FastIlsDimensions dims;
  if (!GetFastIlsDimensions(model, &dims)) {
    FastIlsNote("unsupported dimension");  // [d25a]
    if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
      fprintf(stderr, "fastils: unsupported dimension\n");
    }
    return false;
  }
  if (!FastIlsSlOk(model, dims)) return false;  // [d25e] routing_ils_fast_sl_ok.inc
  if (!FastIlsRgOk(model, dims)) return false;  // [d25b] routing_ils_fast_rg_model.inc
  if (!FastIlsUcOk(model, dims)) return false;  // [d25c] routing_ils_fast_uc_model.inc
  // [patch bal] Global span cost: coefficient small enough to keep costs far
  // from overflows (the route length bound is checked by BuildFastIlsData).
  // [dot12] The span is on a length dimension, independent of the time one:
  // it adds to time costs / breaks (both accepted with it).
  if (dims.gspan != nullptr &&
      dims.gspan->global_span_cost_coefficient() > (int64_t{1} << 40)) {
    FastIlsNote("global span coefficient too large");  // [d25a]
    if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
      fprintf(stderr, "fastils: global span coefficient too large\n");
    }
    return false;
  }
  // [patch pd] At most one capacity dimension with negative demands.
  int num_running = 0;
  for (const RoutingDimension* dim : dims.capacity) {
    const auto& evaluator = dim->GetUnaryTransitEvaluator(0);
    for (int64_t i = 0; i < size; ++i) {
      if (!model.IsStart(i) && evaluator(i) < 0 &&
          !FastIlsReloadNode(model, dim, i)) {  // [d22c]
        ++num_running;
        break;
      }
    }
  }
  if (!FastIlsMdimRunOk(num_running)) return false;  // [d23c]
  // [patch pd] Path precedences found by the model inspection (e.g.
  // CumulVar(p) <= CumulVar(d) added by hand): only pickup -> its delivery, on
  // a dimension whose cumuls never decrease along a route (time, length, or
  // capacity without negative demands), hence implied by "p before d".
  for (const RoutingDimension* dim : model.GetDimensions()) {
    const ReverseArcListGraph<int, int>& graph = dim->GetPathPrecedenceGraph();
    bool any = false;
    for (const auto tail : graph.AllNodes()) {
      for (const auto head : graph[tail]) {
        if (FastIlsUcPrec(model, dim, tail, head)) continue;  // [d25c]
        any = true;
        if (tail < 0 || tail >= size || !model.IsPickup(tail) ||
            sibling[tail] != head) {
          return FastIlsWhy(FastIlsPrecWhy(model, tail, head));  // [d22c]
        }
      }
    }
    if (!any) continue;
    bool monotone = dim == dims.time || dim == dims.length ||
                    FastIlsPdjMonotone(model, dim);  // [d25e]
    if (!monotone && dim->IsUnary()) {
      monotone = true;
      const auto& evaluator = dim->GetUnaryTransitEvaluator(0);
      for (int64_t i = 0; i < size && monotone; ++i) {
        monotone = model.IsStart(i) || evaluator(i) >= 0;
      }
    }
    if (!monotone) return FastIlsWhy("precedence on a non-monotone dimension");
  }
  // [patch md] Arc matrices: one per group of vehicles with the same cost
  // class (transit class) and the same start/end arcs; bounded number and
  // memory (matrices and their transposes).
  std::vector<int64_t> customers;
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i) && !FastIlsInactive(model, i)) customers.push_back(i);
  }
  std::vector<int> cost_group, len_group(num_vehicles, 0),
      time_group(num_vehicles, 0), rep, keys;
  if (!FastIlsGroupVehicles(model, customers, FastIlsCostKey(model),
                            FastIlsCostFn(model), false, &cost_group, &rep,
                            &keys)) {
    return FastIlsWhy("too many arc cost classes");
  }
  int64_t num_matrices = rep.size();
  if (dims.length != nullptr) {
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dims.length),
                              FastIlsTransitFn(dims.length), false, &len_group,
                              &rep, &keys)) {
      return FastIlsWhy("too many transit classes");
    }
    num_matrices += rep.size();
  }
  if (dims.time != nullptr) {
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dims.time),
                              FastIlsTransitFn(dims.time), true, &time_group,
                              &rep, &keys)) {
      return FastIlsWhy("too many transit classes");
    }
    num_matrices += rep.size();
  }
  // [patch bal] Global span matrices (one per transit class and start/end);
  // their groups split the vehicle classes like the length ones.
  if (dims.gspan != nullptr) {
    std::vector<int> gs_group;
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dims.gspan),
                              FastIlsTransitFn(dims.gspan), false, &gs_group,
                              &rep, &keys)) {
      return FastIlsWhy("too many transit classes");
    }
    num_matrices += rep.size();
    for (int v = 0; v < num_vehicles; ++v) {
      len_group[v] = len_group[v] * (kFastIlsMdimMaxGroups + 1) + gs_group[v];  // [d23c]
    }
  }
  const int64_t n = customers.size() + 1;
  if (FastIlsMzipTooBig(num_matrices, n)) {  // [d24c] mzip_cap.inc
    return FastIlsWhy("arc matrices too large");
  }
  if (restricted &&  // [d23c]
      !FastIlsMdimClassesOk(model, cost_group, len_group, time_group)) {
    return false;
  }
  return true;
}
