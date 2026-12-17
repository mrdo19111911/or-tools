// Fragment of routing_ils.cc (textual include): FastIlsIsApplicable.
bool FastIlsIsApplicable(const RoutingModel& model) {
  const int num_vehicles = model.vehicles();
  if (num_vehicles == 0 || model.nodes() == 0) return FastIlsWhy("no vehicle or no node");
  // [patch pd] Pickup & delivery pairs: see FastIlsPairsSupported.
  std::vector<int64_t> sibling;
  {
    const char* why = nullptr;
    if (!FastIlsPairsSupported(model, &sibling, &why)) {
      if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
        fprintf(stderr, "fastils: pairs: %s\n", why != nullptr ? why : "?");
      }
      return false;
    }
  }
  // [patch] Disjunctions: only single-index ones with max cardinality 1, i.e.
  // optional visits with a penalty (mandatory if the penalty is negative).
  // [patch pdo] The same for the indices of pairs (see FastIlsPairsSupported).
  for (int k = 0; k < model.GetNumberOfDisjunctions(); ++k) {
    const RoutingModel::DisjunctionIndex disjunction(k);
    const char* why = nullptr;
    if (model.GetDisjunctionNodeIndices(disjunction).size() != 1) {
      why = "disjunction with several indices";
    } else if (model.GetDisjunctionMaxCardinality(disjunction) != 1) {
      why = "disjunction max cardinality != 1";
    } else if (model.GetDisjunctionPenalty(disjunction) > kFastIlsMaxPenalty) {
      why = "disjunction penalty too large";
    }
    if (why != nullptr) {
      if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
        fprintf(stderr, "fastils: %s\n", why);
      }
      return false;
    }
  }
  // [patch inc] Visit types: incompatibilities only (FastIlsTypeMasks).
  {
    std::vector<uint64_t> bit, bad;
    const char* why = nullptr;
    if (!FastIlsTypeMasks(model, sibling, &bit, &bad, &why)) {
      if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
        fprintf(stderr, "fastils: visit types: %s\n", why);
      }
      return false;
    }
  }
  // [patch pd] Same-vehicle groups: only {pickup, delivery} of a pair (e.g.
  // VehicleVar(p) == VehicleVar(d) added by hand), which the fast path
  // enforces anyway. [dot14] Locks: FastIlsLocksOk (routing_ils_fast_locks.inc).
  if (!FastIlsLocksAndGroupsOk(model, sibling) || !FastIlsLocksOk(model)) {
    return false;
  }
  if (model.GetNumberOfSoftSameVehicleConstraints() != 0) {
    return FastIlsWhy("soft same-vehicle constraints");
  }
  if (!model.GetResourceGroups().empty()) return FastIlsWhy("resource groups");
  if (model.GetMaximumNumberOfActiveVehicles() <= 0) {
    return FastIlsWhy("no active vehicle allowed");
  }
  for (int v = 0; v < num_vehicles; ++v) {
    if (model.IsVehicleUsedWhenEmpty(v)) return FastIlsWhy("vehicle used when empty");
    if (model.GetAmortizedLinearCostFactorOfVehicles()[v] != 0 ||
        model.GetAmortizedQuadraticCostFactorOfVehicles()[v] != 0) {
      return FastIlsWhy("amortized vehicle costs");
    }
  }
  // [patch md] Vehicles may have their own start/end: the fast path keeps one
  // arc matrix per (cost class, start arcs, end arcs) (see below).
  const int64_t size = model.Size();
  bool restricted = false;
  int num_customers = 0;
  for (int64_t i = 0; i < size; ++i) {
    if (model.IsStart(i)) continue;
    // [patch] At most one disjunction per index.
    if (model.GetDisjunctionIndices(i).size() > 1) {
      if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
        fprintf(stderr, "fastils: index in several disjunctions\n");
      }
      return false;
    }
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
    if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
      fprintf(stderr, "fastils: unsupported dimension\n");
    }
    return false;
  }
  // [patch bal] Global span cost: coefficient small enough to keep costs far
  // from overflows (the route length bound is checked by BuildFastIlsData).
  // [dot12] The span is on a length dimension, independent of the time one:
  // it adds to time costs / breaks (both accepted with it).
  if (dims.gspan != nullptr &&
      dims.gspan->global_span_cost_coefficient() > (int64_t{1} << 40)) {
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
      if (!model.IsStart(i) && evaluator(i) < 0) {
        ++num_running;
        break;
      }
    }
  }
  if (num_running > 1) {
    return FastIlsWhy("several capacity dimensions with negative demands");
  }
  // [patch pd] Path precedences found by the model inspection (e.g.
  // CumulVar(p) <= CumulVar(d) added by hand): only pickup -> its delivery, on
  // a dimension whose cumuls never decrease along a route (time, length, or
  // capacity without negative demands), hence implied by "p before d".
  for (const RoutingDimension* dim : model.GetDimensions()) {
    const ReverseArcListGraph<int, int>& graph = dim->GetPathPrecedenceGraph();
    bool any = false;
    for (const auto tail : graph.AllNodes()) {
      for (const auto head : graph[tail]) {
        any = true;
        if (tail < 0 || tail >= size || !model.IsPickup(tail) ||
            sibling[tail] != head) {
          return FastIlsWhy("path precedence other than pickup -> delivery");
        }
      }
    }
    if (!any) continue;
    bool monotone = dim == dims.time || dim == dims.length;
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
      len_group[v] = len_group[v] * (kFastIlsMaxArcClasses + 1) + gs_group[v];
    }
  }
  const int64_t n = customers.size() + 1;
  if (num_matrices * 2 * n * n * static_cast<int64_t>(sizeof(int64_t)) >
      kFastIlsMaxMatrixBytes) {
    return FastIlsWhy("arc matrices too large");
  }
  if (restricted &&
      FastIlsVehicleClassBound(model, cost_group, len_group, time_group) >
          kFastIlsMaxMaskClasses) {
    return FastIlsWhy("too many vehicle classes with allowed vehicles");
  }
  return true;
}
