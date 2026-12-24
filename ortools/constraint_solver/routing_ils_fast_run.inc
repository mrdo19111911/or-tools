// Fragment of routing_ils.cc (textual include): MakeFastIlsConfig, RunFastIls
// (diagnostic ORT_ILS_FAST_CHECK: FastIlsCheck, routing_ils_fast_check*.inc).
namespace {

FastIlsConfig MakeFastIlsConfig(const RoutingModel& model,
                                const RoutingSearchParameters& parameters,
                                uint64_t seed) {
  FastIlsConfig cfg;
  const IteratedLocalSearchParameters& ils =
      parameters.iterated_local_search_parameters();
  for (const RuinStrategy& ruin :
       ils.ruin_recreate_parameters().ruin_strategies()) {
    if (!ruin.has_sisr()) continue;
    const SISRRuinStrategy& sisr = ruin.sisr();
    if (sisr.avg_num_removed_visits() > 0) {
      cfg.avg_removed = sisr.avg_num_removed_visits();
    }
    if (sisr.max_removed_sequence_size() > 0) {
      cfg.max_string = sisr.max_removed_sequence_size();
    }
    if (sisr.has_bypass_factor()) cfg.split_depth = sisr.bypass_factor();
    break;
  }
  const AcceptanceStrategy& acceptance =
      ils.reference_solution_acceptance_strategy();
  if (acceptance.has_simulated_annealing() &&
      !acceptance.simulated_annealing().automatic_temperatures()) {
    cfg.t0 = acceptance.simulated_annealing().initial_temperature();
    cfg.tf = acceptance.simulated_annealing().final_temperature();
  } else {
    SimulatedAnnealingAcceptanceStrategy sa;
    if (acceptance.has_simulated_annealing()) {
      sa = acceptance.simulated_annealing();
    }
    sa.set_automatic_temperatures(true);
    std::mt19937 rnd(static_cast<uint32_t>(seed));
    const auto [t0, tf] = GetSimulatedAnnealingTemperatures(model, sa, &rnd);
    cfg.t0 = t0;
    cfg.tf = tf;
    // [d25m] Not with resource groups: the first routes may lack resources,
    // their cost then has the penalty of the repair.
    cfg.auto_t = model.GetResourceGroups().empty();
  }
  if (const char* env = std::getenv("ORT_ILS_FAST_NEIGHBORS")) {
    cfg.insert_neighbors = std::atoi(env);
  }
  if (!(cfg.t0 > 0)) cfg.t0 = 1.0;
  if (!(cfg.tf > 0) || cfg.tf > cfg.t0) cfg.tf = cfg.t0 * 1e-3;
  return cfg;
}

}  // namespace

FastIlsResult RunFastIls(
    const RoutingModel& model,
    const std::vector<std::vector<int64_t>>& initial_routes,
    const RoutingSearchParameters& parameters, uint64_t seed,
    absl::Duration time_limit,
    const std::function<bool(int64_t, int64_t)>& poll,
    const FastIlsVerify& verify) {
  FastIlsResult result;
  result.routes = initial_routes;
  FastIlsTakeWhy();  // [d25a]
  result.routes.resize(model.vehicles());
  if (const auto rx = FastIlsState(&model).rx) {  // [d25g] exact routes path
    return FastIlsRxRun(model, *rx, initial_routes, seed, time_limit, poll, verify);
  }
  // [d25m] Reading the callbacks counts in the time limit. If it takes all of
  // it, the first solution is returned (strict mode: read to the end).
  const absl::Time deadline = absl::Now() + time_limit;
  // About 40 ns per arc for the tables built after the reading.
  const absl::Duration tables =
      absl::Nanoseconds(40) * static_cast<double>(model.Size()) * model.Size();
  const FastIlsData data = BuildFastIlsData(
      model, FastIlsStrict(model) ? absl::InfiniteFuture() : deadline - tables);
  if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: arc matrices read, %.0f of %.0f ms left\n",
            absl::ToDoubleMilliseconds(deadline - absl::Now()),
            absl::ToDoubleMilliseconds(time_limit));
  }
  if (fastils_read_late) {
    FastIlsRunFail(model, "no time left to read the arc costs");
    result.verify_failed = true;
    return result;
  }
  if (!data.valid) {
    LOG(WARNING) << "RunFastIls: unsupported model data";
    FastIlsRunFail(model, "unsupported model data");  // [d25a]
    result.verify_failed = true;  // CP-based ILS instead
    return result;
  }
  if (!FastIlsMzipFits(data)) {  // [d24c] exact matrix memory
    FastIlsRunFail(model, "arc matrices too large");  // [d25a]
    result.verify_failed = true;  // CP-based ILS instead
    return result;
  }
  FastIlsConfig cfg = MakeFastIlsConfig(model, parameters, seed);
  std::vector<std::vector<int>> routes(data.num_vehicles);
  for (int v = 0; v < data.num_vehicles && v < initial_routes.size(); ++v) {
    for (const int64_t index : initial_routes[v]) {
      if (index < 0 || index >= static_cast<int64_t>(data.index_to_local.size()) ||
          data.index_to_local[index] < 0) {
        LOG(WARNING) << "RunFastIls: unexpected index " << index;
        FastIlsRunFail(model, "unexpected index in the first solution");  // [d25a]
        result.verify_failed = true;  // CP-based ILS instead
        return result;
      }
      routes[v].push_back(data.index_to_local[index]);
    }
  }
  time_limit = deadline - absl::Now();
  if (cfg.auto_t && time_limit > absl::Milliseconds(50)) {  // [d25m] measured
    FastSisrSearch::ProbeTemperatures(
        data, seed, routes, time_limit,
        [&](int64_t cost) { return !poll || poll(CapAdd(cost, data.cost_offset), 0); },
        &cfg);
  }
  FastSisrSearch search(data, cfg, seed);
  if (!search.Init(routes)) {
    LOG(WARNING) << "RunFastIls: cannot complete the initial routes";
    FastIlsRunFail(model, "first solution refused by the fast path",  // [d25a]
                   FastIlsFailure::kFirstRefused);
    result.verify_failed = true;  // CP-based ILS instead
    return result;
  }
  VLOG(1) << "RunFastIls: m=" << data.m << " T0=" << cfg.t0
          << " Tf=" << cfg.tf << " cbar=" << cfg.avg_removed
          << " Lmax=" << cfg.max_string << " initial=" << search.best_cost();
  const auto to_model = [&data](const std::vector<std::vector<int>>& seq,
                                std::vector<std::vector<int64_t>>* out) {
    for (int v = 0; v < data.num_vehicles; ++v) {
      (*out)[v].clear();
      for (const int c : seq[v]) (*out)[v].push_back(data.local_to_index[c]);
    }
  };
  // [dot13] The poll sees model costs (offset included). [dot14] Restore
  // checks (safety net, outside the search loop): see routing_ils.h.
  const absl::Time start = absl::Now();
  time_limit = std::max(absl::Milliseconds(1), deadline - start);  // [d25m]
  const bool unlimited = time_limit == absl::InfiniteDuration();
  const absl::Duration first_min =
      std::max(absl::Milliseconds(30), unlimited ? absl::ZeroDuration()
                                                 : time_limit * 0.03);
  const absl::Duration first_max =
      std::max(first_min, unlimited ? absl::Seconds(1) : time_limit * 0.1);
  const absl::Duration second = unlimited ? absl::Seconds(30) : time_limit * 0.5;
  const int64_t initial_cost = search.best_cost();
  int checks = 0;
  int64_t verified_cost = -1;
  std::vector<std::vector<int64_t>> check_routes(data.num_vehicles);
  std::function<bool(int64_t, int64_t)> model_poll;
  if (poll || verify) {
    model_poll = [&](int64_t cost, int64_t iterations) {
      // [merge22] Resource repair still on: the cost has its penalty and the
      // routes are not a solution yet (neither reported nor verified).
      if (search.res_failed()) return true;
      if (poll && !poll(CapAdd(cost, data.cost_offset), iterations)) {
        return false;
      }
      // [d23d] Load-dependent transits: a CP restore takes seconds (one
      // element per arc and node), so only the first check runs.
      if (!verify || checks >= (data.dep.on ? 1 : 2)) return true;  // [d23d]
      const absl::Duration t = absl::Now() - start;
      if (checks == 0 ? t < first_min || (cost >= initial_cost && t < first_max)
                      : t < second) {
        return true;
      }
      ++checks;
      if (cost == verified_cost) return true;
      to_model(search.best_routes(), &check_routes);
      const int ok = verify(check_routes, CapAdd(cost, data.cost_offset));
      if (ok == 0) {
        result.verify_failed = true;
        return false;
      }
      if (ok > 0) {
        result.verified_routes = check_routes;
        verified_cost = cost;
      }
      return true;
    };
  }
  search.PopRun(time_limit, model_poll);  // [d23g] plain Run if off
  if (search.res_failed()) {  // [d22b] routing_ils_fast_res_search.inc
    LOG(WARNING) << "RunFastIls: the routes cannot all get a resource";
    FastIlsRunFail(model, "the routes cannot all get a resource",  // [d25a]
                   FastIlsFailure::kFirstRefused);
    result.verify_failed = true;  // CP-based ILS instead
    return result;
  }
  result.cost = CapAdd(search.best_cost(), data.cost_offset);
  result.iterations = search.iterations();
  to_model(search.best_routes(), &result.routes);
  if (std::getenv("ORT_ILS_FAST_CHECK") != nullptr) {
    FastIlsCheck(model, data, result);
  }
  return result;
}
