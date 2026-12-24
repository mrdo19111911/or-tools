// Fragment of routing_ils.cc (textual include): [d25g] FastIlsRxRun, RunFastIls
// for the models of FastIlsRxTake (same contract: polls, restore checks).
namespace {

// Routes that serve every mandatory visit (routing_ils_fast_rx_first.inc). False
// if not found within `seconds`.
bool FastIlsRxBuildRoutes(const FastIlsRx& d, uint64_t seed, double seconds,
                          const std::function<bool()>& go,
                          std::vector<std::vector<int64_t>>* routes) {
  FastIlsRx open = d;
  for (const int i : d.visits) {
    if (open.penalty[i] < 0) open.penalty[i] = kFastIlsRxMust;
  }
  FastIlsRxSearch search(open, seed);
  if (!search.First(seconds, go)) return false;
  *routes = search.best_routes();
  return true;
}

FastIlsResult FastIlsRxRun(const RoutingModel& model, const FastIlsRx& d,
                           const std::vector<std::vector<int64_t>>& initial,
                           uint64_t seed, absl::Duration time_limit,
                           const std::function<bool(int64_t, int64_t)>& poll,
                           const FastIlsVerify& verify) {
  FastIlsResult result;
  result.routes = initial;
  result.routes.resize(d.nv);
  FastIlsRxSearch search(d, seed);
  const absl::Time start = absl::Now();
  const absl::Duration limit = std::min(time_limit, absl::Seconds(1e7));
  // The first solution of CP may have no schedule at all: with linked slacks it
  // only keeps ranges of the slacks. Then the routes are built here.
  bool& refused = FastIlsState(&model).rx_first_refused;
  refused = !search.Init(result.routes);
  // Most of the time if needed (10 min without a time limit): without them there
  // is no solution to return.
  const auto go = [&]() { return !poll || poll(std::numeric_limits<int64_t>::max(), 0); };
  const double most = std::min(600.0, 0.8 * absl::ToDoubleSeconds(limit));
  if (refused && !(FastIlsRxBuildRoutes(d, seed, most, go, &result.routes) &&
                   search.Init(result.routes))) {
    LOG(WARNING) << "FastIlsRxRun: cannot use the initial routes";
    FastIlsRunFail(model, "first solution refused by the exact routes path",
                   FastIlsFailure::kFirstRefused);
    result.verify_failed = true;  // CP-based ILS instead
    return result;
  }
  // Such models have few ways out of the first routes: short runs from several
  // ones, then the best is searched for the rest of the time.
  if (refused) {
    std::vector<std::vector<int64_t>> best, routes;
    int64_t best_cost = std::numeric_limits<int64_t>::max();
    const auto left = [&](double share) {
      return absl::ToDoubleSeconds(start + limit * share - absl::Now());
    };
    for (int k = 1; left(0.55) > 0 && go(); ++k) {
      search.Run(std::max(1e-3, std::min(left(0.6), absl::ToDoubleSeconds(limit * 0.05))),
                 [&](int64_t, int64_t) { return go(); });
      if (search.best_cost() < best_cost) {
        best_cost = search.best_cost();
        best = search.best_routes();
      }
      if (!FastIlsRxBuildRoutes(d, seed + k, left(0.55), go, &routes) || !search.Init(routes)) break;
    }
    if (!best.empty() && !search.Init(best)) search.Init(result.routes);
    result.routes = search.best_routes();
  }
  const int64_t initial_cost = search.best_cost();
  int checks = 0;
  const auto model_poll = [&](int64_t cost, int64_t iterations) {
    if (poll && !poll(CapAdd(cost, d.offset), iterations)) return false;
    if (!verify || checks >= 2) return true;
    const absl::Duration t = absl::Now() - start;
    const bool due = checks > 0 ? t >= limit * 0.5
                                : t >= limit * (cost < initial_cost ? 0.03 : 0.1);
    if (!due) return true;
    ++checks;
    const std::vector<std::vector<int64_t>> routes = search.best_routes();
    const int ok = verify(routes, CapAdd(cost, d.offset));
    if (ok == 0) {
      result.verify_failed = true;
      return false;
    }
    if (ok > 0) result.verified_routes = routes;
    return true;
  };
  search.Run(std::max(1e-3, absl::ToDoubleSeconds(start + limit - absl::Now())), model_poll);
  result.cost = CapAdd(search.best_cost(), d.offset);
  result.iterations = search.iterations();
  result.routes = search.best_routes();
  if (std::getenv("ORT_ILS_FAST_CHECK") != nullptr) {
    FastIlsRxSearch again(d, 0);  // same evaluation, from nothing
    const bool ok = again.Init(result.routes);
    fprintf(stderr, "fastils check: fast cost %lld recomputed %lld problems %d\n",
            static_cast<long long>(result.cost),
            static_cast<long long>(CapAdd(again.best_cost(), d.offset)), ok ? 0 : 1);
  }
  return result;
}

}  // namespace
