// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d25m]:
// automatic annealing temperatures measured on the moves of the search itself.
//
// Arc costs alone are a poor scale: a move may also change global spans, soft
// bounds, vehicle fixed costs and penalties of dropped visits. So another
// search object first runs as a descent (temperature ~0) and records by how
// much each feasible ruin and recreate that is worse than the current solution
// is worse: that is exactly what the annealing has to accept. The initial
// temperature is half their mean, the final one 0.1% of it: vehicle fixed
// costs, spans and penalties count when, and only when, the moves really change
// them. (The median jumps by 6x between runs when a second mode, e.g. opening a
// vehicle, holds about half of the moves.)
//
// The object is thrown away and the real search starts from the first solution:
// annealing from the descent's local optimum keeps its fleet (+3% on the
// benchmarks), and Init must not run twice on one object (caches of the dock,
// lock, reload... fragments stay filled: wrong solutions, DK15_dock_forced).
// Called by RunFastIls when cfg.auto_t (automatic_temperatures).
 public:
  // Sets cfg->t0, cfg->tf; returns the time left of `time_limit`. `go_on(cost)`
  // (may be empty) gets the cost of the first solution; false: stop.
  static absl::Duration ProbeTemperatures(
      const FastIlsData& data, uint64_t seed,
      const std::vector<std::vector<int>>& routes, absl::Duration time_limit,
      const std::function<bool(int64_t)>& go_on, FastIlsConfig* cfg) {
    const absl::Time start = absl::Now();
    const absl::Duration warm = std::clamp(
        time_limit * 0.01, absl::Milliseconds(5), absl::Milliseconds(500));
    FastSisrSearch search(data, *cfg, seed);
    if (search.Init(routes)) {
      const int64_t cost = search.best_cost();
      bool stop = false;
      const std::function<bool(int64_t, int64_t)> poll = [&](int64_t, int64_t) {
        stop = go_on && !go_on(cost);
        return !stop;
      };
      search.pop_t0_ = search.pop_tf_ = 1e-6;
      search.probe_on_ = true;
      search.Run(warm, poll);  // from the first solution: not representative
      search.probe_up_.clear();
      if (!stop) search.Run(warm, poll);
      const std::vector<double>& up = search.probe_up_;
      const double arc_t0 = cfg->t0;
      if (up.size() >= 20) {
        double sum = 0;
        for (const double x : up) sum += x;
        cfg->t0 = 0.5 * sum / static_cast<double>(up.size());
        cfg->tf = 0.001 * cfg->t0;
      }
      if (std::getenv("ORT_ILS_FAST_PROBE") != nullptr) {
        fprintf(stderr, "fastils probe n %d arc t0 %.0f t0 %.0f iters %lld %.1f ms\n",
                static_cast<int>(up.size()), arc_t0, cfg->t0,
                static_cast<long long>(search.iterations()),
                absl::ToDoubleMilliseconds(absl::Now() - start));
      }
    }
    return std::max(absl::ZeroDuration(), time_limit - (absl::Now() - start));
  }

 private:
  bool probe_on_ = false;
  std::vector<double> probe_up_;  // cost increases

  void ProbeNote(int64_t delta) {
    if (delta > 0) probe_up_.push_back(static_cast<double>(delta));
  }
