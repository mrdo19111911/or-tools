// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d23g]:
// small population + crossover around the simulated annealing (PopRun).
//
// One annealing run tends to stay in the "basin" it reaches early (fleet
// mix, split of the customers between depots); longer runs do not leave it.
// PopRun splits the time limit (still one thread):
//  1. n0 independent annealing runs from the initial solution (full
//     schedule t0 -> tf each), their bests form the population;
//  2. generations: two parents (binary tournament on the biased fitness of
//     HGS: cost rank + diversity rank), a child by route exchange
//     (routing_ils_fast_xover.inc), a short annealing from a mid
//     temperature (t0 * (tf / t0)^q) to tf, the best of that run goes back
//     to the population (the worst biased fitness leaves; the best stays);
//  3. the end: annealing at low temperature from the best solution.
// The best solution over all runs is the result (best_routes / best_cost).
// ORT_POP=0 turns it off (plain Run); knobs ORT_POP_N0, _F1, _TAU, _Q, _FIN,
// _SIZE, _QF; ORT_POP_STAT=1 prints the runs to stderr.
  bool pop_on_ = false;
  bool pop_stop_ = false;
  double pop_t0_ = 0, pop_tf_ = 0;  // Run schedule override (0: cfg_)
  int64_t pop_gcost_ = 0;
  std::vector<std::vector<int>> pop_gseq_;
  int pop_fail_ = 0;
  std::vector<PopSol> pop_;

  static double PopEnv(const char* name, double def) {
    const char* e = std::getenv(name);
    return e != nullptr ? std::atof(e) : def;
  }

  const std::vector<std::vector<int>>& PopBestRoutes() const {
    return pop_on_ ? pop_gseq_ : best_seq_;
  }
  int64_t PopBestCost() const { return pop_on_ ? pop_gcost_ : best_cost_; }

  void PopNoteBest() {
    if (best_cost_ < pop_gcost_) {
      pop_gcost_ = best_cost_;
      pop_gseq_ = best_seq_;
    }
  }

  // One annealing run of `dur` from the current solution, temperatures
  // t0 -> tf; returns its best solution.
  PopSol PopPhase(absl::Duration dur, double t0, double tf,
                  const std::function<bool(int64_t, int64_t)>& poll) {
    pop_t0_ = t0;
    pop_tf_ = tf;
    std::function<bool(int64_t, int64_t)> wrap;
    wrap = [&](int64_t, int64_t it) {
      PopNoteBest();
      if (poll && !poll(pop_gcost_, it)) {
        pop_stop_ = true;
        return false;
      }
      return true;
    };
    Run(dur, wrap);
    PopNoteBest();
    PopSol s;
    s.cost = best_cost_;
    s.seq = best_seq_;
    PopLinks(&s);
    return s;
  }

  // Biased fitness (lower is better) of every member.
  std::vector<double> PopFitness() const {
    const int n = pop_.size();
    std::vector<double> fit(n, 0.0);
    if (n <= 1) return fit;
    std::vector<int> by_cost(n), by_div(n);
    std::vector<double> div(n, 0.0);
    for (int i = 0; i < n; ++i) {
      double d1 = 2.0, d2 = 2.0;  // two closest
      for (int j = 0; j < n; ++j) {
        if (j == i) continue;
        const double d = PopDist(pop_[i], pop_[j]);
        if (d < d1) { d2 = d1; d1 = d; } else if (d < d2) { d2 = d; }
      }
      div[i] = n > 2 ? (d1 + d2) / 2 : d1;
    }
    for (int i = 0; i < n; ++i) by_cost[i] = by_div[i] = i;
    std::sort(by_cost.begin(), by_cost.end(),
              [&](int x, int y) { return pop_[x].cost < pop_[y].cost; });
    std::sort(by_div.begin(), by_div.end(),
              [&](int x, int y) { return div[x] > div[y]; });
    const double w = 1.0 - 1.0 / n;  // one elite
    for (int r = 0; r < n; ++r) {
      fit[by_cost[r]] += static_cast<double>(r) / (n - 1);
      fit[by_div[r]] += w * static_cast<double>(r) / (n - 1);
    }
    return fit;
  }

  void PopInsert(PopSol s, int cap) {
    for (const PopSol& p : pop_) {
      if (p.cost == s.cost && PopDist(p, s) == 0.0) return;  // clone
    }
    pop_.push_back(std::move(s));
    if (static_cast<int>(pop_.size()) <= cap) return;
    const std::vector<double> fit = PopFitness();
    int best = 0, worst = -1;
    for (int i = 1; i < static_cast<int>(pop_.size()); ++i) {
      if (pop_[i].cost < pop_[best].cost) best = i;
    }
    for (int i = 0; i < static_cast<int>(pop_.size()); ++i) {
      if (i != best && (worst < 0 || fit[i] > fit[worst])) worst = i;
    }
    pop_.erase(pop_.begin() + worst);
  }

  int PopTournament(const std::vector<double>& fit, int skip) {
    const int n = pop_.size();
    int x = rng_() % n, y = rng_() % n;
    if (x == skip) x = (x + 1) % n;
    if (y == skip) y = (y + 1) % n;
    return fit[x] <= fit[y] ? x : y;
  }

  // Search entry (RunFastIls); plain Run when off.
 public:
  void PopRun(absl::Duration time_limit,
              const std::function<bool(int64_t, int64_t)>& poll) {
    // On by default only with several load dimensions (mdim, e.g. two-load
    // pickup-delivery): there it fixed 3/9 losses to PyVRP. On plain models it
    // was +0.07% worse vs round 22 (14 models x 3 seeds, 60 s), so ORT_POP=1
    // forces it on, ORT_POP=0 off. dep: no gain (ORT_POP_DEP=1 to allow).
    pop_on_ = PopEnv("ORT_POP", (md_on_ || PopManyClasses()) ? 1 : 0) > 0 &&  // [d24e]
              PopSupported() &&
              (!dep_on_ || PopEnv("ORT_POP_DEP", 0) > 0) &&
              time_limit != absl::InfiniteDuration() &&
              time_limit >= absl::Seconds(PopEnv("ORT_POP_MIN_S", 30));  // short: weak
    if (!pop_on_ && PkOn(time_limit)) return PkRun(time_limit, poll);  // [d25k]
    if (!pop_on_) return Run(time_limit, poll);
    const absl::Time start = absl::Now();
    const int n0 = std::max(1, static_cast<int>(PopEnv("ORT_POP_N0", 3)));
    const double f1 = PopEnv("ORT_POP_F1", 0.3);
    const double tau = PopEnv("ORT_POP_TAU", 0.03);
    const double q = PopEnv("ORT_POP_Q", 0.5);
    const double qf = PopEnv("ORT_POP_QF", 0.7);
    const double fin = PopEnv("ORT_POP_FIN", 0.1);
    const int cap = std::max(2, static_cast<int>(PopEnv("ORT_POP_SIZE", 6)));
    const bool stat = std::getenv("ORT_POP_STAT") != nullptr;
    px_kdiv_ = std::max(1.0, PopEnv("ORT_POP_KDIV", 2.0));
    px_keep_ = PopEnv("ORT_POP_KEEP", 0.0);
    px_sort_ = PopEnv("ORT_POP_SORT", 1) > 0;
    px_drop_ = PopEnv("ORT_POP_DROP", 1.0);
    px_focus_p_ = PopEnv("ORT_POP_FP", 0.5);
    const double t0 = cfg_.t0, tf = cfg_.tf;
    pop_gcost_ = best_cost_;
    pop_gseq_ = best_seq_;
    const std::vector<std::vector<int>> initial = seq_;
    auto left = [&]() { return time_limit - (absl::Now() - start); };
    int gens = 0;
    for (int i = 0; i < n0 && !pop_stop_; ++i) {
      if (i > 0 && !Init(initial)) break;
      const absl::Duration d =
          std::min(time_limit * (f1 / n0), left());
      PopInsert(PopPhase(d, t0, tf, poll), cap);
      if (stat) fprintf(stderr, "fastils pop init %d cost %lld\n", i,
                        static_cast<long long>(pop_.back().cost));
    }
    const double tq = t0 * std::pow(tf / t0, q);
    while (!pop_stop_ && pop_.size() >= 2 &&
           left() > time_limit * (fin + tau * 0.5)) {
      const std::vector<double> fit = PopFitness();
      const int ia = PopTournament(fit, -1);
      const int ib = PopTournament(fit, ia);
      if (ia == ib) continue;
      const PopSol a = pop_[ia], b = pop_[ib];
      if (!PopChild(a, b)) {
        if (!Init(pop_[0].seq)) break;
        continue;
      }
      const int64_t c0 = cost_;
      const int nseam = px_focus_.size();
      const absl::Duration d = std::min(time_limit * tau, left());
      PopSol s = PopPhase(d, tq, tf, poll);
      px_focus_.clear();
      ++gens;
      if (stat) fprintf(stderr, "fastils pop gen %d par %lld %lld child %lld miss %d uns %d seams %d -> %lld best %lld\n",
                        gens, static_cast<long long>(a.cost),
                        static_cast<long long>(b.cost), static_cast<long long>(c0),
                        px_missing_, static_cast<int>(unserved_.size()), nseam,
                        static_cast<long long>(s.cost),
                        static_cast<long long>(pop_gcost_));
      PopInsert(std::move(s), cap);
    }
    if (!pop_stop_ && left() > absl::ZeroDuration() &&
        Init(pop_gseq_)) {
      PopPhase(left(), t0 * std::pow(tf / t0, qf), tf, poll);
    }
    if (stat) fprintf(stderr, "fastils pop end gens %d fails %d best %lld iters %lld\n",
                      gens, pop_fail_, static_cast<long long>(pop_gcost_),
                      static_cast<long long>(iterations_));
    best_cost_ = pop_gcost_;
    best_seq_ = pop_gseq_;
  }

 private:
