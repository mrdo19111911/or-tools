// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25k]
// search for models with optional visits: annealing, then route kicks (PkRun).
//
// With optional visits, solutions with one vehicle more or less, or with a
// route moved to another area, cost nearly the same but are far apart: about
// twenty visits enter or leave at once. One annealing run settles on one of
// them while it is hot and never leaves it. That was the whole gap to PyVRP
// (0.1-0.7% by the fleet reached; 2.5 times the time gave 0.03%), while the
// routes on a given set of visits were as good or better.
// So PkRun spends the time limit on
//  1. a short annealing (kPkPre), which gives the speed and tells whether
//     visits are left out at all (if not: plain Run with the rest);
//  2. one annealing run (full schedule);
//  3. kicks: a route closed, a route opened around a left-out visit, or both,
//     each followed by a short annealing (kPkIters iterations from a mid
//     temperature) that rebuilds the area and refills the other routes. Only
//     then is the cost compared with the solution before the kick (annealing
//     acceptance at a low temperature). About 1000 kicks per minute with 400
//     visits.
// ORT_PK=0 turns it off; ORT_PK_STAT=1 prints the kicks to stderr.
  static constexpr double kPkPre = 0.05;
  // Share of the main run: at least kPkMain and kPkPerVisit iterations per
  // visit. Above kPkMainMax the time is too short for kicks (400 visits: about
  // 3 s; pairs: over 60 s): plain Run instead.
  static constexpr double kPkMain = 0.4, kPkMainMax = 0.6, kPkPerVisit = 2000;
  static constexpr double kPkIters = 9000, kPkMinKicks = 50;  // per kick; at least
  static constexpr double kPkMinOut = 0.02;  // share of the visits left out
  static constexpr double kPkFocus = 0.7;    // ruins started near the kick
  enum { kPkClose, kPkOpen, kPkNear, kPkAny };  // kNear: next to each other
  int pk_n_[4] = {}, pk_w_[4] = {};

  // Temperature at x in [0, 1] of the schedule (0: first, 1: last).
  double PkTemp(double x) const { return cfg_.t0 * std::pow(cfg_.tf / cfg_.t0, x); }

  bool PkOn(absl::Duration limit) const {
    // Pairs: the kicks never paid off, the first annealing would be lost.
    if (pd_ || limit <= absl::ZeroDuration()) return false;
    if (!op_on_ || !PopSupported() || limit == absl::InfiniteDuration()) return false;
    // Features whose optional visits are not customers, or with caches that
    // Init does not reset: not tried.
    if (rg_on_ || d_.stock || xc_on_ || xl_on_ || md_on_ || dep_on_ || tdt_on_ || wa_on_) return false;
    const char* e = std::getenv("ORT_PK");
    return e == nullptr || std::atoi(e) != 0;
  }

  // Changes the routes *s (a copy of the current ones); px_focus_: visits
  // around the change. False if this kick is not possible.
  bool PkKick(int kind, std::vector<std::vector<int>>* s) {
    px_focus_.clear();
    if (active_.empty() || (kind != kPkClose && unserved_.empty())) return false;
    int free_v = -1;
    for (const std::vector<int>& e : empties_) {
      if (!e.empty() && (free_v < 0 || RandInt(2) == 0)) free_v = e[0];
    }
    int u = 0;
    if (kind != kPkClose) {
      u = unserved_[RandInt(unserved_.size())];
      if (pd_ && d_.sibling[u] != 0 && d_.pd_role[u] != 1) u = d_.sibling[u];
    }
    if (kind != kPkOpen) {
      int v = active_[RandInt(active_.size())];
      if (kind == kPkNear) {
        for (const int c : d_.neighbors[u]) {
          if (route_of_[c] >= 0) { v = route_of_[c]; break; }
        }
      }
      px_focus_ = (*s)[v];
      (*s)[v].clear();
      if (free_v < 0) free_v = v;
    }
    if (kind == kPkClose) return true;
    if (free_v < 0 || (kind == kPkOpen && used_ >= max_routes_)) return false;
    // The new route starts with u alone; Init and the annealing fill it.
    if (d_.has_allowed && !((d_.class_mask[u] >> d_.md.vbit[free_v]) & 1)) return false;
    (*s)[free_v] = {u};
    if (pd_ && d_.sibling[u] != 0) (*s)[free_v].push_back(d_.sibling[u]);
    px_focus_.push_back(u);
    const int near = std::min<int>(20, d_.neighbors[u].size());
    px_focus_.insert(px_focus_.end(), d_.neighbors[u].begin(), d_.neighbors[u].begin() + near);
    return true;
  }

  // Kind of the next kick: the more often it improved, the more often tried.
  int PkPick() {
    double w[4], sum = 0;
    for (int k = 0; k < 4; ++k) sum += w[k] = (pk_w_[k] + 2.0) / (pk_n_[k] + 30.0);
    double x = Uniform() * sum;
    for (int k = 0; k < 3; ++k) {
      if ((x -= w[k]) <= 0) return k;
    }
    return 3;
  }
  // Acceptance temperature: the lower quartile of the last cost increases
  // (the model's own scale: many kicks are far worse and say nothing).
  double PkAccept(double up) {
    if (up > 0) {
      if (pk_up_.size() < 64) {
        pk_up_.push_back(up);
      } else {
        pk_up_[pk_at_++ % 64] = up;
      }
    }
    if (pk_up_.size() < 8) return 0;
    std::vector<double> x = pk_up_;
    std::nth_element(x.begin(), x.begin() + x.size() / 4, x.end());
    return x[x.size() / 4];
  }

  // Search entry when PkOn (hook in PopRun).
  void PkRun(absl::Duration limit, const std::function<bool(int64_t, int64_t)>& poll) {
    const absl::Time start = absl::Now();
    const auto spent = [&]() { return absl::FDivDuration(absl::Now() - start, limit); };
    double main = 0;  // share of the main run (0: not known yet)
    const auto main_share = [&]() {
      const double total = static_cast<double>(std::max<int64_t>(1, iterations_)) / spent();
      return std::max(kPkMain, kPkPerVisit * d_.m / total);
    };
    const std::function<bool(int64_t, int64_t)> wrap = [&](int64_t, int64_t it) {
      PopNoteBest();
      if (poll && !poll(pop_gcost_, it)) pop_stop_ = true;
      if (main == 0 && spent() > 0.2 * kPkPre && main_share() > 1.5 * kPkMainMax) return false;  // far too slow
      return !pop_stop_;
    };
    // The time left may be negative: the clock is read again after spent() < 1.
    const auto anneal = [&](absl::Duration d, double from, double to) {
      if (d <= absl::ZeroDuration()) return;
      pop_t0_ = PkTemp(from);
      pop_tf_ = PkTemp(to);
      Run(d, wrap);
      PopNoteBest();
    };
    pop_on_ = true;  // best_routes(), best_cost(): pop_gseq_, pop_gcost_
    pop_gcost_ = best_cost_;
    pop_gseq_ = best_seq_;
    std::vector<std::vector<int>> cur = seq_, next;
    anneal(limit * kPkPre, 0, 1);
    int served = 0;
    for (const std::vector<int>& r : best_seq_) served += r.size();
    const absl::Duration per = (absl::Now() - start) / static_cast<double>(std::max<int64_t>(1, iterations_));
    const double total = absl::FDivDuration(limit, per);  // iterations
    main = main_share();
    const double iters = std::min(kPkIters, total * (1 - kPkPre - main) / kPkMinKicks);
    const bool kicks = d_.m - served >= kPkMinOut * d_.m && main <= kPkMainMax && iters >= 256;
    if (!pop_stop_ && Init(cur)) {
      anneal(kicks ? limit * main : limit * (1 - spent()), 0, 1);
    }
    const int64_t main_cost = pop_gcost_;
    int64_t cur_cost = pop_gcost_;
    cur = pop_gseq_;
    op_late_ = true;
    px_focus_p_ = kPkFocus;
    bool back = false;
    int failed = 0;  // kicks in a row
    double done = 0;  // share of the kicks' time
    while (kicks && !pop_stop_ && spent() < 1) {
      px_focus_.clear();
      if (!back && done >= kPkBack) {
        back = true;
        cur = pop_gseq_;
        cur_cost = pop_gcost_;
      }
      if (!Init(cur)) break;
      PopNoteBest();
      next = seq_;
      const int kind = PkPick();
      if (!PkKick(kind, &next) || !Init(next) || !PopRoutesOk()) {
        ++pk_fail_;
        if (++failed > 1000) break;
        continue;
      }
      failed = 0;
      anneal(std::min(per * iters, limit * (1 - spent())), kPkFrom, kPkTo);
      ++pk_n_[kind];
      done = std::clamp((spent() - kPkPre - main) / (1 - kPkPre - main), 0.0, 1.0);
      const double up = static_cast<double>(best_cost_ - cur_cost);
      if (up < -PkAccept(up) * std::pow(kPkCool, done) * std::log(Uniform())) {
        pk_w_[kind] += up < 0;
        cur_cost = best_cost_;
        cur = best_seq_;
      }
    }
    px_focus_.clear();
    if (!pop_stop_ && spent() < 1 && Init(pop_gseq_)) {  // no kick possible
      anneal(limit * (1 - spent()), kPkFrom, 1);
    }
    if (std::getenv("ORT_PK_STAT") != nullptr) {
      fprintf(stderr, "fastils kicks: main %lld end %lld iters %lld fail %d; better/tried close %d/%d open %d/%d near %d/%d any %d/%d\n",
              static_cast<long long>(main_cost), static_cast<long long>(pop_gcost_),
              static_cast<long long>(iterations_), pk_fail_, pk_w_[0], pk_n_[0],
              pk_w_[1], pk_n_[1], pk_w_[2], pk_n_[2], pk_w_[3], pk_n_[3]);
    }
    best_cost_ = pop_gcost_;
    best_seq_ = pop_gseq_;
  }
  static constexpr double kPkFrom = 0.4, kPkTo = 0.8;  // schedule of a kick
  static constexpr double kPkCool = 0.15;  // last / first acceptance temperature
  static constexpr double kPkBack = 0.7;   // share of the kicks before the return to the best
  std::vector<double> pk_up_;
  int pk_at_ = 0;
  int pk_fail_ = 0;

