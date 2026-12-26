// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: one search after
// the other (FastIlsTcSearch), the plan of each one checked against the model, the
// best one kept. Which searches, and for how long: _stages.inc, _rounds.inc.
namespace {

struct FastIlsTcCall {  // of SolveWithIlsFastPath, what the searches need of it
  const RoutingModel& model;
  const FastIlsTc& m;
  const FastIlsTcWriter& writer;
  const FastIlsTcMonitors& monitors;
  int64_t solution_limit;
  const std::atomic<bool>& interrupted;
  uint64_t seed;
  bool stops;  // the search ends by itself, not at the limit
  bool strict;
  FastIlsProgressCallback progress;
  int64_t* iterations;  // told to the user
};

// Part of the problem to search in; default: all of it.
struct FastIlsTcPart {
  const TcData* ways = nullptr;  // data with fewer ways for the orders
  std::vector<int> fleet = {};   // these vehicles only
  std::vector<int> orders = {};  // `ways` has these orders only
};

class FastIlsTcSearcher {
 public:
  FastIlsTcSearcher(const FastIlsTcCall& call, FastIlsTcBest start)
      : call_(call), m_(call.m), best_(std::move(start)), start_(absl::Now()),
        last_(start_ - absl::Seconds(1)),
        teller_(call.model, call.writer, call.monitors, call.solution_limit) {
    sink_.take = [this](const TcSolution& found) { return Take(found); };
    if (best_.given && teller_.on()) {  // what the user gave is the first solution
      Tell(best_.plan, best_.s.cost);
      sink_.below = best_.s.cost;
    }
  }
  FastIlsTcSearcher(const FastIlsTcSearcher&) = delete;

  // Searches for `seconds`, from `start` if there is one, and keeps what is better.
  // seen(): what was found. round: 0 for the main search. After false nothing
  // more is to be done: stopped, or the search and the model do not agree.
  bool Search(double seconds, const TcSolution* start, int round,
              const FastIlsTcPart& part = FastIlsTcPart()) {
    part_ = &part;
    wrong_ = !Agrees(Found(seconds, start, round));
    part_ = nullptr;
    return !wrong_ && !stop_;
  }

  const FastIlsTcBest& best() const { return best_; }
  const FastIlsTcBest& seen() const { return seen_; }
  bool wrong() const { return wrong_; }
  bool stopped() const { return stop_; }
  bool over() const { return wrong_ || stop_; }
  const std::string& error() const { return error_; }
  int64_t iters() const { return iters_; }
  FastIlsTcTeller& teller() { return teller_; }
  double Seconds() const { return absl::ToDoubleSeconds(absl::Now() - start_); }
  absl::Duration telling() const { return absl::FromChrono(tell_time_); }

  // A plan that was found in a part of the problem.
  void Keep(FastIlsTcBest x) { best_ = std::move(x); }
  // Whether the limit on solutions has stopped the search.
  bool counted() const { return counted_; }
  // It may go on: that limit counts only from so many iterations on.
  void CountFrom(int64_t iters) {
    least_ = iters;
    stop_ = counted_ = false;
  }

  // The costs reported on the way may be estimates: the last one is exact.
  void ReportBest() const {
    if (best_.s.cost != reported_ && call_.progress && !stop_) {
      call_.progress(best_.s.cost, iters_, Seconds());
    }
  }

 private:
  static constexpr int64_t kNone = std::numeric_limits<int64_t>::max();

  TcSolution Found(double seconds, const TcSolution* start, int round) {
    seen_ = FastIlsTcBest();
    TcParams p;
    p.seconds = seconds;
    p.sink = teller_.on() && part_->orders.empty() ? &sink_ : nullptr;
    p.seed = call_.seed + round;
    if (const auto steps = FastIlsTcFixedSteps()) p.max_iters = round > 0 ? 100 : *steps;
    TcSolution s = FastIlsTcSearch(
        part_->ways != nullptr      ? *part_->ways
        : part_->fleet.empty()      ? m_.d
                                    : FastIlsTcFleet(m_.d, part_->fleet),
        p, round > 0 && !call_.stops, start,
        [this](int64_t cost, int64_t iters) { return Poll(cost, iters_ + iters); });
    *call_.iterations = iters_ += s.iters;
    Name(&s);
    return s;
  }

  // Vehicles and orders as in the model.
  void Name(TcSolution* s) const {
    if (!part_->fleet.empty()) {
      for (TcRoute& r : s->routes) r.vehicle = part_->fleet[r.vehicle];
    }
    if (!part_->orders.empty()) FastIlsTcWithAll(m_.d, part_->orders, s);
  }

  // Called by the search now and then; false: it stops. cost kNone: no solution.
  bool Poll(int64_t cost, int64_t iters) {
    const bool some = cost < kNone && part_->orders.empty();
    stop_ |= call_.interrupted || teller_.Limited(some ? iters : 0);
    // Each iteration is a solution, the first one included.
    if (some && iters >= least_ && iters + 1 >= call_.solution_limit) stop_ = counted_ = true;
    const absl::Time now = absl::Now();
    if (some && cost < reported_ && now - last_ >= absl::Milliseconds(200)) {
      last_ = now;
      reported_ = cost;
      if (call_.progress &&
          !call_.progress(cost, iters, absl::ToDoubleSeconds(now - start_))) {
        stop_ = true;
      }
    }
    return !stop_;
  }

  // Checks what a search found and keeps it. False: it breaks the model, see error().
  bool Agrees(TcSolution s) {
    if (teller_.done()) {  // the last solution told is the one to return
      error_.clear();
      return true;
    }
    if (s.status != "ok") {
      if (!best_.given) error_ = s.status;
      return true;
    }
    FastIlsTcBest x;
    int64_t cost = s.cost;
    error_ = TcVerify(m_.d, s);
    if (!error_.empty()) {
      error_ = "the plan of the search breaks a rule: " + error_;
    } else {
      cost = FastIlsTcCheck(m_, s, &x.plan, &error_);
    }
    if (!error_.empty() && m_.points) {  // the search does not know this rule
      std::string error;
      TcSolution timed = s;
      if (FastIlsTcSchedule(m_.d, &timed, true).Run()) {
        timed.cost = FastIlsTcCheck(m_, timed, &x.plan, &error);
        if (error.empty()) {
          error_.clear();
          cost = timed.cost;
          s = std::move(timed);
        }
      }
    }
    if (error_.empty() && cost != s.cost) {
      error_ = absl::StrCat("objective of the model ", cost, ", of the search ", s.cost);
    }
    if (!error_.empty()) return false;
    x.s = std::move(s);
    x.given = true;
    seen_ = x;
    if (part_->orders.empty() && (!best_.given || x.s.cost < best_.s.cost)) best_ = std::move(x);
    return true;
  }

  bool Tell(const FastIlsTcPlan& plan, int64_t cost) {
    const bool told = teller_.Tell(plan, cost);
    stop_ |= teller_.done();
    return told;
  }

  // A better solution on the way. False: the search stops.
  bool Take(const TcSolution& found) {
    const auto from = TcSink::Clock::now();
    FastIlsTcBest x;
    x.s = found;
    Name(&x.s);
    std::string error;
    x.s.cost = FastIlsTcCheck(m_, x.s, &x.plan, &error);
    if (!error.empty() && m_.points && FastIlsTcSchedule(m_.d, &x.s, true).Run()) {
      x.s.cost = FastIlsTcCheck(m_, x.s, &x.plan, &error);
    }
    if (error.empty() && (!best_.given || x.s.cost < best_.s.cost) &&
        TcVerify(m_.d, x.s).empty() && Tell(x.plan, x.s.cost)) {
      x.given = true;
      x.s.status = "ok";
      best_ = std::move(x);
    }
    // The first ones at once if that is quick, then few: a tenth of the time at most.
    const auto now = TcSink::Clock::now();
    tell_time_ += now - from;
    if (teller_.count() >= 10 || tell_time_ > std::chrono::milliseconds(20)) {
      sink_.next = now + std::max<TcSink::Clock::duration>(std::chrono::milliseconds(30),
                                                           9 * (now - from));
    }
    return !stop_;
  }

  const FastIlsTcCall& call_;
  const FastIlsTc& m_;
  FastIlsTcBest best_, seen_;
  const absl::Time start_;
  absl::Time last_;           // when progress was reported
  int64_t reported_ = kNone;  // its cost
  FastIlsTcTeller teller_;
  TcSink sink_;
  TcSink::Clock::duration tell_time_{};
  const FastIlsTcPart* part_ = nullptr;  // during Search
  bool stop_ = false, wrong_ = false, counted_ = false;
  int64_t iters_ = 0;
  int64_t least_ = 0;  // iterations before the limit on solutions counts
  std::string error_ = "no time left to start the search";
};

}  // namespace
