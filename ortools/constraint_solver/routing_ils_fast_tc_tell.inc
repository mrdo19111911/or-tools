// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the limits of the
// user, and the solutions told to the user on the way (AddAtSolutionCallback), as
// the solver does: each one cheaper than the last, until a callback asks for the
// end (Solver::FinishCurrentSearch) or a limit on the number of solutions is
// reached.
namespace {

class FastIlsTcTeller {
 public:
  // solution_limit: of the parameters; without a callback it counts iterations.
  FastIlsTcTeller(const RoutingModel& model, const FastIlsTcWriter& writer,
                  const FastIlsTcMonitors& monitors, int64_t solution_limit)
      : model_(model), writer_(writer), monitors_(monitors) {
    if (!monitors.calls.empty()) most_ = solution_limit;
    for (SearchLimit* const limit : monitors.limits) {
      limit->Init();  // as at the start of a search
      const RegularLimit* const r = dynamic_cast<RegularLimit*>(limit);
      if (r == nullptr) continue;
      most_ = std::min(most_, r->solutions());
      tries_ = std::min({tries_, r->failures(), r->branches()});
    }
  }

  // Whether solutions are told or counted at all.
  bool on() const { return !monitors_.calls.empty() || most_ < kNone; }
  // The user has taken the last one: it is the one to return.
  bool done() const { return done_; }
  int64_t count() const { return count_; }
  int64_t cost() const { return cost_; }  // of the last one, kNone: none

  // Whether a limit of the user stops the search. iters: 0 if there is no solution.
  bool Limited(int64_t iters) const {
    bool stop = iters > 0 && iters >= tries_;
    for (SearchLimit* const limit : monitors_.limits) stop |= limit->Check();
    return stop;
  }

  // False: some variable refuses its value, the callbacks were not called.
  bool Tell(const FastIlsTcPlan& plan, int64_t cost) {
    if (!monitors_.calls.empty()) {
      std::string error;
      auto a = std::make_unique<Assignment>(model_.solver());
      if (writer_.Write(plan, cost, &error, a.get()) == nullptr ||
          !FastIlsTcCallAtSolution(model_, a.get(), monitors_.calls, &done_)) {
        return false;
      }
      last_ = std::move(a);
    }
    cost_ = cost;
    done_ |= ++count_ >= most_;
    return true;
  }

  // The last one told, if callbacks were called with it.
  std::unique_ptr<Assignment> TakeLast() { return std::move(last_); }

  static constexpr int64_t kNone = std::numeric_limits<int64_t>::max();

 private:
  const RoutingModel& model_;
  const FastIlsTcWriter& writer_;
  const FastIlsTcMonitors& monitors_;
  int64_t most_ = kNone;   // solutions
  int64_t tries_ = kNone;  // a failure or a branch of the solver: an iteration
  bool done_ = false;
  int64_t count_ = 0, cost_ = kNone;
  std::unique_ptr<Assignment> last_;
};

}  // namespace
