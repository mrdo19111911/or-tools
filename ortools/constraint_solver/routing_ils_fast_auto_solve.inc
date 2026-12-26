// Fragment of routing_ils.cc (textual include): RoutingModel::
// SolveWithIlsFastPath ([d25a], rewritten by [d25m]).
//
// Without the strict mode, a model solved by the original search within the
// time limit is solved here too: the first solution of the original search is
// looked for before anything that takes time (reading all the arcs, own
// strategies), and is the one returned if the fast path fails.
const Assignment* RoutingModel::SolveWithIlsFastPath(
    const std::vector<const Assignment*>& assignments,
    const RoutingSearchParameters& parameters,
    std::vector<const Assignment*>* solutions) {
  const int64_t start_ms = solver_->wall_time();
  const auto elapsed = [this, start_ms]() {
    return absl::Milliseconds(solver_->wall_time() - start_ms);
  };
  // `p` with the time left; false if none.
  const auto spend = [&](RoutingSearchParameters* p) {
    return FastIlsSpendTime(elapsed(), p);
  };
  const auto log = [&](const char* what, const char* result) {
    if (std::getenv("ORT_ILS_FAST_WHY") == nullptr) return;
    fprintf(stderr, "fastils %s: %s at %lld ms\n", what, result,
            static_cast<long long>(absl::ToInt64Milliseconds(elapsed())));
  };
  const bool strict = FastIlsStrict(*this);
  FastIlsModelState& state = FastIlsState(this);
  // The original search, exactly as without the fast path.
  const auto original = [&](const std::vector<const Assignment*>& from,
                            const RoutingSearchParameters& p,
                            std::vector<const Assignment*>* out) {
    ils_fast_path_ = false;
    const Assignment* const found =
        SolveFromAssignmentsWithParameters(from, p, out);
    ils_fast_path_ = true;
    return found;
  };
  FastIlsSetReason(*this, FastIlsFailure::kNone, "");
  ils_iterations_ = 0;
  if (solutions != nullptr) solutions->clear();
  // Closed with the user's parameters: a refused model is then solved exactly
  // as without the fast path.
  if (FindErrorInRoutingSearchParameters(parameters).empty()) {
    QuietCloseModelWithParameters(parameters);
  }
  if (!closed_ || status_ == RoutingSearchStatus::ROUTING_INVALID) {
    FastIlsSetReason(*this, FastIlsFailure::kRefused,
                     "invalid search parameters");
    return original(assignments, parameters, solutions);  // reports the error
  }
#include "ortools/constraint_solver/routing_ils_fast_tc_glue.inc"  // [d27d]
  const FastIlsArcMemo memo(this);
  const absl::Duration total = FastIlsAutoTime(*this, parameters);
  const auto time_left = [&]() { return total - elapsed(); };
  const Assignment* solution = nullptr;
  const Assignment* plain = nullptr;  // first solution of the original search
  bool plain_ok = true;               // false: it has no schedule
  bool plain_done = false, accepted = false;
  // `parameters`, with a time limit if the fast path is used.
  const auto left_parameters = [&](RoutingSearchParameters* p) {
    *p = parameters;
    if (accepted) *p->mutable_time_limit() = FastIlsTimeProto(total);
    return spend(p);
  };
  // Flow of matching models, all visits left out, strategy of the user, small
  // CP-SAT; or the given assignments.
  const auto find_plain = [&](absl::Time deadline) {
    RoutingSearchParameters p;
    if (!left_parameters(&p)) return;
    plain_done = true;
    if (deadline - absl::Now() < 0.99 * time_left()) {
      *p.mutable_time_limit() =
          FastIlsTimeProto(std::max(absl::ZeroDuration(), deadline - absl::Now()));
    }
    p.set_solution_limit(1);
    p.set_secondary_ls_time_limit_ratio(0);
    plain = original(assignments, p, nullptr);
    log("first solution of the original search",
        plain != nullptr ? "found" : "none");
  };
  bool use = true;  // the fast path
  const absl::Duration read = memo.ReadTime();
  if (!strict && read > 0.02 * total) {  // else the checks take no time
    // `read` is only an estimate: when in doubt the arcs are read, until a
    // deadline (Gate, BuildFastIlsData).
    use = read <= 2 * total;
    if (use) {
      find_plain(absl::InfiniteFuture());
      use = memo.ReadTime() <= 2 * time_left();
    }
    if (!use) {
      FastIlsSetReason(*this, FastIlsFailure::kNoFirstSolution,
                       "no time left to read the arc costs");
    }
  }
  if (use) {
    accepted = memo.Gate(*this, absl::Now() + 0.7 * time_left());
    log("model", accepted ? "accepted" : "refused");
  }
  if (accepted) {
    state.auto_solve = state.accepted = true;
    const RoutingSearchParameters filled =
        FastIlsAutoParameters(*this, parameters);
    const auto run = [&](const Assignment* initial,
                         FirstSolutionStrategy::Value first) {
      RoutingSearchParameters p = filled;
      if (!spend(&p)) return false;
      p.set_first_solution_strategy(first);
      status_ = RoutingSearchStatus::ROUTING_NOT_SOLVED;
      solution = SolveFromAssignmentWithIteratedLocalSearch(initial, p);
      log(initial != nullptr
              ? "from a solution"
              : FirstSolutionStrategy::Value_Name(first).c_str(),
          solution != nullptr ? "solved" : state.reason.c_str());
      // Goes on (other strategy) only if the first solution is the problem.
      return solution == nullptr && !interrupt_cp_ &&
             (state.failure == FastIlsFailure::kNoFirstSolution ||
              state.failure == FastIlsFailure::kFirstRefused);
    };
    const FirstSolutionStrategy::Value first = filled.first_solution_strategy();
    const auto run_plain = [&](absl::Time deadline) {
      if (!plain_done) find_plain(deadline);
      if (plain == nullptr) {
        FastIlsSetReason(*this, FastIlsFailure::kNoFirstSolution,
                         "no first solution found");
        return !interrupt_cp_ &&
               status_ != RoutingSearchStatus::ROUTING_INFEASIBLE;
      }
      // No schedule: only given to the fast path (its search may repair the
      // routes), never returned.
      RoutingSearchParameters check;
      left_parameters(&check);
      plain_ok = FastIlsPlainOk(this, &plain, check);
      run(plain, first);
      return false;
    };
    if (plain != nullptr ||
        std::any_of(assignments.begin(), assignments.end(),
                    [](const Assignment* a) { return a != nullptr; })) {
      bool go_on = run_plain(absl::InfiniteFuture());
      for (const Assignment* const initial : assignments) {
        if (initial != nullptr && go_on) go_on = run(initial, first);
      }
    } else {
      std::vector<FirstSolutionStrategy::Value> strategies = {first};
      for (const auto other :
           {FirstSolutionStrategy::LOCAL_CHEAPEST_INSERTION,
            FirstSolutionStrategy::PARALLEL_CHEAPEST_INSERTION,
            FirstSolutionStrategy::PATH_CHEAPEST_ARC}) {
        if (other != first) strategies.push_back(other);
      }
      FastIlsFindFirst(  // routing_ils_fast_auto_first.inc
          strategies, strict, !plain_done && Size() <= kFastIlsQuickFirst,
          absl::Now() + time_left(), &state,
          [&](FirstSolutionStrategy::Value s) { return run(nullptr, s); },
          run_plain);
    }
    state.auto_solve = state.accepted = false;
  }
  if (!strict && solution == nullptr && !plain_ok) {
    state.reason += "; the first solution of the original search has no schedule";
    status_ = RoutingSearchStatus::ROUTING_FAIL;
    return nullptr;
  }
  if (!strict && solution == nullptr && plain != nullptr) {
    // The original search goes on from its first solution.
    RoutingSearchParameters rest;
    if (left_parameters(&rest)) {
      solution = original({plain}, rest, accepted ? nullptr : solutions);
      if (solution != nullptr && !accepted) return solution;
    }
    if (solution != nullptr) {
      left_parameters(&rest);
      if (!FastIlsPlainOk(this, &solution, rest)) solution = nullptr;
    }
    if (solution == nullptr) solution = plain;
  }
  if (solution != nullptr) {
    status_ = RoutingSearchStatus::ROUTING_SUCCESS;
    const Assignment* const copy = solver_->MakeAssignment(solution);
    if (solutions != nullptr) solutions->assign(1, copy);
    return copy;
  }
  RoutingSearchParameters rest = parameters;
  const bool some_time = spend(&rest);
  if (!strict) {
    // Refused at once: the time spent is that of closing the model, which the
    // original search counts too.
    return original(assignments, rest, solutions);
  }
  if (!solver_->CheckConstraint(solver_->MakeTrueConstraint())) {  // proven
    status_ = RoutingSearchStatus::ROUTING_INFEASIBLE;
    state.reason = absl::StrCat("the model is infeasible (root propagation)",
                                state.reason.empty() ? "" : "; ", state.reason);
  } else if (state.failure != FastIlsFailure::kNone &&
             state.failure != FastIlsFailure::kNoFirstSolution) {
    status_ = RoutingSearchStatus::ROUTING_NOT_SOLVED;
  } else {
    status_ = some_time ? RoutingSearchStatus::ROUTING_FAIL
                        : RoutingSearchStatus::ROUTING_FAIL_TIMEOUT;
    if (state.reason.empty()) state.reason = "no time left to start the search";
  }
  LOG(ERROR) << "Fast ILS strict mode, no solution returned: " << state.reason;
  return nullptr;
}
