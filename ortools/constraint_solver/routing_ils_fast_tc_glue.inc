// Fragment of RoutingModel::SolveWithIlsFastPath (textual include in the body of
// the function): [d27d] 2E-VRP models are solved by TcSolve alone, before
// anything that reads the arcs of all pairs of visits. No search and no
// propagation of the CP solver: the plan is checked by TcVerify (data read) and
// FastIlsTcAudit (model), then written into an Assignment. Refused: the rest of
// the function, as without this.
FastIlsTcNote tc_note(this);
if (FastIlsTcWanted(*this)) {
  const absl::Time tc_begin = absl::Now();
  const bool tc_stops = FastIlsTcStopsEarly(*this, parameters);
  const absl::Duration tc_total = tc_stops && !parameters.has_time_limit()
                                      ? FastIlsTcStopLimit(*this)
                                      : FastIlsAutoTime(*this, parameters);
  const auto tc_left = [&]() { return tc_total - elapsed(); };
  const std::unique_ptr<FastIlsTc> tc =
      FastIlsTcRead(*this, absl::Now() + 0.95 * tc_left(), extra_intervals_, assignments,
                    &interrupt_cp_);
  FastIlsTcWriter tc_writer(*tc, extra_vars_, extra_intervals_);
  if (tc->why.empty()) tc->why = tc_writer.Unknown();
  std::vector<SearchMonitor*> tc_mine;
  for (int i = 0; i < static_cast<int>(monitors_.size()); ++i) {
    if (i < monitors_before_setup_ || i >= monitors_after_setup_) tc_mine.push_back(monitors_[i]);
  }
  const FastIlsTcMonitors tc_monitors = FastIlsTcSortMonitors(
      *this, tc_mine, at_solution_monitors_,
      !kFastIlsTcOwnList<RoutingModel> && !restore_dimension_values_reset_callbacks_.empty());
  if (tc_monitors.others) tc->Fail("search monitor of the user");
  FastIlsTcDump(*tc);
  const absl::Duration tc_read = absl::Now() - tc_begin;
  int64_t tc_told = FastIlsTcTeller::kNone;  // cost of the last solution told
  // What is returned, in every case: the values are checked already.
  const auto tc_return = [&](Assignment* found, bool partial = false) {
    bool finish = false;
    if (!tc_monitors.calls.empty() && found->ObjectiveValue() < tc_told &&
        !FastIlsTcCallAtSolution(*this, found, tc_monitors.calls, &finish)) {
      LOG(WARNING) << "Fast ILS, 2E-VRP: AtSolution callbacks not called.";
    }
    status_ = partial ? RoutingSearchStatus::ROUTING_PARTIAL_SUCCESS_LOCAL_OPTIMUM_NOT_REACHED
                      : RoutingSearchStatus::ROUTING_SUCCESS;
    if (solutions != nullptr) solutions->assign(1, found);
    return found;
  };
  const auto tc_nothing = [&]() {
    return tc_monitors.others ? nullptr : FastIlsTcNothing(*tc, &tc_writer);
  };
  if (!tc->why.empty()) {
    if (tc->late && !tc_monitors.others) {
      // No time to read it all: a solution given by the user is still checked.
      Assignment* found = FastIlsTcKept(*tc, assignments, &tc_writer);
      if (found == nullptr) found = tc_nothing();
      if (found != nullptr) {
        log("2E-VRP model", tc->stopped ? "stopped while it was read, the best plan known is returned"
                                        : "no time to read it, the best plan known is returned");
        tc_note.Set(tc->why + ", the best plan known is returned");
        return tc_return(found, true);
      }
    }
    tc_note.Set(tc->why, /*refused=*/!tc->late);
    if (tc->late) {  // the other ways, that of the solver too, take longer
      state.failure = FastIlsFailure::kNoFirstSolution;
      status_ = tc->stopped ? RoutingSearchStatus::ROUTING_FAIL
                            : RoutingSearchStatus::ROUTING_FAIL_TIMEOUT;
      LOG(ERROR) << "Fast ILS, 2E-VRP, no solution returned: " << tc->why;
      return nullptr;
    }
  } else if (tc->visits.empty()) {
    if (Assignment* const found = tc_nothing()) {
      log("2E-VRP model", "nothing that can be served");
      return tc_return(found);
    }
    tc_note.Set("no visit can be served, and some must be");
  } else {
    log("2E-VRP model", "accepted");
#include "ortools/constraint_solver/routing_ils_fast_tc_run.inc"  // [d27d]
  }
}
