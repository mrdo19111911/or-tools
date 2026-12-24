// Fragment of routing.cc (textual include): [d25m] first solution of the
// original search, given to the fast path (routing_ils_fast_auto.inc). The
// original search only propagates bounds on variables that are not in the
// finalizer (user constraints on cumuls), so its routes may have no schedule:
// same check as the ILS loop ([d25i], routing_ils_slow_guard.inc).
//
// False if it is proven that the routes of *solution have no schedule. Else
// *solution is a copy, completed with the schedule if one was found within the
// time limit of `parameters` (the time left).
bool FastIlsPlainOk(RoutingModel* model, const Assignment** solution,
                    const RoutingSearchParameters& parameters) {
  Solver* const solver = model->solver();
  Assignment* checked = solver->MakeAssignment(*solution);
  const absl::Duration time =
      std::min(IlsSlowGuardTime(parameters),
               std::max(absl::Milliseconds(20), GetTimeLimit(parameters)));
  IlsSlowGuard guard(true, model, model->CreateSolutionFinalizer(parameters),
                     model->collect_one_assignment_, model->limit_, time,
                     model->extra_vars_);
  if (guard.Check(&checked, /*finalized=*/true) == IlsSlowGuard::kInfeasible) {
    return false;
  }
  *solution = solver->MakeAssignment(checked);
  return true;
}
