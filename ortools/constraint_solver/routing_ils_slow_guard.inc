// Fragment of routing.cc (textual include): [d25i] check of the solutions kept
// by the CP-based ILS loop, when SetIlsFastPath(true) fell back to it.
//
// OR-Tools 9.15 collects the outcome of ruin & recreate without running the
// solution finalizer: only NextVar is assigned, everything else is a domain
// left by propagation. The objective read from it is a lower bound (time and
// span costs), and the routes may have no schedule at all (breaks, constraints
// between cumuls or slacks). With SetIlsFastPath(false) the loop is unchanged.
namespace {

// Assigns the variables in the given order, each to its smallest value, except
// the first `num_max` ones: to their largest value. A complete search.
class IlsScheduleBuilder : public DecisionBuilder {
 public:
  Decision* Next(Solver* const solver) override {
    if (!posted_.Switched()) {
      posted_.Switch(solver);
      for (const auto& [pickup, delivery, limit] : limits) {
        solver->AddConstraint(solver->MakeLessOrEqual(
            solver->MakeDifference(delivery, pickup), limit));
      }
    }
    int i = first_.Value();
    while (i < static_cast<int>(vars.size()) && vars[i]->Bound()) ++i;
    first_.SetValue(solver, i);
    if (i >= static_cast<int>(vars.size())) return nullptr;
    return solver->MakeAssignVariableValue(
        vars[i], i < num_max ? vars[i]->Max() : vars[i]->Min());
  }

  std::vector<IntVar*> vars;
  int num_max = 0;
  // delivery - pickup <= limit: the model only gives the pickup to delivery
  // limits to its filters and dimension optimizers, not to the CP solver.
  std::vector<std::tuple<IntVar*, IntVar*, int64_t>> limits;

 private:
  RevSwitch posted_;
  Rev<int> first_{0};
};

class IlsSlowGuard {
 public:
  enum Verdict { kValid, kUnknown, kInfeasible };

  // `on` false: Check always answers kValid, nothing is built.
  // `finalizer` as in RoutingModel::CreateSolutionFinalizer; `limit` is the
  // limit of the model (the dimension optimizers read their time from it).
  // `time` bounds one search; at most three are run by a check.
  IlsSlowGuard(bool on, RoutingModel* model, DecisionBuilder* finalizer,
               SolutionCollector* collector, RegularLimit* limit,
               absl::Duration time, const std::vector<IntVar*>& extra_vars)
      : on_(on),
        model_(model),
        solver_(model->solver()),
        collector_(collector),
        limit_(limit),
        time_(time),
        extra_vars_(extra_vars) {
    if (!on) return;
    // Models for which bounds propagated on the routes do not prove that a
    // schedule exists: the schedule is then searched for.
    search_ = FastIlsHasUserConstraints(*model) ||
              !model->GetResourceGroups().empty();
    for (const RoutingDimension* const dim : model->GetDimensions()) {
      search_ |= dim->HasBreakConstraints() ||
                 dim->HasPickupToDeliveryLimits() ||
                 dim->base_dimension() != nullptr;
      for (int v = 0; v < model->vehicles(); ++v) {
        search_ |= dim->vehicle_to_cumul_dependent_class(v) != -1;
      }
    }
    routes_ = solver_->MakeAssignment();
    routes_->Add(model->Nexts());
    DecisionBuilder* const restore = solver_->MakeRestoreAssignment(routes_);
    if (!search_) {
      steps_ = {solver_->Compose(restore, finalizer)};
      return;
    }
    schedule_ = solver_->RevAlloc(new IlsScheduleBuilder());
    // The finalizer may miss schedules: it follows the dimension optimizers,
    // which ignore user constraints.
    steps_ = {solver_->Compose(restore, finalizer, schedule_),
              solver_->Compose(restore, schedule_)};
    cumuls_ = solver_->MakeAssignment();
    for (const RoutingDimension* const dim : model->GetDimensions()) {
      cumuls_->Add(dim->cumuls());
    }
    keep_ = solver_->Compose(solver_->MakeRestoreAssignment(cumuls_), restore,
                             schedule_);
  }

  // ORT_ILS_FAST_WHY=1: number of checks per verdict and their total time.
  ~IlsSlowGuard() {
    if (!on_ || std::getenv("ORT_ILS_FAST_WHY") == nullptr) return;
    fprintf(stderr,
            "fastils slow loop: %d solutions with a schedule, %d unknown, "
            "%d without, %lld ms\n",
            count_[kValid], count_[kUnknown], count_[kInfeasible],
            static_cast<long long>(spent_ms_));
  }
  IlsSlowGuard(const IlsSlowGuard&) = delete;
  IlsSlowGuard& operator=(const IlsSlowGuard&) = delete;

  bool on() const { return on_; }

  // False once the checks took 30% of the time since the construction: only
  // the improvements over a valid solution are then worth a check.
  bool HasBudget() const {
    return spent_ms_ <= 0.3 * (solver_->wall_time() - start_ms_);
  }

  // Completes *solution: on kValid it points to a solution of the same routes
  // with its true objective, unless nothing had to be done. `finalized`: the
  // cumuls of *solution are kept if they are those of a schedule.
  Verdict Check(Assignment** solution, bool finalized = false) {
    if (!on_ || (!search_ && (*solution)->ObjectiveBound())) return kValid;
    const int64_t start_ms = solver_->wall_time();
    const absl::Duration limit_time = limit_->duration_limit();
    const int64_t limit_branches = limit_->branches();
    const int64_t limit_failures = limit_->failures();
    const int64_t limit_solutions = limit_->solutions();
    for (IntVar* const next : model_->Nexts()) {
      routes_->SetValue(next, (*solution)->Value(next));
    }
    if (search_) {
      SetLimits();
      SetOrder(/*latest_start=*/false);
    }
    Verdict verdict = kUnknown;
    if (search_ && finalized) {
      cumuls_->CopyIntersection(*solution);
      verdict = Run(keep_, solution);
    }
    if (verdict != kValid) verdict = Run(steps_[0], solution);
    if (search_ && verdict != kValid) verdict = Run(steps_[1], solution);
    if (search_ && verdict == kUnknown) {  // less waiting on the routes
      SetOrder(/*latest_start=*/true);
      verdict = Run(steps_[1], solution);
    }
    limit_->UpdateLimits(limit_time, limit_branches, limit_failures,
                         limit_solutions);
    spent_ms_ += solver_->wall_time() - start_ms;
    ++count_[verdict];
    return verdict;
  }

 private:
  static constexpr int64_t kMaxFailures = 500;

  Verdict Run(DecisionBuilder* step, Assignment** solution) {
    limit_->UpdateLimits(time_, std::numeric_limits<int64_t>::max(),
                         kMaxFailures, 1);
    const int64_t start_ms = solver_->wall_time();
    const int64_t failures = solver_->failures();
    solver_->Solve(step, {collector_, limit_});
    if (collector_->solution_count() == 1) {
      *solution = collector_->solution(0);
      return kValid;
    }
    const bool stopped =
        solver_->failures() - failures >= kMaxFailures ||
        absl::Milliseconds(solver_->wall_time() - start_ms) >= time_ * 0.9;
    return stopped ? kUnknown : kInfeasible;
  }

  void SetLimits() {
    schedule_->limits.clear();
    const auto& pairs = model_->GetPickupAndDeliveryPairs();
    const auto served = [this](int64_t i) {
      return routes_->Value(model_->NextVar(i)) != i;
    };
    for (const RoutingDimension* const dim : model_->GetDimensions()) {
      if (!dim->HasPickupToDeliveryLimits()) continue;
      for (int p = 0; p < static_cast<int>(pairs.size()); ++p) {
        const auto& [pickups, deliveries] = pairs[p];
        for (int a = 0; a < static_cast<int>(pickups.size()); ++a) {
          for (int b = 0; b < static_cast<int>(deliveries.size()); ++b) {
            if (!served(pickups[a]) || !served(deliveries[b])) continue;
            const int64_t limit = dim->GetPickupToDeliveryLimitForPair(p, a, b);
            if (limit == std::numeric_limits<int64_t>::max()) continue;
            schedule_->limits.push_back({dim->CumulVar(pickups[a]),
                                         dim->CumulVar(deliveries[b]), limit});
          }
        }
      }
    }
  }

  // Route by route: a failure then goes back within its route. Smallest values
  // first: what Value() reads in the domains, whenever that is a schedule.
  void SetOrder(bool latest_start) {
    std::vector<IntVar*>& vars = schedule_->vars;
    vars.clear();
    const auto& dims = model_->GetDimensions();
    if (latest_start) {
      for (int v = 0; v < model_->vehicles(); ++v) {
        for (const RoutingDimension* const dim : dims) {
          vars.push_back(dim->CumulVar(model_->Start(v)));
        }
      }
    }
    schedule_->num_max = vars.size();
    for (int v = 0; v < model_->vehicles(); ++v) {
      for (int64_t i = model_->Start(v);;
           i = routes_->Value(model_->NextVar(i))) {
        for (const RoutingDimension* const dim : dims) {
          vars.push_back(dim->CumulVar(i));
          if (!model_->IsEnd(i)) vars.push_back(dim->SlackVar(i));
        }
        if (model_->IsEnd(i)) break;
      }
      for (const RoutingDimension* const dim : dims) {
        if (!dim->HasBreakConstraints()) continue;
        for (IntervalVar* const brk : dim->GetBreakIntervalsOfVehicle(v)) {
          vars.push_back(brk->PerformedExpr()->Var());
          vars.push_back(brk->SafeStartExpr(0)->Var());
          vars.push_back(brk->SafeDurationExpr(0)->Var());
        }
      }
    }
    for (int64_t i = 0; i < model_->Size(); ++i) {  // left out
      if (routes_->Value(model_->NextVar(i)) != i) continue;
      for (const RoutingDimension* const dim : dims) {
        vars.push_back(dim->CumulVar(i));
        vars.push_back(dim->SlackVar(i));
      }
    }
    vars.insert(vars.end(), extra_vars_.begin(), extra_vars_.end());
    vars.push_back(model_->CostVar());
  }

  const bool on_;
  RoutingModel* const model_;
  Solver* const solver_;
  SolutionCollector* const collector_;
  RegularLimit* const limit_;
  const absl::Duration time_;
  const std::vector<IntVar*>& extra_vars_;
  const int64_t start_ms_ = solver_->wall_time();
  int64_t spent_ms_ = 0;
  int count_[3] = {0, 0, 0};
  bool search_ = false;
  Assignment* routes_ = nullptr;
  Assignment* cumuls_ = nullptr;
  DecisionBuilder* keep_ = nullptr;
  IlsScheduleBuilder* schedule_ = nullptr;
  std::vector<DecisionBuilder*> steps_;
};

// Time for one search: the LNS limit is too short for the LPs of large models.
absl::Duration IlsSlowGuardTime(const RoutingSearchParameters& parameters) {
  const absl::Duration time =
      std::min(absl::Seconds(2), 0.05 * GetTimeLimit(parameters));
  // [d25m] Not set: no limit at all.
  return parameters.has_lns_time_limit()
             ? std::max(GetLnsTimeLimit(parameters), time)
             : time;
}

}  // namespace

