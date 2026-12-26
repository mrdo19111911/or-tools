// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: AtSolution
// callbacks of the user (AddAtSolutionCallback), called with the variables at the
// values of a solution. They are set by a search of the solver
// without its constraints: nothing is propagated or searched.
namespace {

// Whether the monitors that the model adds to itself are listed; if not, one may
// be there, for AddRestoreDimensionValuesResetCallback.
template <class Model>
concept FastIlsTcHasOwn = requires(const Model* m) { FastIlsOwnMonitors(m); };
template <class Model>
constexpr bool kFastIlsTcOwnList = FastIlsTcHasOwn<Model>;
template <class Model>
bool FastIlsTcOwnMonitor(const Model* model, SearchMonitor* monitor) {
  if constexpr (kFastIlsTcOwnList<Model>) {
    return absl::c_linear_search(FastIlsOwnMonitors(model), monitor);
  }
  return false;
}

// Solver::constraints_list_, private (see FastIlsUcDeepTag).
struct FastIlsTcListTag {
  using type = std::vector<Constraint*> Solver::*;
  friend type FastIlsUcDeepMember(FastIlsTcListTag);
};
template struct FastIlsUcDeepRob<FastIlsTcListTag, &Solver::constraints_list_>;

// The solver has no constraints while this is alive.
class FastIlsTcNoConstraints {
 public:
  explicit FastIlsTcNoConstraints(Solver* solver)
      : list_(solver->*FastIlsUcDeepMember(FastIlsTcListTag{})) {
    list_.swap(kept_);
  }
  ~FastIlsTcNoConstraints() {
    kept_.insert(kept_.end(), list_.begin(), list_.end());  // added meanwhile
    list_.swap(kept_);
  }

 private:
  std::vector<Constraint*>& list_;
  std::vector<Constraint*> kept_;
};

class FastIlsTcSeen : public SearchMonitor {
 public:
  explicit FastIlsTcSeen(Solver* solver) : SearchMonitor(solver) {}
  // Goes on after the solution: there is no other one (NoMoreSolutions), unless
  // a callback asked for the end of the search (Solver::FinishCurrentSearch).
  bool AtSolution() override {
    const bool first = !seen;
    seen = finish = true;
    return first;
  }
  void NoMoreSolutions() override { finish = false; }
  void Install() override {
    ListenToEvent(Solver::MonitorEvent::kAtSolution);
    ListenToEvent(Solver::MonitorEvent::kNoMoreSolutions);
  }
  std::string DebugString() const override { return "FastIlsTcSeen"; }
  bool seen = false, finish = false;
};

// Calls the monitors at the solution `a`, which is the same afterwards. False:
// some value is refused by its variable, nothing was called. *finish: a callback
// asked for the end of the search.
bool FastIlsTcCallAtSolution(const RoutingModel& model, Assignment* a,
                             const std::vector<SearchMonitor*>& monitors, bool* finish) {
  Solver* const solver = model.solver();
  // Not set: values that no variable of the model takes (visits left out).
  std::vector<IntVarElement*> off;
  Assignment::IntContainer* const values = a->MutableIntVarContainer();
  for (int i = 0; i < values->Size(); ++i) {
    IntVarElement* const e = values->MutableElement(i);
    if (e->Bound() && e->Var()->Contains(e->Value())) continue;
    e->Deactivate();
    off.push_back(e);
  }
  const auto more = std::make_unique<Assignment>(solver);
  const auto put = [&](IntVar* v, int64_t value) {
    if (!a->Contains(v) && !more->Contains(v) && v->Contains(value)) {
      more->Add(v)->SetValue(value);
    }
  };
  put(model.CostVar(), a->ObjectiveValue());
  for (int v = 0; v < model.vehicles(); ++v) {
    const bool used = model.IsVehicleUsed(*a, v);
    put(model.ActiveVehicleVar(v), used);
    put(model.VehicleRouteConsideredVar(v), used);
  }
  const FastIlsTcNoConstraints none(solver);
  FastIlsTcSeen* const seen = solver->RevAlloc(new FastIlsTcSeen(solver));
  std::vector<SearchMonitor*> list = {seen};
  list.insert(list.end(), monitors.begin(), monitors.end());
  solver->Solve(solver->Compose(solver->MakeRestoreAssignment(a),
                                solver->MakeRestoreAssignment(more.get())),
                list);
  for (IntVarElement* const e : off) e->Activate();
  *finish = seen->seen && seen->finish;
  return seen->seen;
}

}  // namespace
