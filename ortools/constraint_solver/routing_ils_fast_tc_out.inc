// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the Assignment
// returned to the user, written value by value.
namespace {

class FastIlsTcWriter {
 public:
  FastIlsTcWriter(const FastIlsTc& m, const std::vector<IntVar*>& extra,
                  const std::vector<IntervalVar*>& intervals)
      : m_(m), extra_(extra), intervals_(intervals) {}

  // Before the search: variables the user wants in the solutions, with values
  // that could not be told without propagation. "": none.
  std::string Unknown() {
    const RoutingModel& model = m_.model;
    known_.clear();
    known_.insert(model.CostVar());
    for (int64_t i = 0; i < model.Size() + model.vehicles(); ++i) {
      known_.insert(model.VehicleVar(i));
      if (i < model.Size()) known_.insert({model.NextVar(i), model.ActiveVar(i)});
      for (const RoutingDimension* const dim : model.GetDimensions()) {
        known_.insert(dim->CumulVar(i));
        if (i < model.Size()) known_.insert({dim->TransitVar(i), dim->SlackVar(i)});
      }
    }
    for (IntVar* const v : extra_) {
      if (!v->Bound() && known_.count(v) == 0) {
        return "AddToAssignment of a variable that is not of the model: " + v->DebugString();
      }
    }
    for (const IntervalVar* const iv : intervals_) {
      const auto it = m_.work.find(iv);
      if (m_.breaks.count(iv) == 0 && m_.stay_ends.count(iv) == 0 && m_.loose.count(iv) == 0 &&
          (it == m_.work.end() || it->second < 0)) {
        return "AddIntervalToAssignment of an interval not known: " + iv->DebugString();
      }
    }
    return "";
  }

  // nullptr: some value is out of its domain (*error). Without `a`, which must be
  // empty, a new Assignment that lives as long as the solver.
  Assignment* Write(const FastIlsTcPlan& p, int64_t cost, std::string* error,
                    Assignment* a = nullptr) const {
    const RoutingModel& model = m_.model;
    const auto& dims = model.GetDimensions();
    if (a == nullptr) a = model.solver()->MakeAssignment();
    const auto put = [&](IntVar* v, int64_t value, bool check = true) {
      if (check && !v->Contains(value) && error->empty()) {
        *error = absl::StrCat("value ", value, " out of the domain of ", v->DebugString());
      }
      if (!a->Contains(v)) a->Add(v)->SetValue(value);
    };
    const int64_t size = model.Size();
    for (size_t k = 0; k < dims.size(); ++k) {
      for (int64_t i = 0; i < size + model.vehicles(); ++i) {
        put(dims[k]->CumulVar(i), p.cumul[k][i]);
      }
    }
    for (IntVar* const v : extra_) {
      if (v->Bound()) put(v, v->Min());
    }
    for (IntervalVar* const iv : intervals_) {
      if (a->Contains(iv)) continue;
      const FastIlsTcSpan s = FastIlsTcSpanOf(m_, p, iv);
      IntervalVarElement* const e = a->Add(iv);
      e->SetPerformedValue(s.performed);
      if (!s.performed) continue;
      e->SetStartValue(s.start);
      e->SetDurationValue(s.end - s.start);
      e->SetEndValue(s.end);
    }
    for (int64_t i = 0; i < size; ++i) put(model.NextVar(i), p.next[i]);
    for (int64_t i = 0; i < size; ++i) put(model.ActiveVar(i), p.vehicle[i] >= 0);
    for (int64_t i = 0; i < size + model.vehicles(); ++i) {
      put(model.VehicleVar(i), p.vehicle[i]);
    }
    std::vector<char> one(dims.size(), 1);  // class of transits
    for (size_t k = 0; k < dims.size(); ++k) {
      for (int v = 0; v < model.vehicles(); ++v) {
        one[k] &= dims[k]->vehicle_to_class(v) == dims[k]->vehicle_to_class(0);
      }
      for (int64_t i = 0; i < size; ++i) {
        const bool on = p.vehicle[i] >= 0;
        const int64_t step = on ? p.cumul[k][p.next[i]] - p.cumul[k][i] : 0;
        if (on) {
          const int64_t way = dims[k]->GetTransitValue(i, p.next[i], p.vehicle[i]);
          put(dims[k]->TransitVar(i), step);
          put(dims[k]->SlackVar(i), step - way);
          continue;
        }
        // Left out: as the solver has it, the arc to itself if all vehicles have
        // the same transits, else 0.
        const int64_t slack = dims[k]->SlackVar(i)->Min();
        const int64_t way = one[k] ? dims[k]->transit_evaluator(0)(i, i) : 0;
        put(dims[k]->TransitVar(i), way + slack, false);
        put(dims[k]->SlackVar(i), slack, false);
      }
    }
    a->AddObjective(model.CostVar());
    a->SetObjectiveValue(cost);
    if (!model.CostVar()->Contains(cost) && error->empty()) {
      *error = "objective out of the domain of CostVar()";
    }
    return error->empty() ? a : nullptr;
  }

 private:
  const FastIlsTc& m_;
  const std::vector<IntVar*>& extra_;
  const std::vector<IntervalVar*>& intervals_;
  std::unordered_set<const IntVar*> known_;
};

}  // namespace
