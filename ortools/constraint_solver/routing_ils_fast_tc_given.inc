// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: solutions given by
// the user (SolveFromAssignment), and the note on a model that was refused.
namespace {

// Routes and earliest times given by the user. False: not a solution of the
// model as it is; the order of the visits in *s is still worth a start.
bool FastIlsTcFromModel(const FastIlsTc& m, const Assignment& a, TcSolution* s) {
  static constexpr TcKind kKinds[] = {kTcLoad, kTcLoad, kTcDrop, kTcTake, kTcDeliver};
  const RoutingModel& model = m.model;
  *s = TcSolution();
  std::vector<char> served(model.Size(), 0);
  bool times = true;
  const auto at = [&](const IntVar* v) {
    if (a.Contains(v)) return a.Min(v);
    times = false;
    return v->Min();
  };
  for (int v = 0; v < model.vehicles(); ++v) {
    TcRoute r;
    r.vehicle = v;
    for (int64_t i = model.Start(v);;) {
      if (!a.Contains(model.NextVar(i)) || !a.Bound(model.NextVar(i))) return false;
      i = a.Value(model.NextVar(i));
      if (i < 0 || i >= model.Size() + model.vehicles()) return false;
      if (model.IsEnd(i)) break;
      if (served[i]++ || m.role[i].order < 0) return false;
      if (m.idle[i]) {  // no longer possible: its order is left out
        served[i] = 0;
        times = false;
        continue;
      }
      const FastIlsTcRole& role = m.role[i];
      r.acts.push_back({kKinds[role.kind], role.order, m.loc[i],
                        at(m.time->CumulVar(i)) - m.shift[i]});
    }
    if (r.acts.empty()) continue;
    r.leave = at(m.time->CumulVar(model.Start(v)));
    r.arrive = at(m.time->CumulVar(model.End(v)));
    if (m.d.vehicles[v].has_break) {
      const IntervalVar* const b = m.time->GetBreakIntervalsOfVehicle(v)[0];
      r.has_break = true;
      times &= a.Contains(b);
      r.brk = a.Contains(b) ? a.StartMin(b) : b->StartMin();
    }
    s->routes.push_back(std::move(r));
  }
  for (int o = 0; o < static_cast<int>(m.orders.size()); ++o) {
    if (!served[m.orders[o].d]) s->dropped.push_back(o);
  }
  s->status = "ok";
  return times;
}

// The same as values of the model, without the locations and the arcs, for
// FastIlsTcAudit. False: not all the values are given.
bool FastIlsTcGiven(const FastIlsTc& m, const Assignment& a, FastIlsTcPlan* p) {
  const RoutingModel& model = m.model;
  FastIlsTcToPlan(m, TcSolution(), p);
  std::vector<int64_t>& t = p->cumul[m.time_dim];
  const auto get = [&](const IntVar* v, int64_t* value) {
    if (!a.Contains(v) || !a.Bound(v)) return false;
    *value = a.Value(v);
    return true;
  };
  std::vector<char> seen(model.Size(), 0);
  const auto& dims = model.GetDimensions();
  for (int v = 0; v < model.vehicles(); ++v) {
    for (int64_t i = model.Start(v), j = 0; !model.IsEnd(i); i = j) {
      if (!get(model.NextVar(i), &j) || j < 0 || j >= model.Size() + model.vehicles()) return false;
      if (!get(m.time->CumulVar(i), &t[i])) return false;
      if (model.IsEnd(j) ? j != model.End(v) : seen[j]++ > 0) return false;
      p->next[i] = j;
      p->vehicle[j] = v;
      if (!model.IsEnd(j)) p->routes[v].push_back(j);
      for (int k = 0; k < static_cast<int>(dims.size()); ++k) {
        if (k != m.time_dim) p->cumul[k][j] = p->cumul[k][i] + dims[k]->GetTransitValue(i, j, v);
      }
    }
    if (!get(m.time->CumulVar(model.End(v)), &t[model.End(v)])) return false;
    if (!m.time->HasBreakConstraints()) continue;
    for (const IntervalVar* const b : m.time->GetBreakIntervalsOfVehicle(v)) {
      if (!a.Contains(b)) return false;
      p->brk[v] = a.StartMin(b);
    }
  }
  return true;
}

// Why the 2E-VRP search did not take a model, put before the reason of what is
// tried next, whatever return of SolveWithIlsFastPath is used.
class FastIlsTcNote {
 public:
  explicit FastIlsTcNote(const RoutingModel* model) : model_(model) {}
  ~FastIlsTcNote() {
    if (why.empty()) return;
    std::string& reason = FastIlsState(model_).reason;
    // Not a model for this search, but the fast path for the others solved it.
    if (refused_ && reason.empty() &&
        model_->status() == RoutingSearchStatus::ROUTING_SUCCESS) {
      return;
    }
    reason = reason.empty() ? absl::StrCat("2E-VRP: ", why)
                            : absl::StrCat("2E-VRP: ", why, "; ", reason);
  }
  // refused: the model, by the reading; the rest of the fast path takes it over.
  void Set(const std::string& text, bool refused = false) {
    why = text;
    refused_ = refused;
    FastIlsTcSay(": %s", text);
  }
  std::string why;

 private:
  const RoutingModel* const model_;
  bool refused_ = false;
};

}  // namespace
