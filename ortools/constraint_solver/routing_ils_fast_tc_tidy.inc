// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: FastIlsTcCollect,
// the user constraints ready for the parser: constraints on intervals apart,
// names of times of intervals dropped, forbidden times (NotMemberCt) apart,
// variables with two values given a definition.
namespace {

// Not made from another interval, whose times it would follow.
bool FastIlsTcPlain(const IntervalVar* iv) {
  class Plain : public ModelVisitor {
   public:
    void VisitIntervalVariable(const IntervalVar*, const std::string& operation, int64_t,
                               IntervalVar* delegate) override {
      ok = operation.empty() && delegate == nullptr;
    }
    bool ok = false;
  };
  Plain plain;
  iv->Accept(&plain);
  return plain.ok;
}

// Intervals the user wants in the solutions but that nothing uses, such as a
// break replaced by a second call of SetBreakIntervalsOfVehicle.
void FastIlsTcLoose(FastIlsTc* m, const std::vector<IntervalVar*>& extra,
                    std::unordered_set<const IntExpr*>* names) {
  std::unordered_set<const IntervalVar*> used, breaks;
  for (const FastIlsTcCt& c : m->cts) {
    used.insert({c.iv, c.left, c.right});
    used.insert(c.ivs.begin(), c.ivs.end());
  }
  const auto name = [names](IntervalVar* iv) {
    for (const IntExpr* const e : {iv->StartExpr(), iv->DurationExpr(), iv->PerformedExpr()}) {
      if (!e->Bound()) names->insert(e);
    }
  };
  for (const RoutingDimension* const dim : m->model.GetDimensions()) {
    for (int v = 0; v < m->model.vehicles() && dim->HasBreakConstraints(); ++v) {
      for (IntervalVar* const iv : dim->GetBreakIntervalsOfVehicle(v)) {
        breaks.insert(iv);
        name(iv);
      }
    }
  }
  for (IntervalVar* const iv : extra) {
    if (used.count(iv) > 0 || breaks.count(iv) > 0) continue;
    if (!FastIlsTcPlain(iv) || !iv->MustBePerformed() || iv->DurationMin() != iv->DurationMax()) continue;
    m->loose.insert(iv);
    name(iv);
  }
}

// iv.PerformedExpr() == ActiveVar(i): taken out, the parser would read it as
// the definition of a variable.
bool FastIlsTcStays(FastIlsTc* m) {
  std::unordered_map<const IntExpr*, const IntervalVar*> performed;
  for (const FastIlsTcCt& c : m->cts) {
    for (IntervalVar* const iv : c.ivs) performed[iv->PerformedExpr()] = iv;
    if (c.left != nullptr) performed[c.left->PerformedExpr()] = c.left;
  }
  if (performed.empty()) return true;
  std::unordered_map<const IntExpr*, int64_t> active;
  for (int64_t i = 0; i < m->model.Size(); ++i) {  // the idle ones too
    if (m->role[i].order >= 0) active[m->model.ActiveVar(i)] = i;
  }
  std::vector<FastIlsUcShape> rest;
  for (FastIlsUcShape& s : m->raw.user) {
    bool taken = false;
    for (const bool swap : {false, true}) {
      if (s.type != ModelVisitor::kEquality || taken) break;
      const auto a = performed.find(swap ? s.right : s.left);
      const auto b = active.find(swap ? s.left : s.right);
      if (a == performed.end() || b == active.end() || active.count(a->first)) continue;
      if (!m->stay.insert({a->second, b->second}).second) {
        return m->Fail("interval performed by two rules: " + s.text.substr(0, 120));
      }
      taken = true;
    }
    if (!taken) rest.push_back(std::move(s));
  }
  m->raw.user = std::move(rest);
  // Bound by hand: asked first, an interval that cannot be has no times.
  for (const auto& [iv, i] : m->stay) {
    if (!iv->MayBePerformed()) {  // nor the visit
      m->idle[i] = 1;
      continue;
    }
    if (iv->MustBePerformed()) {
      return m->Fail("stay at a hub forced, " + FastIlsTcName(*m, i));
    }
    if (!FastIlsTcPlain(iv)) return m->Fail("stay at a hub made from another interval");
  }
  return true;
}

// Forbidden times. The dimensions only know those that were there when the model
// was closed, so the constraints themselves are read.
void FastIlsTcCuts(FastIlsTc* m) {
  const auto is = [](const FastIlsUcShape& s) {
    return s.type == ModelVisitor::kNotMember && s.ok && !s.starts.empty() &&
           s.starts.size() == s.ends.size();
  };
  if (std::none_of(m->raw.user.begin(), m->raw.user.end(), is)) return;
  std::unordered_map<const IntExpr*, std::pair<int, int64_t>> cumuls;
  const auto& dims = m->model.GetDimensions();
  for (int k = 0; k < static_cast<int>(dims.size()); ++k) {
    for (int64_t i = 0; i < static_cast<int64_t>(dims[k]->cumuls().size()); ++i) {
      cumuls[dims[k]->CumulVar(i)] = {k, i};
    }
  }
  for (const FastIlsUcShape& s : m->raw.user) {
    if (!is(s)) continue;
    const auto it = cumuls.find(s.expr);
    if (it == cumuls.end()) continue;
    FastIlsTcCut& c = m->cuts.emplace_back();
    c.dim = it->second.first;
    c.i = it->second.second;
    for (size_t k = 0; k < s.starts.size(); ++k) c.out.push_back({s.starts[k], s.ends[k]});
  }
}

// A variable with two values is "boolean + value" to the solver: links are to
// variables the parser has no definition of. Gives them one: boolean ==
// variable - value. Models with one vehicle: VehicleVar in {-1, 0}.
void FastIlsTcTwoValues(FastIlsTc* m) {
  const RoutingModel& model = m->model;
  Solver* const solver = model.solver();
  std::unordered_set<const IntExpr*> known;
  std::vector<FastIlsUcShape> more;
  const auto define = [&](IntVar* base, IntVar* v, int64_t value) {
    if (base->Bound() || !known.insert(base).second) return false;
    FastIlsUcShape s;
    s.type = ModelVisitor::kSumEqual;
    s.text = "two values of " + v->DebugString().substr(0, 60);
    s.vars = {v, solver->MakeIntConst(CapOpp(value))};
    s.target = base;
    more.push_back(std::move(s));
    return true;
  };
  for (int64_t i = 0; i < model.Size() && model.vehicles() == 1; ++i) {
    known.insert({model.VehicleVar(i), model.ActiveVar(i)});
    const FastIlsUcShape v = FastIlsUcShapeOf(model.VehicleVar(i));
    if (v.ok && v.op == ModelVisitor::kSumOperation && known.count(v.base) == 0) {
      define(v.base, model.VehicleVar(i), v.value);
    }
  }
  for (FastIlsUcShape& s : m->raw.user) {
    if (s.target == nullptr || !s.ok || !s.target->IsVar() || known.count(s.target) > 0 ||
        s.target->Var()->Size() != 2) {
      continue;
    }
    const FastIlsUcShape v = FastIlsUcShapeOf(s.target);
    if (!v.ok || v.op != ModelVisitor::kSumOperation || known.count(v.base) > 0) continue;
    IntVar* const wide =  // three values: a variable of its own
        solver->MakeIntVar(CapSub(s.target->Min(), 1), CapAdd(s.target->Max(), 1));
    if (define(v.base, wide, v.value)) s.target = wide;
  }
  for (FastIlsUcShape& s : more) m->raw.user.push_back(std::move(s));
}

// Some visit may not go to all others; one that only goes to itself is left out.
bool FastIlsTcNextCut(const RoutingModel& model) {
  const int64_t count = model.Size() + model.vehicles();
  for (int64_t i = 0; i < model.Size(); ++i) {
    const IntVar* const next = model.NextVar(i);
    if (next->Size() == static_cast<uint64_t>(count) || (next->Bound() && next->Min() == i)) continue;
    for (int64_t j = 0; j < count; ++j) {
      if (j != i && !next->Contains(j)) return true;
    }
  }
  return false;
}

// m->raw, m->uc (parsed), m->cts, m->stay, m->cuts and m->loose.
bool FastIlsTcCollect(FastIlsTc* m, const std::vector<IntervalVar*>& extra) {
  const RoutingModel& model = m->model;
  const Solver* const solver = model.solver();
  const int count = solver->constraints();
  std::vector<char> own(count, 0);
  {
    FastIlsOwnRegistry& registry = FastIlsOwn();
    std::lock_guard<std::mutex> lock(registry.mu);
    const FastIlsOwnEntry& entry = registry.map[&model];
    for (const auto& [begin, end] : entry.own) {
      for (int i = begin; i < end && i < count; ++i) own[i] = 1;
    }
    for (const int i : entry.silent) {
      if (i >= 0 && i < count) own[i] = 2;
    }
  }
  FastIlsTcCollector collector(own, &m->raw, &m->cts);
  bool& deep =
      const_cast<RoutingModel&>(model).*FastIlsUcDeepMember(FastIlsUcDeepTag{});
  const bool keep = deep;
  deep = false;
  solver->Accept(&collector);
  deep = keep;
  if (!m->raw.complete || collector.rank() != count) {
    return m->Fail("constraints of the solver that cannot be listed");
  }
  if (!FastIlsTcStays(m)) return false;
  std::unordered_set<const IntExpr*> names;
  FastIlsTcLoose(m, extra, &names);
  if (!names.empty()) {  // a variable that only names a time: no constraint
    std::erase_if(m->raw.user, [&names](const FastIlsUcShape& s) {
      if (s.type != ModelVisitor::kLinkExprVar || !s.ok || !s.target->IsVar()) return false;
      const IntVar* const v = s.target->Var();
      return names.count(s.expr) > 0 && v->Min() <= s.expr->Min() &&
             v->Max() >= s.expr->Max() && FastIlsRxFull(v);
    });
  }
  FastIlsTcTwoValues(m);
  FastIlsTcCuts(m);
  FastIlsUcParser parser(model, m->raw);
  if (!parser.Parse(&m->uc)) return m->Fail("user constraint: " + m->uc.why);
  // Domains changed by hand (NextVar, ActiveVehicleVar, transits, costs).
  const size_t tops = m->uc.tops.size();
  if (!FastIlsUcDomains(model, &m->uc)) return m->Fail(m->uc.why);
  if (m->uc.next_cut && FastIlsTcNextCut(model)) return m->Fail("NextVar domains cut by the user");
  if (m->uc.tops.size() != tops) return m->Fail(m->uc.texts.back());
  return true;
}

}  // namespace
