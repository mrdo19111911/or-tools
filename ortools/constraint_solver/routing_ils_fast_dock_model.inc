// Fragment of routing_ils.cc (textual include): [d23e] dock limit, model
// part: recognition of the official pattern (vrp_resources.py,
// cvrptw_with_resources.cc) by a ModelVisitor over the solver's constraints:
//   ONE Cumulative (usage 1 for every interval, fixed capacity) or
//   Disjunctive (capacity 1) whose intervals are all
//   MakeFixedDurationIntervalVar(start, dur > 0), always performed, `start`
//   the time cumul of Start(v) / End(v) (dims.time) or that cumul + a
//   constant (MakeSum(cumul, c)->Var()), at most one per route start / end,
//   used by no other constraint.
// Anything else with a Cumulative / Disjunctive is refused ("fastils: dock:
// ..."): usage != 1, variable usage or capacity, free / optional / variable
// duration intervals, links by extra constraints, customer or other
// dimension cumuls, several resource constraints, sequence variables.
namespace {

// Private access to RoutingModel::enable_deep_serialization_ (explicit
// instantiation ignores access checks): the scan turns it off as CloseModel
// does for RoutingModelInspector, so that the routing's own element
// constraints do not evaluate their callbacks over the whole index range.
struct FastIlsDeepTag {
  using type = bool RoutingModel::*;
  friend type FastIlsDeepMember(FastIlsDeepTag);
};
template <typename Tag, typename Tag::type M>
struct FastIlsDeepRob {
  friend typename Tag::type FastIlsDeepMember(Tag) { return M; }
};
template struct FastIlsDeepRob<FastIlsDeepTag,
                               &RoutingModel::enable_deep_serialization_>;

// One dock interval: vehicle, at its end (else its start), start offset
// from the cumul, duration.
struct FastIlsDockIv {
  IntervalVar* iv = nullptr;
  int v = 0;
  bool end = false;
  int64_t off = 0, dur = 0;
};

struct FastIlsDockScan {
  bool any = false;           // some Cumulative / Disjunctive
  const char* why = nullptr;  // refused (reason)
  int64_t cap = 0;
  std::vector<IntervalVar*> ivs;    // intervals of the resource constraint
  std::vector<FastIlsDockIv> dock;  // classified (when accepted)
};

class FastIlsDockVisitor : public ModelVisitor {
 public:
  explicit FastIlsDockVisitor(FastIlsDockScan* s) : s_(s) {}
  void BeginVisitConstraint(const std::string& type,
                            const Constraint*) override {
    res_ = type == kCumulative || type == kDisjunctive;
    if (!res_) return;
    if (s_->any) Why("dock: several Cumulative / Disjunctive constraints");
    s_->any = true;
    if (type == kDisjunctive) s_->cap = 1;
  }
  void EndVisitConstraint(const std::string&, const Constraint*) override {
    res_ = false;
  }
  void VisitIntegerArrayArgument(const std::string& name,
                                 const std::vector<int64_t>& v) override {
    if (!res_ || name != kDemandsArgument) return;
    for (const int64_t x : v) {
      if (x != 1) Why("dock: usage other than 1");
    }
  }
  void VisitIntegerVariableArrayArgument(
      const std::string& name, const std::vector<IntVar*>&) override {
    if (res_ && name == kDemandsArgument) Why("dock: variable usage");
  }
  // No recursion into expressions (only the arguments matter).
  void VisitIntegerExpressionArgument(const std::string& name,
                                      IntExpr* e) override {
    if (!res_ || name != kCapacityArgument) return;
    if (!e->Bound()) {
      Why("dock: capacity not fixed");
    } else {
      s_->cap = e->Min();
    }
  }
  void VisitIntervalArgument(const std::string&, IntervalVar* iv) override {
    other.push_back(iv);
  }
  void VisitIntervalArrayArgument(
      const std::string&, const std::vector<IntervalVar*>& ivs) override {
    if (res_) {
      s_->ivs = ivs;
    } else {
      other.insert(other.end(), ivs.begin(), ivs.end());
    }
  }
  void VisitSequenceArgument(const std::string&, SequenceVar*) override {
    if (res_) Why("dock: sequence variable");
  }
  void VisitSequenceArrayArgument(const std::string&,
                                  const std::vector<SequenceVar*>&) override {}
  std::vector<IntervalVar*> other;  // intervals of the other constraints

 private:
  void Why(const char* w) {
    if (s_->why == nullptr) s_->why = w;
  }
  FastIlsDockScan* const s_;
  bool res_ = false;
};

// var = base + off (MakeSum(base, off)->Var()): base, else nullptr.
class FastIlsDockProbe : public ModelVisitor {
 public:
  void VisitIntegerVariable(const IntVar*, IntExpr*) override {}
  void VisitIntegerVariable(const IntVar*, const std::string& op, int64_t value,
                            IntVar* delegate) override {
    if (op == kSumOperation) {
      base = delegate;
      off = value;
    }
  }
  IntVar* base = nullptr;
  int64_t off = 0;
};

// Scans the model. True if accepted (s->any false: no dock at all).
bool FastIlsDockScanModel(const RoutingModel& model, FastIlsDockScan* s) {
  {
    bool& deep =
        const_cast<RoutingModel&>(model).*FastIlsDeepMember(FastIlsDeepTag{});
    const bool keep = deep;
    deep = false;
    FastIlsDockVisitor vis(s);
    model.solver()->Accept(&vis);
    deep = keep;
    if (!s->any) return true;
    if (s->why != nullptr) return false;
    std::sort(vis.other.begin(), vis.other.end());
    for (IntervalVar* iv : s->ivs) {
      if (std::binary_search(vis.other.begin(), vis.other.end(), iv)) {
        s->why = "dock: interval also used by another constraint";
        return false;
      }
    }
  }
  FastIlsDimensions dims;
  if (!GetFastIlsDimensions(model, &dims) || dims.time == nullptr) {
    s->why = "dock: no time dimension taken by the fast path";
    return false;
  }
  if (s->cap < 1) {
    s->why = "dock: capacity < 1";
    return false;
  }
  const int nv = model.vehicles();
  std::vector<std::pair<const IntVar*, int>> slot;  // cumul -> 2v + end
  slot.reserve(2 * nv);
  for (int v = 0; v < nv; ++v) {
    slot.push_back({dims.time->CumulVar(model.Start(v)), 2 * v});
    slot.push_back({dims.time->CumulVar(model.End(v)), 2 * v + 1});
  }
  std::sort(slot.begin(), slot.end());
  auto find = [&slot](const IntVar* x) {
    auto it = std::lower_bound(slot.begin(), slot.end(),
                               std::pair<const IntVar*, int>(x, -1));
    return it != slot.end() && it->first == x ? it->second : -1;
  };
  std::vector<char> seen(2 * nv, 0);
  for (IntervalVar* iv : s->ivs) {
    if (!iv->MustBePerformed()) {
      s->why = "dock: optional interval";
    } else if (iv->DurationMin() != iv->DurationMax() ||
               iv->DurationMin() <= 0) {
      s->why = "dock: interval duration not fixed or not positive";
    } else if (!iv->StartExpr()->IsVar()) {
      s->why = "dock: interval start is not a variable";
    }
    if (s->why != nullptr) return false;
    IntVar* var = iv->StartExpr()->Var();
    int64_t off = 0;
    int k = find(var);
    if (k < 0) {
      FastIlsDockProbe probe;
      var->Accept(&probe);
      if (probe.base != nullptr) {
        k = find(probe.base);
        off = probe.off;
      }
    }
    if (k < 0) {
      s->why = "dock: interval start is not a route start / end time cumul";
      return false;
    }
    if (seen[k]++) {
      s->why = "dock: two dock intervals at the same route start / end";
      return false;
    }
    s->dock.push_back({iv, k >> 1, (k & 1) != 0, off, iv->DurationMin()});
  }
  return true;
}

// Also refuses (model side, so the reason shows up front) a dock (even
// one that cannot bind)
// with time features whose schedule is not the chain STN of dock_data.inc;
// FastIlsBuildDock checks the data-side ones (gaps, dependent transits...).
bool FastIlsDockOk(const RoutingModel& model) {
  FastIlsDockScan s;
  if (!FastIlsDockScanModel(model, &s)) return FastIlsWhy(s.why);
  if (!s.any) return true;  // (also refused when the dock cannot bind)
  FastIlsDimensions dims;
  GetFastIlsDimensions(model, &dims);
  const RoutingDimension* td = dims.time;
  int64_t cap_max = 0;
  for (const int64_t c : td->vehicle_capacities()) cap_max = std::max(cap_max, c);
  bool x19 = false, early = false, tcost = false;
  if (!FastIlsTime19Ok(model, td, cap_max, &x19, &early)) return false;
  for (int v = 0; v < model.vehicles(); ++v) {
    tcost |= td->GetSpanCostCoefficientForVehicle(v) > 0;
  }
  for (int64_t i = 0; i < model.Size() && !tcost; ++i) {
    tcost = td->HasCumulVarSoftUpperBound(i) &&
            td->GetCumulVarSoftUpperBoundCoefficient(i) > 0;
  }
  if (x19 || tcost) {
    return FastIlsWhy("dock: with time costs (span cost, soft bounds, waiting rules)");
  }
  if (td->HasBreakConstraints()) return FastIlsWhy("dock: with breaks");
  if (td->global_span_cost_coefficient() > 0) {
    return FastIlsWhy("dock: with a global span cost on time");
  }
  return true;
}

}  // namespace
