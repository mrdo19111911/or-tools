// Fragment of routing_ils.cc (textual include): [d25c] user constraints, first
// step: one-level shapes of constraints / expressions (their ModelVisitor
// label and arguments, no recursion) and the list of the user constraints.
namespace {

struct FastIlsUcShape {
  std::string type;      // ModelVisitor label ("" : a plain variable)
  std::string text;      // DebugString (user constraints)
  bool ok = true;        // false: some argument is not an integer expression
  IntExpr *left = nullptr, *right = nullptr, *expr = nullptr, *var = nullptr;
  IntExpr* target = nullptr;
  std::vector<IntVar*> vars;
  std::vector<int64_t> coefs, values, starts, ends;
  bool has_value = false;
  int64_t value = 0, min = 0, max = 0;
  std::string op;             // variable = op(value, base)
  IntVar* base = nullptr;
  IntExpr* cast = nullptr;    // expression a variable was cast from
};

// Records the arguments of the last constraint or expression visited.
class FastIlsUcShapeVisitor : public ModelVisitor {
 public:
  FastIlsUcShape s;

  void BeginVisitIntegerExpression(const std::string& type,
                                   const IntExpr*) override {
    s.type = type;
  }
  void VisitIntegerVariable(const IntVar*, IntExpr* delegate) override {
    s.cast = delegate;
  }
  void VisitIntegerVariable(const IntVar*, const std::string& operation,
                            int64_t value, IntVar* delegate) override {
    s.op = operation;
    s.value = value;
    s.base = delegate;
  }
  void VisitIntegerArgument(const std::string& name, int64_t value) override {
    if (name == kValueArgument) {
      s.value = value;
      s.has_value = true;
    } else if (name == kMinArgument) {
      s.min = value;
    } else if (name == kMaxArgument) {
      s.max = value;
    } else {
      s.ok = false;
    }
  }
  void VisitIntegerArrayArgument(const std::string& name,
                                 const std::vector<int64_t>& values) override {
    if (name == kValuesArgument) {
      s.values = values;
    } else if (name == kCoefficientsArgument) {
      s.coefs = values;
    } else if (name == kStartsArgument) {
      s.starts = values;
    } else if (name == kEndsArgument) {
      s.ends = values;
    } else {
      s.ok = false;
    }
  }
  void VisitIntegerExpressionArgument(const std::string& name,
                                      IntExpr* argument) override {
    if (name == kLeftArgument) {
      s.left = argument;
    } else if (name == kRightArgument) {
      s.right = argument;
    } else if (name == kExpressionArgument) {
      s.expr = argument;
    } else if (name == kVariableArgument) {
      s.var = argument;
    } else if (name == kTargetArgument) {
      s.target = argument;
    } else {
      s.ok = false;
    }
  }
  void VisitIntegerVariableArrayArgument(
      const std::string& name, const std::vector<IntVar*>& arguments) override {
    if (name == kVarsArgument) {
      s.vars = arguments;
    } else {
      s.ok = false;
    }
  }
  void BeginVisitExtension(const std::string&) override { s.ok = false; }
  void VisitIntegerMatrixArgument(const std::string&, const IntTupleSet&) override {
    s.ok = false;
  }
  void VisitIntegerVariableEvaluatorArgument(
      const std::string&, const Solver::Int64ToIntVar&) override {
    s.ok = false;
  }
  void VisitIntervalVariable(const IntervalVar*, const std::string&, int64_t,
                             IntervalVar*) override {
    s.ok = false;
  }
  void VisitSequenceVariable(const SequenceVar*) override { s.ok = false; }
  void VisitIntervalArgument(const std::string&, IntervalVar*) override {
    s.ok = false;
  }
  void VisitIntervalArrayArgument(const std::string&,
                                  const std::vector<IntervalVar*>&) override {
    s.ok = false;
  }
  void VisitSequenceArgument(const std::string&, SequenceVar*) override {
    s.ok = false;
  }
  void VisitSequenceArrayArgument(const std::string&,
                                  const std::vector<SequenceVar*>&) override {
    s.ok = false;
  }
};

FastIlsUcShape FastIlsUcShapeOf(const IntExpr* expr) {
  FastIlsUcShapeVisitor visitor;
  expr->Accept(&visitor);
  return visitor.s;
}

// Shapes of all user constraints, and the value / bound watchers of the whole
// solver (they define the booleans "variable == value" / "variable >= value").
struct FastIlsUcRaw {
  std::vector<FastIlsUcShape> user, watch;
  int num_user = 0;
  bool complete = true;  // every constraint of the solver was seen once
};

class FastIlsUcCollector : public FastIlsUcShapeVisitor {
 public:
  FastIlsUcCollector(const std::vector<char>& own, FastIlsUcRaw* out)
      : own_(own), out_(out) {}
  void BeginVisitConstraint(const std::string& type,
                            const Constraint* ct) override {
    if (depth_++ > 0) {  // built from other constraints
      s.ok = false;
      return;
    }
    out_->complete &= ct != last_;
    last_ = ct;
    s = FastIlsUcShape();
    s.type = type;
  }
  void EndVisitConstraint(const std::string&, const Constraint* ct) override {
    if (--depth_ > 0) return;
    // Path precedences of the model visit nothing (own_ = 2). A user constraint
    // that visits nothing too makes rank() too small: refused.
    while (rank_ < static_cast<int>(own_.size()) && own_[rank_] == 2) ++rank_;
    const bool user = rank_ >= static_cast<int>(own_.size()) || !own_[rank_];
    ++rank_;
    if (s.type == kVarValueWatcher || s.type == kVarBoundWatcher) {
      out_->watch.push_back(s);
    } else if (user) {
      s.text = Text(ct);  // [d27d]
      out_->user.push_back(s);
    }
  }
  // [d27d] Of a user constraint.
  virtual std::string Text(const Constraint* ct) const { return ct->DebugString(); }
  int rank() const {
    int r = rank_;
    while (r < static_cast<int>(own_.size()) && own_[r] == 2) ++r;
    return r;
  }

 private:
  const std::vector<char>& own_;
  FastIlsUcRaw* const out_;
  int depth_ = 0, rank_ = 0;
  const Constraint* last_ = nullptr;
};

// RoutingModel::enable_deep_serialization_ (as in routing_ils_fast_dock_model):
// off, the element constraints of the model do not run the user's callbacks.
struct FastIlsUcDeepTag {
  using type = bool RoutingModel::*;
  friend type FastIlsUcDeepMember(FastIlsUcDeepTag);
};
template <typename Tag, typename Tag::type M>
struct FastIlsUcDeepRob {
  friend typename Tag::type FastIlsUcDeepMember(Tag) { return M; }
};
template struct FastIlsUcDeepRob<FastIlsUcDeepTag,
                                 &RoutingModel::enable_deep_serialization_>;

// The user constraints of the model. Free when there are none (counting only).
std::shared_ptr<const FastIlsUcRaw> FastIlsUcCollect(const RoutingModel& model) {
  const Solver* const solver = model.solver();
  const int count = solver->constraints();
  FastIlsOwnRegistry& registry = FastIlsOwn();
  std::lock_guard<std::mutex> lock(registry.mu);
  FastIlsOwnEntry& entry = registry.map[&model];
  if (entry.raw != nullptr && entry.raw_count == count) return entry.raw;
  std::vector<char> own(count, 0);
  for (const auto& [begin, end] : entry.own) {
    for (int i = begin; i < end && i < count; ++i) own[i] = 1;
  }
  for (const int i : entry.silent) {
    if (i >= 0 && i < count) own[i] = 2;
  }
  auto raw = std::make_shared<FastIlsUcRaw>();
  raw->num_user = std::count(own.begin(), own.end(), 0);
  if (raw->num_user > 0) {
    FastIlsUcCollector collector(own, raw.get());
    bool& deep =
        const_cast<RoutingModel&>(model).*FastIlsUcDeepMember(FastIlsUcDeepTag{});
    const bool keep = deep;
    deep = false;
    solver->Accept(&collector);
    deep = keep;
    raw->complete &= collector.rank() == count;
  }
  entry.raw = raw;
  entry.raw_count = count;
  return raw;
}

}  // namespace
