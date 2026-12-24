// Fragment of routing_ils.cc (textual include): [d25c] user constraints (shapes)
// into nodes over the variables of the routing model. Everything that is not
// understood is an error naming the constraint: nothing is skipped silently.
namespace {

struct FastIlsUcTwin {  // SlackVar(a, i) == SlackVar(b, i)
  int a = -1, b = -1;
  int64_t i = -1;
};

// CumulVar(node) - CumulVar(Start(vehicle)) <= max_diff, start not fixed.
struct FastIlsUcStartLink {
  int dim = -1;
  int64_t node = -1;
  int vehicle = -1;
  int64_t max_diff = 0;
};

struct FastIlsUcModel {
  std::vector<FastIlsUcNode> nodes;
  std::vector<int> tops;             // constraints: node must be 1
  std::vector<std::string> texts;    // of the tops
  std::vector<FastIlsUcTwin> twins;
  std::vector<FastIlsUcStartLink> links;  // routing_ils_fast_uc_spare.inc
  std::vector<std::array<int64_t, 3>> prec;  // {dim, tail, head} kept in tops
  bool next_cut = false;             // some NextVar domain was cut
  std::string why;                   // not empty: refused
};

class FastIlsUcParser {
 public:
  FastIlsUcParser(const RoutingModel& model, const FastIlsUcRaw& raw)
      : model_(model), raw_(raw) {
    b_.domain = [this](const FastIlsUcNode& x) {
      if (x.op == kUcVeh) return FastIlsUcRange{-1, model_.vehicles() - 1};
      const IntVar* v = VarOf(x);
      return FastIlsUcRange{v->Min(), v->Max()};
    };
    const int64_t size = model.Size();
    const auto put = [this](const IntVar* v, FastIlsUcOp op, int64_t a, int d) {
      atoms_.insert({v, {op, static_cast<int>(a), d}});
    };
    for (int64_t i = 0; i < size; ++i) {
      put(model.NextVar(i), kUcNext, i, -1);
      put(model.ActiveVar(i), kUcAct, i, -1);
    }
    for (int64_t i = 0; i < size + model.vehicles(); ++i) {
      put(model.VehicleVar(i), kUcVeh, i, -1);
    }
    for (int v = 0; v < model.vehicles(); ++v) {
      put(model.ActiveVehicleVar(v), kUcUsed, v, -1);
    }
    const auto& dims = model.GetDimensions();
    for (const RoutingDimension* const dim : dims) {
      if (!dim->HasBreakConstraints()) continue;
      for (int v = 0; v < model.vehicles(); ++v) {
        for (IntervalVar* const iv : dim->GetBreakIntervalsOfVehicle(v)) {
          breaks_.insert({iv->StartExpr(), iv->DurationExpr(), iv->PerformedExpr()});
        }
      }
    }
    for (int d = 0; d < static_cast<int>(dims.size()); ++d) {
      for (int64_t i = 0; i < size + model.vehicles(); ++i) {
        put(dims[d]->CumulVar(i), kUcCum, i, d);
        if (i < size) put(dims[d]->SlackVar(i), kUcSlack, i, d);
      }
    }
  }

  // The variable of an atom node.
  IntVar* VarOf(const FastIlsUcNode& x) const {
    switch (x.op) {
      case kUcNext: return model_.NextVar(x.a);
      case kUcVeh: return model_.VehicleVar(x.a);
      case kUcAct: return model_.ActiveVar(x.a);
      case kUcUsed: return model_.ActiveVehicleVar(x.a);
      case kUcCum: return model_.GetDimensions()[x.dim]->CumulVar(x.a);
      default: return model_.GetDimensions()[x.dim]->SlackVar(x.a);
    }
  }

  bool Parse(FastIlsUcModel* out);  // routing_ils_fast_uc_rules.inc
  FastIlsUcBuilder& builder() { return b_; }

 private:
  struct AtomId {
    FastIlsUcOp op;
    int a, dim;
  };
  int Fail(const std::string& what) {
    if (why_.empty()) why_ = what;
    return -1;
  }
  int Atom(const IntExpr* v) {  // -1: not a variable of the routing model
    const auto it = atoms_.find(v);
    if (it == atoms_.end()) return -1;
    const auto memo = memo_.find(v);
    if (memo != memo_.end()) return memo->second;
    const AtomId& id = it->second;
    FastIlsUcNode x;
    x.op = id.op;
    x.a = id.a;
    x.dim = id.dim;
    int node;
    if (id.op == kUcVeh && model_.IsStart(id.a)) {
      node = b_.Const(model_.VehicleIndex(id.a));
    } else if (id.op == kUcVeh && model_.IsEnd(id.a)) {
      node = b_.Const(model_.VehicleIndex(id.a));
    } else if (id.op == kUcAct && model_.IsStart(id.a)) {
      node = b_.Const(1);
    } else {
      node = b_.Add(x);
    }
    memo_[v] = node;
    return node;
  }
  bool Known(const IntExpr* v) const { return atoms_.count(v) > 0; }
  int Expr(IntExpr* e);                 // node of an expression, -1: failed
  int Var(IntVar* v);
  bool Sum(const FastIlsUcShape& s, int* node);  // sum / scalar product
  int Value(const FastIlsUcShape& s);   // function f of a constraint f == target
  int Literal(const FastIlsUcShape& s);  // node 0 / 1: the constraint holds
  bool Defines(int k, bool plain_equality);
  bool Domain(IntVar* v, int node, const std::string& text);  // v's own domain
  bool BreakCast(const FastIlsUcShape& s) const;
  bool Handled(const FastIlsUcShape& s) const;  // by older fast-path code
  bool Top(int node, const std::string& text);

  const RoutingModel& model_;
  const FastIlsUcRaw& raw_;
  FastIlsUcBuilder b_;
  std::unordered_map<const IntExpr*, AtomId> atoms_;
  std::unordered_map<const IntExpr*, int> memo_;
  // Definition of a user variable: user constraint k (>= 0), or watcher
  // -1 - w and the watched value.
  std::unordered_map<const IntExpr*, std::pair<int, int64_t>> def_;
  std::unordered_set<const IntExpr*> open_;  // being parsed (cycles)
  std::unordered_set<const IntExpr*> breaks_;  // of the break intervals
  FastIlsUcModel* out_ = nullptr;
  std::string why_;
};

int FastIlsUcParser::Expr(IntExpr* e) {
  if (e == nullptr) return Fail("missing argument");
  if (const int a = Atom(e); a >= 0) return a;
  if (e->Bound()) return b_.Const(e->Min());
  if (const auto it = memo_.find(e); it != memo_.end()) return it->second;
  if (!open_.insert(e).second) return Fail("circular definition");
  int node = -1;
  if (e->IsVar()) {
    node = Var(e->Var());
  } else {
    const FastIlsUcShape s = FastIlsUcShapeOf(e);
    using V = ModelVisitor;
    if (!s.ok) return Fail("expression " + s.type);
    if (s.type == V::kSum || s.type == V::kDifference || s.type == V::kProduct ||
        s.type == V::kMin || s.type == V::kMax) {
      const bool two = s.left != nullptr;
      const int x = Expr(two ? s.left : s.expr);
      if (x < 0) return -1;
      const int y = two ? Expr(s.right) : b_.Const(s.value);
      if (y < 0) return -1;
      if (s.type == V::kSum) node = b_.Lin({{x, 1}, {y, 1}}, 0);
      if (s.type == V::kDifference) {  // value - expression with one argument
        node = b_.Lin({{x, two ? 1 : -1}, {y, two ? -1 : 1}}, 0);
      }
      if (s.type == V::kProduct) node = b_.Mul(x, y);
      if (s.type == V::kMin) node = b_.Many(kUcMin, {x, y});
      if (s.type == V::kMax) node = b_.Many(kUcMax, {x, y});
    } else if (s.type == V::kOpposite || s.type == V::kAbs ||
               s.type == V::kSquare) {
      const int x = Expr(s.expr);
      if (x < 0) return -1;
      node = s.type == V::kOpposite ? b_.Lin({{x, -1}}, 0)
             : s.type == V::kAbs    ? b_.Many(kUcAbs, {x})
                                    : b_.Mul(x, x);
    } else if (s.type == V::kScalProd) {
      if (!Sum(s, &node)) return -1;
    } else {
      return Fail("expression " + s.type);
    }
  }
  if (node < 0) return -1;
  open_.erase(e);
  memo_[e] = node;
  return node;
}

int FastIlsUcParser::Var(IntVar* v) {
  const FastIlsUcShape s = FastIlsUcShapeOf(v);
  if (!s.ok || !s.type.empty()) return Fail("variable " + v->DebugString());
  int node = -1;
  if (!s.op.empty()) {
    const int x = Expr(s.base);
    if (x < 0) return -1;
    if (s.op == ModelVisitor::kSumOperation) return b_.Lin({{x, 1}}, s.value);
    if (s.op == ModelVisitor::kDifferenceOperation) {
      return b_.Lin({{x, -1}}, s.value);
    }
    if (s.op == ModelVisitor::kProductOperation) {
      return b_.Lin({{x, s.value}}, 0);
    }
    if (s.op == ModelVisitor::kTraceOperation) return x;
    return Fail("variable operation " + s.op);
  }
  if (s.cast != nullptr) {
    node = Expr(s.cast);
  } else if (const auto it = def_.find(v); it != def_.end()) {
    const auto [k, value] = it->second;
    if (k >= 0) {
      node = Value(raw_.user[k]);
      if (node == -1 && why_.empty()) {  // plain equality left == right
        const FastIlsUcShape& e = raw_.user[k];
        node = Expr(e.left == v ? e.right : e.left);
      }
    } else {
      const FastIlsUcShape& w = raw_.watch[-1 - k];
      const int x = Expr(w.var);
      if (x < 0) return -1;
      node = b_.In(x, w.type == ModelVisitor::kVarValueWatcher
                          ? std::vector<FastIlsUcRange>{{value, value}}
                          : std::vector<FastIlsUcRange>{{value, kFastIlsUcMax}});
    }
  } else {
    return Fail("free variable " + v->DebugString().substr(0, 60));
  }
  if (node < 0) return -1;
  return Domain(v, node, "domain of " + v->DebugString().substr(0, 60)) ? node : -1;
}

}  // namespace
