// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the user
// constraints evaluated on a plan straight from what the solver lists
// (FastIlsUcRaw), without the nodes the parser made of them: a constraint that
// was read wrongly, or skipped as already known, is caught here. Visits left out
// have the values that are returned for them.
namespace {

class FastIlsTcSource {
 public:
  explicit FastIlsTcSource(const FastIlsTc& m) : m_(m) {
    const RoutingModel& model = m.model;
    if (m.raw.user.empty() && m.raw.watch.empty() && m.cts.empty()) return;
    const int64_t size = model.Size();
    const auto& dims = model.GetDimensions();
    atoms_.reserve((size + model.vehicles()) * (3 + 2 * dims.size()));
    for (int64_t i = 0; i < size + model.vehicles(); ++i) {
      atoms_.insert({model.VehicleVar(i), {kUcVeh, i, -1}});
      for (int k = 0; k < static_cast<int>(dims.size()); ++k) {
        atoms_.insert({dims[k]->CumulVar(i), {kUcCum, i, k}});
        if (i < size) atoms_.insert({dims[k]->SlackVar(i), {kUcSlack, i, k}});
      }
      if (i >= size) continue;
      atoms_.insert({model.NextVar(i), {kUcNext, i, -1}});
      atoms_.insert({model.ActiveVar(i), {kUcAct, i, -1}});
    }
    for (int v = 0; v < model.vehicles(); ++v) {
      atoms_.insert({model.ActiveVehicleVar(v), {kUcUsed, v, -1}});
    }
    for (const FastIlsUcShape& s : m.raw.user) {
      if (s.target != nullptr && s.ok && Free(s.target, s.type == ModelVisitor::kLinkExprVar)) {
        def_[s.target] = {&s, 0, false};
      }
    }
    for (const FastIlsUcShape& s : m.raw.watch) {
      for (size_t j = 0; j < s.vars.size(); ++j) def_.insert({s.vars[j], {&s, s.values[j], true}});
    }
    for (const FastIlsUcShape& s : m.raw.user) {
      if (s.type != ModelVisitor::kEquality || !s.ok || s.left == nullptr || s.right == nullptr) {
        continue;
      }
      IntExpr* const v = Free(s.left, false) ? s.left : Free(s.right, false) ? s.right : nullptr;
      if (v != nullptr) def_[v] = {&s, 0, false};
    }
  }

  // "" or the first constraint broken. *unknown: one that cannot be evaluated.
  // all: goes on after an error, to find those.
  std::string Broken(const FastIlsTcPlan& p, bool* unknown, bool all = false) {
    Begin(p);
    for (const FastIlsUcShape& s : m_.raw.user) {
      if (!Holds(s)) error_ = FastIlsTcText(s.text.substr(0, 120));
      if (unknown_ || (!all && !error_.empty())) break;
    }
    for (const FastIlsUcShape& s : m_.raw.watch) {  // literals bound by hand
      if (unknown_ || (!all && !error_.empty())) break;
      for (size_t j = 0; j < s.vars.size(); ++j) {
        if (!s.vars[j]->Bound()) continue;
        const FastIlsUcRange r = Literal(s, s.values[j]);
        if (s.vars[j]->Min() < r.lo || s.vars[j]->Min() > r.hi) error_ = "bound literal";
      }
    }
    *unknown = unknown_;
    return error_;
  }

  // Of one expression; {kFastIlsUcMin, kFastIlsUcMax}: not known.
  FastIlsUcRange Value(const FastIlsTcPlan& p, const IntExpr* e) {
    Begin(p);
    const FastIlsUcRange r = Of(e);
    return unknown_ ? FastIlsUcRange{kFastIlsUcMin, kFastIlsUcMax} : r;
  }

 private:
  using Range = FastIlsUcRange;
  using V = ModelVisitor;
  struct Atom {
    FastIlsUcOp op;
    int64_t i;
    int dim;
  };
  struct Def {
    const FastIlsUcShape* s;
    int64_t value;
    bool watch;
  };

  void Begin(const FastIlsTcPlan& p) {
    p_ = &p;
    unknown_ = false;
    depth_ = 0;
    error_.clear();
    memo_.clear();
  }
  bool Free(const IntExpr* e, bool link) const {
    if (!e->IsVar() || e->Bound() || atoms_.count(e) > 0 || def_.count(e) > 0) return false;
    const FastIlsUcShape v = FastIlsUcShapeOf(e);
    return v.ok && v.type.empty() && v.op.empty() && (v.cast == nullptr || link);
  }
  Range Unknown() {
    unknown_ = true;
    return {0, 0};
  }

  Range AtomValue(const Atom& a) const {
    const FastIlsTcPlan& p = *p_;
    if (a.op == kUcNext) return {p.next[a.i], p.next[a.i]};
    if (a.op == kUcUsed) return {!p.routes[a.i].empty(), !p.routes[a.i].empty()};
    const int64_t v = p.vehicle[a.i];
    if (a.op == kUcVeh) return {v, v};
    if (a.op == kUcAct) return {v >= 0, v >= 0};
    const RoutingDimension& dim = *m_.model.GetDimensions()[a.dim];
    if (v < 0) {
      const int64_t x = a.op == kUcCum ? p.cumul[a.dim][a.i] : dim.SlackVar(a.i)->Min();
      return {x, x};
    }
    const std::vector<int64_t>& c = p.cumul[a.dim];
    if (a.op == kUcCum) return {c[a.i], c[a.i]};
    const int64_t s = c[p.next[a.i]] - c[a.i] - dim.GetTransitValue(a.i, p.next[a.i], v);
    return {s, s};
  }

  Range Of(const IntExpr* e) {
    if (e == nullptr || depth_ > 200) return Unknown();
    if (const auto it = atoms_.find(e); it != atoms_.end()) return AtomValue(it->second);
    if (e->Bound()) return {e->Min(), e->Min()};
    if (const auto it = memo_.find(e); it != memo_.end()) return it->second;
    ++depth_;
    const FastIlsUcShape s = FastIlsUcShapeOf(e);
    const Range r = !s.ok ? Unknown() : e->IsVar() ? OfVar(e, s) : OfExpr(s);
    --depth_;
    return memo_[e] = r;
  }

  Range OfVar(const IntExpr* e, const FastIlsUcShape& s) {
    Range r;
    if (!s.type.empty()) return Unknown();
    if (!s.op.empty()) {
      const Range x = Of(s.base);
      if (s.op == V::kSumOperation) {
        r = {CapAdd(x.lo, s.value), CapAdd(x.hi, s.value)};
      } else if (s.op == V::kDifferenceOperation) {
        r = {CapSub(s.value, x.hi), CapSub(s.value, x.lo)};
      } else if (s.op == V::kProductOperation) {
        r = FastIlsUcScale(x, s.value);
      } else if (s.op == V::kTraceOperation) {
        r = x;
      } else {
        return Unknown();
      }
    } else if (s.cast != nullptr) {
      r = Of(s.cast);
    } else if (const auto it = def_.find(e); it != def_.end()) {
      const FastIlsUcShape& d = *it->second.s;
      if (it->second.watch) {
        r = Literal(d, it->second.value);
      } else if (d.target == nullptr) {  // plain equality
        r = Of(d.left == e ? d.right : d.left);
      } else {
        r = Function(d);
      }
    } else {
      return Unknown();
    }
    // The domain of the variable is a constraint too.
    if (unknown_ || !error_.empty()) return r;
    const IntVar* const v = const_cast<IntExpr*>(e)->Var();
    if (r.lo == r.hi ? !v->Contains(r.lo) : r.lo > e->Max() || r.hi < e->Min()) {
      error_ = "domain of " + e->DebugString().substr(0, 60);
    }
    return r;
  }

  Range OfExpr(const FastIlsUcShape& s) {
    if (s.type == V::kScalProd) return Sum(s);
    const bool two = s.left != nullptr;
    const Range x = Of(two ? s.left : s.expr);
    if (s.type == V::kOpposite) return FastIlsUcScale(x, -1);
    if (s.type == V::kAbs) return FastIlsTcAbs(x);
    if (s.type == V::kSquare) {
      const Range a = FastIlsTcAbs(x);
      return {CapProd(a.lo, a.lo), CapProd(a.hi, a.hi)};
    }
    const Range y = two ? Of(s.right) : Range{s.value, s.value};
    // value - expression with one argument
    const std::optional<Range> r =
        s.type == V::kDifference && !two ? FastIlsTcCombine(s.type, y, x)
                                         : FastIlsTcCombine(s.type, x, y);
    return r ? *r : Unknown();
  }
  Range Sum(const FastIlsUcShape& s) {
    Range r{0, 0};
    for (size_t k = 0; k < s.vars.size(); ++k) {
      const Range x = FastIlsUcScale(Of(s.vars[k]), s.coefs.empty() ? 1 : s.coefs[k]);
      r = {CapAdd(r.lo, x.lo), CapAdd(r.hi, x.hi)};
    }
    return r;
  }
  Range In(const Range& x, const std::vector<Range>& in) const {
    const int k = FastIlsUcInside(in, x);
    return {k == 1, k != 0};
  }
  Range Literal(const FastIlsUcShape& w, int64_t value) {
    return In(Of(w.var), {{value, w.type == V::kVarValueWatcher ? value : kFastIlsUcMax}});
  }

  // f of a constraint f == target.
  Range Function(const FastIlsUcShape& s) {
    if (s.type == V::kSumEqual || s.type == V::kScalProdEqual) return Sum(s);
    if (s.type == V::kLinkExprVar) return Of(s.expr);
    if (s.type == V::kAbsEqual) return FastIlsTcAbs(Of(s.expr));
    if (s.type != V::kMinEqual && s.type != V::kMaxEqual) return Relation(s);
    if (s.vars.empty()) return Unknown();
    Range r = Of(s.vars[0]);
    for (IntVar* const v : s.vars) {
      const Range x = Of(v);
      r = s.type == V::kMinEqual ? Range{std::min(r.lo, x.lo), std::min(r.hi, x.hi)}
                                 : Range{std::max(r.lo, x.lo), std::max(r.hi, x.hi)};
    }
    return r;
  }

  // 1 if the relation of s holds, whatever its target.
  Range Relation(const FastIlsUcShape& s) {
    std::vector<Range> in;
    if (s.type == V::kNotMember || s.type == V::kMember || s.type == V::kIsMember) {
      const bool out = s.type == V::kNotMember || s.text.rfind("NotMember", 0) == 0;
      if (s.type != V::kNotMember) in = FastIlsUcBuilder::Points(s.values);
      for (size_t k = 0; k < s.starts.size(); ++k) in.push_back({s.starts[k], s.ends[k]});
      return In(Of(s.expr), out ? FastIlsUcBuilder::Outside(in) : in);
    }
    if (s.type == V::kBetween || s.type == V::kNotBetween || s.type == V::kIsBetween) {
      in = {{s.min, s.max}};
      return In(Of(s.expr), s.type == V::kNotBetween ? FastIlsUcBuilder::Outside(in) : in);
    }
    Range x;
    int64_t value = s.value;
    if (!s.vars.empty()) {
      x = Sum(s);
      if (s.target != nullptr) {
        const Range t = Of(s.target);
        x = {CapSub(x.lo, t.hi), CapSub(x.hi, t.lo)};
        value = 0;
      }
    } else if (s.left != nullptr && s.right != nullptr) {
      const Range l = Of(s.left), r = Of(s.right);
      x = {CapSub(l.lo, r.hi), CapSub(l.hi, r.lo)};
      value = 0;
    } else {
      if (!s.has_value) return Unknown();
      x = Of(s.expr);
    }
    if (!FastIlsUcRelation(FastIlsUcBase(s.type), value, &in)) return Unknown();
    return In(x, in);
  }

  bool Holds(const FastIlsUcShape& s) {
    if (s.type == V::kTrueConstraint) return true;
    if (s.type == V::kFalseConstraint) return false;
    if (!s.ok) {
      Unknown();
      return true;
    }
    const bool function = s.type == V::kLinkExprVar || s.type == V::kMinEqual ||
                          s.type == V::kMaxEqual || s.type == V::kAbsEqual;
    if (s.target != nullptr && (function || s.vars.empty())) {
      const Range f = Function(s), t = Of(s.target);
      return f.lo <= t.hi && t.lo <= f.hi;
    }
    return !function && Relation(s).hi != 0;
  }

  const FastIlsTc& m_;
  std::unordered_map<const IntExpr*, Atom> atoms_;
  std::unordered_map<const IntExpr*, Def> def_;
  std::unordered_map<const IntExpr*, Range> memo_;
  const FastIlsTcPlan* p_ = nullptr;
  std::string error_;
  bool unknown_ = false;
  int depth_ = 0;
};

}  // namespace
