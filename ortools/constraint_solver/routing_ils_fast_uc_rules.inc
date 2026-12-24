// Fragment of routing_ils.cc (textual include): [d25c] FastIlsUcParser: the
// constraint labels it knows (class in routing_ils_fast_uc_parse.inc).
namespace {

// Ranges of "x REL value" (REL: a label without its Is / Sum / ScalProd part).
bool FastIlsUcRelation(const std::string& rel, int64_t v,
                       std::vector<FastIlsUcRange>* in) {
  using V = ModelVisitor;
  if (rel == V::kEquality) {
    *in = {{v, v}};
  } else if (rel == V::kNonEqual) {
    *in = FastIlsUcBuilder::Outside({{v, v}});
  } else if (rel == V::kLess) {
    *in = {{kFastIlsUcMin, v - 1}};
  } else if (rel == V::kLessOrEqual) {
    *in = {{kFastIlsUcMin, v}};
  } else if (rel == V::kGreater) {
    *in = {{v + 1, kFastIlsUcMax}};
  } else if (rel == V::kGreaterOrEqual) {
    *in = {{v, kFastIlsUcMax}};
  } else {
    return false;
  }
  return true;
}

// Label of the relation inside a reified / sum constraint, "" if none.
std::string FastIlsUcBase(const std::string& type) {
  using V = ModelVisitor;
  if (type == V::kIsEqual || type == V::kSumEqual || type == V::kScalProdEqual) {
    return V::kEquality;
  }
  if (type == V::kIsDifferent) return V::kNonEqual;
  if (type == V::kIsLess) return V::kLess;
  if (type == V::kIsGreater) return V::kGreater;
  if (type == V::kIsLessOrEqual || type == V::kSumLessOrEqual ||
      type == V::kScalProdLessOrEqual) {
    return V::kLessOrEqual;
  }
  if (type == V::kIsGreaterOrEqual || type == V::kSumGreaterOrEqual) {
    return V::kGreaterOrEqual;
  }
  return type;
}

bool FastIlsUcParser::Sum(const FastIlsUcShape& s, int* node) {
  FastIlsUcBuilder::Terms terms;
  for (size_t i = 0; i < s.vars.size(); ++i) {
    const int x = Expr(s.vars[i]);
    if (x < 0) return false;
    terms.push_back({x, s.coefs.empty() ? 1 : s.coefs[i]});
  }
  *node = b_.Lin(terms, 0);
  return true;
}

int FastIlsUcParser::Value(const FastIlsUcShape& s) {
  using V = ModelVisitor;
  if (s.type == V::kSumEqual || s.type == V::kScalProdEqual) {
    int node = -1;
    return Sum(s, &node) ? node : -1;
  }
  if (s.type == V::kMinEqual || s.type == V::kMaxEqual) {
    std::vector<int> kids;
    for (IntVar* const v : s.vars) {
      kids.push_back(Expr(v));
      if (kids.back() < 0) return -1;
    }
    if (kids.empty()) return Fail(s.type + " of nothing");
    return b_.Many(s.type == V::kMinEqual ? kUcMin : kUcMax, kids);
  }
  if (s.type == V::kAbsEqual) {
    const int x = Expr(s.expr);
    return x < 0 ? -1 : b_.Many(kUcAbs, {x});
  }
  if (s.type == V::kLinkExprVar) return Expr(s.expr);
  if (s.type == V::kIsMember || s.type == V::kIsBetween ||
      (s.type != V::kEquality && FastIlsUcBase(s.type) != s.type)) {
    return Literal(s);
  }
  return -1;
}

int FastIlsUcParser::Literal(const FastIlsUcShape& s) {
  using V = ModelVisitor;
  if (!s.ok) return Fail(s.type);
  if (s.type == V::kMember || s.type == V::kIsMember || s.type == V::kNotMember ||
      s.type == V::kBetween || s.type == V::kNotBetween ||
      s.type == V::kIsBetween) {
    const int x = Expr(s.expr);
    if (x < 0) return -1;
    std::vector<FastIlsUcRange> in;
    bool out = s.type == V::kNotMember || s.type == V::kNotBetween;
    if (s.type == V::kNotMember) {
      if (s.starts.empty() || s.starts.size() != s.ends.size()) return Fail(s.type);
      for (size_t i = 0; i < s.starts.size(); ++i) {
        in.push_back({s.starts[i], s.ends[i]});
      }
    } else if (s.type == V::kMember || s.type == V::kIsMember) {
      in = FastIlsUcBuilder::Points(s.values);
      // NotMemberCt has the label of MemberCt: only its text differs.
      if (s.type == V::kMember) {
        if (s.text.rfind("NotMember", 0) == 0) {
          out = true;
        } else if (s.text.rfind("Member", 0) != 0) {
          return Fail(s.type);
        }
      }
    } else {
      in = {{s.min, s.max}};
      if (s.min > s.max) return Fail(s.type);
    }
    return b_.In(x, out ? FastIlsUcBuilder::Outside(in) : in);
  }
  // [left - right] REL 0, [expression] REL value, [sum] REL value / target.
  int x = -1;
  int64_t v = 0;
  const bool sum = !s.vars.empty();
  std::vector<FastIlsUcRange> in;
  if (!FastIlsUcRelation(FastIlsUcBase(s.type), 0, &in)) return Fail(s.type);
  if (sum) {
    if (s.type != V::kSumEqual && s.type != V::kSumLessOrEqual &&
        s.type != V::kSumGreaterOrEqual && s.type != V::kScalProdEqual &&
        s.type != V::kScalProdLessOrEqual) {
      return Fail(s.type);
    }
    if (!Sum(s, &x)) return -1;
    if (s.target != nullptr) {
      const int t = Expr(s.target);
      if (t < 0) return -1;
      x = b_.Lin({{x, 1}, {t, -1}}, 0);
    } else if (!s.has_value) {
      return Fail(s.type);
    }
    v = s.target != nullptr ? 0 : s.value;
  } else if (s.left != nullptr && s.right != nullptr) {
    const int l = Expr(s.left);
    const int r = l < 0 ? -1 : Expr(s.right);
    if (r < 0) return -1;
    x = b_.Lin({{l, 1}, {r, -1}}, 0);
  } else if (s.expr != nullptr && s.has_value) {
    x = Expr(s.expr);
    v = s.value;
  } else {
    return Fail(s.type);
  }
  if (x < 0) return -1;
  FastIlsUcRelation(FastIlsUcBase(s.type), v, &in);
  return b_.In(x, in);
}

// Constraint k defines a variable that has no other meaning yet.
bool FastIlsUcParser::Defines(int k, bool plain_equality) {
  const FastIlsUcShape& s = raw_.user[k];
  const auto free = [this](IntExpr* e, bool link) {
    if (e == nullptr || !e->IsVar() || e->Bound() || Known(e) ||
        def_.count(e) > 0) {
      return false;
    }
    const FastIlsUcShape v = FastIlsUcShapeOf(e);
    return v.ok && v.type.empty() && v.op.empty() && (v.cast == nullptr || link);
  };
  IntExpr* found = nullptr;
  if (plain_equality) {
    if (s.type != ModelVisitor::kEquality || !s.ok) return false;
    if (s.left == nullptr || s.right == nullptr) return false;
    found = free(s.left, false) ? s.left : free(s.right, false) ? s.right : nullptr;
  } else if (s.target != nullptr && s.ok &&
             free(s.target, s.type == ModelVisitor::kLinkExprVar)) {
    found = s.target;
  }
  if (found == nullptr) return false;
  def_[found] = {k, 0};
  return true;
}

bool FastIlsUcParser::Domain(IntVar* v, int node, const std::string& text) {
  const FastIlsUcRange r = b_.Range(node);
  if (v->Size() != static_cast<uint64_t>(v->Max() - v->Min()) + 1) {
    Fail(text + " (holes)");
    return false;
  }
  if (v->Min() <= r.lo && r.hi <= v->Max()) return true;
  return Top(b_.In(node, {{v->Min(), v->Max()}}), text);
}

bool FastIlsUcParser::Top(int node, const std::string& text) {
  if (node < 0) return false;
  if (b_.IsConst(node)) {
    if (b_.nodes[node].k != 0) return true;
    Fail("never holds: " + text);
    return false;
  }
  out_->tops.push_back(node);
  out_->texts.push_back(text);
  return true;
}

bool FastIlsUcParser::Parse(FastIlsUcModel* out) {
  out_ = out;
  const int num = raw_.user.size();
  std::vector<char> defines(num, 0);
  for (int k = 0; k < num; ++k) defines[k] = Defines(k, false);
  for (size_t w = 0; w < raw_.watch.size(); ++w) {
    const FastIlsUcShape& s = raw_.watch[w];
    for (size_t j = 0; j < s.vars.size(); ++j) {
      def_.insert({s.vars[j], {-1 - static_cast<int>(w), s.values[j]}});
    }
  }
  for (int k = 0; k < num; ++k) {
    if (!defines[k]) defines[k] = Defines(k, true);
  }
  for (int k = 0; k < num && why_.empty(); ++k) {
    const FastIlsUcShape& s = raw_.user[k];
    const std::string text = s.text.substr(0, 120);
    if (BreakCast(s)) continue;
    if (defines[k]) {  // parsed even if unused: its domain may be cut
      IntExpr* v = nullptr;
      for (IntExpr* e : {s.target, s.left, s.right}) {
        const auto it = e == nullptr ? def_.end() : def_.find(e);
        if (it != def_.end() && it->second.first == k) v = e;
      }
      Expr(v);
    } else if (s.type != ModelVisitor::kTrueConstraint && !Handled(s)) {
      if (s.type == ModelVisitor::kFalseConstraint) {
        Fail("false constraint");
      } else if (s.type == ModelVisitor::kLinkExprVar ||
                 s.type == ModelVisitor::kMinEqual ||
                 s.type == ModelVisitor::kMaxEqual ||
                 s.type == ModelVisitor::kAbsEqual ||
                 (s.target != nullptr && s.vars.empty())) {
        const int f = Value(s);  // f == target
        const int t = f < 0 ? -1 : Expr(s.target);
        if (t >= 0) Top(b_.In(b_.Lin({{f, 1}, {t, -1}}, 0), {{0, 0}}), text);
        if (t < 0) Fail(s.type);
      } else {
        Top(Literal(s), text);
      }
    }
    if (!why_.empty()) why_ += " in " + text;
  }
  // Watched booleans bound by hand: "variable == value" is then a constraint.
  for (const FastIlsUcShape& s : raw_.watch) {
    if (!why_.empty()) continue;
    for (size_t j = 0; j < s.vars.size(); ++j) {
      if (!s.vars[j]->Bound()) continue;
      if (!Known(s.var)) {  // [d25m]
        Fail("literal bound by hand on an unknown variable");
        break;
      }
      const int64_t w = s.values[j];
      const bool eq = s.type == ModelVisitor::kVarValueWatcher;
      const int x = b_.In(Atom(s.var), {{w, eq ? w : kFastIlsUcMax}});
      Top(b_.In(x, {{s.vars[j]->Min(), s.vars[j]->Min()}}), "bound literal");
    }
  }
  out->nodes = b_.nodes;
  out->why = why_;
  return why_.empty();
}

}  // namespace
