// Fragment of routing_ils.cc (textual include): [d25c] FastIlsUcPrepare, first
// thing done by FastIlsIsApplicable: reads the user constraints, turns those on
// one variable into its domain (they imply it), then compares the variable
// domains with those the routing model gives (NextVar.RemoveValues, ...).
namespace {

// Restricts v to the ranges `in`; false if no value is left.
bool FastIlsUcCut(IntVar* v, const std::vector<FastIlsUcRange>& in) {
  bool some = false;
  for (const FastIlsUcRange& r : in) {
    const int64_t lo = std::max(r.lo, v->Min()), hi = std::min(r.hi, v->Max());
    for (int64_t x = lo; x <= hi && x - lo < 100000 && !some; ++x) {
      some = v->Contains(x);
    }
  }
  if (!some) return false;
  const std::vector<FastIlsUcRange> out = FastIlsUcBuilder::Outside(in);
  for (const FastIlsUcRange& r : out) {
    if (r.lo > v->Max() || r.hi < v->Min()) continue;
    if (r.lo <= v->Min()) {
      v->SetMin(r.hi + 1);
    } else if (r.hi >= v->Max()) {
      v->SetMax(r.lo - 1);
    } else {
      v->RemoveInterval(r.lo, r.hi);
    }
  }
  return true;
}

// Top t is "a - b in [lo, hi]" (a, b atoms; +-infinity: kFastIlsUcMin / Max).
// False for any other form. a, b keep the order written in the node.
bool FastIlsUcDiff(const FastIlsUcModel& uc, int t, const FastIlsUcNode** a,
                   const FastIlsUcNode** b, FastIlsUcRange* in) {
  const FastIlsUcNode& top = uc.nodes[uc.tops[t]];
  if (top.op != kUcIn || top.in.size() != 1) return false;
  const FastIlsUcNode& x = uc.nodes[top.kid[0]];
  if (x.op != kUcLin || x.kid.size() != 2 || x.coef[0] != -x.coef[1] ||
      std::abs(x.coef[0]) != 1) {
    return false;
  }
  const int first = x.coef[0] == 1 ? 0 : 1;
  *a = &uc.nodes[x.kid[first]];
  *b = &uc.nodes[x.kid[1 - first]];
  if (!(*a)->Atom() || !(*b)->Atom()) return false;
  const FastIlsUcRange r = top.in[0];
  in->lo = r.lo == kFastIlsUcMin ? r.lo : CapSub(r.lo, x.k);
  in->hi = r.hi == kFastIlsUcMax ? r.hi : CapSub(r.hi, x.k);
  return true;
}

// Moves the constraints on a single variable into its domain, and
// SlackVar(a, i) == SlackVar(b, i) into uc->twins, the links of a visit to a
// free start into uc->links.
bool FastIlsUcUnary(const RoutingModel& model, const FastIlsUcParser& parser,
                    FastIlsUcModel* uc) {
  size_t kept = 0;
  for (size_t t = 0; t < uc->tops.size(); ++t) {
    const FastIlsUcNode& top = uc->nodes[uc->tops[t]];
    bool taken = false;
    if (top.op == kUcIn) {
      const FastIlsUcNode& x = uc->nodes[top.kid[0]];
      if (x.Atom() && x.op != kUcUsed) {
        if (!FastIlsUcCut(parser.VarOf(x), top.in)) {
          uc->why = "never holds: " + uc->texts[t];
          return false;
        }
        taken = true;
      } else {
        const FastIlsUcNode *a = nullptr, *b = nullptr;
        FastIlsUcRange in;
        const bool diff = FastIlsUcDiff(*uc, t, &a, &b, &in);
        if (diff && in.lo == 0 && in.hi == 0 && a->op == kUcSlack &&
            b->op == kUcSlack && a->a == b->a) {
          uc->twins.push_back({a->dim, b->dim, a->a});
          taken = true;
        } else if (diff && a->op == kUcCum && b->op == kUcCum && a->dim == b->dim) {
          if (in.hi == kFastIlsUcMax) {  // a - b >= lo: b - a <= -lo
            std::swap(a, b);
            in = {CapOpp(in.hi), CapOpp(in.lo)};
          }
          taken = in.lo <= -kFastIlsUcMax && in.hi != kFastIlsUcMax &&
                  model.IsStart(b->a) && !model.IsStart(a->a) &&
                  !model.IsEnd(a->a) && !parser.VarOf(*b)->Bound();
          if (taken) {
            uc->links.push_back({a->dim, a->a, model.VehicleIndex(b->a), in.hi});
          }
        }
      }
    }
    if (taken) continue;
    if (kept != t) uc->texts[kept] = std::move(uc->texts[t]);
    uc->tops[kept++] = uc->tops[t];
  }
  uc->tops.resize(kept);
  uc->texts.resize(kept);
  return true;
}

// Domains of the routing variables against those RoutingModel gives them.
bool FastIlsUcDomains(const RoutingModel& model, FastIlsUcModel* uc) {
  const int64_t size = model.Size();
  const int nv = model.vehicles();
  const auto fail = [uc](const std::string& why) {
    uc->why = why;
    return false;
  };
  const auto top = [uc](FastIlsUcOp op, int a, int64_t lo, int64_t hi,
                        const std::string& text) {
    FastIlsUcNode x, in;
    x.op = op;
    x.a = a;
    uc->nodes.push_back(x);
    in.op = kUcIn;
    in.kid = {static_cast<int>(uc->nodes.size()) - 1};
    in.in = {{lo, hi}};
    uc->nodes.push_back(in);
    uc->tops.push_back(static_cast<int>(uc->nodes.size()) - 1);
    uc->texts.push_back(text);
  };
  for (int64_t i = 0; i < size; ++i) {
    IntVar* const next = model.NextVar(i);
    IntVar* const active = model.ActiveVar(i);
    const bool start = model.IsStart(i);
    bool must = !start && model.VehicleVar(i)->Min() >= 0;
    if (next->Size() != static_cast<uint64_t>(size + nv)) {
      bool some = false;  // some value allowed besides i itself
      for (int64_t j = 0; j < size + nv; ++j) {
        if (next->Contains(j)) {
          some |= j != i;
        } else if (j == i) {
          must |= !start;
        } else if (start && j == model.End(model.VehicleIndex(i))) {
          top(kUcUsed, model.VehicleIndex(i), 1, 1, "vehicle used (NextVar)");
          uc->next_cut = true;
        } else {
          uc->next_cut = true;
        }
      }
      if (!some) {
        if (start || active->Min() == 1) return fail("NextVar without value");
        active->SetMax(0);  // implied: the index is left out
      }
    }
    if (must && active->Min() == 0) {
      if (active->Max() == 0) return fail("inactive index that must be served");
      active->SetMin(1);  // implied by the domain of NextVar / VehicleVar
    }
  }
  for (int v = 0; v < nv; ++v) {
    const IntVar* const used = model.ActiveVehicleVar(v);
    if (used->Bound()) {
      top(kUcUsed, v, used->Min(), used->Max(), "ActiveVehicleVar domain");
    }
    const IntVar* const count = model.VehicleRouteConsideredVar(v);
    if (count->Bound() &&
        !(count->Min() == 1 && model.IsVehicleUsedWhenEmpty(v))) {
      return fail("VehicleRouteConsideredVar domain");
    }
  }
  // v narrower than the expression it was cast from: cut by the user.
  const auto cut = [&model](const IntVar* v) {
    const IntExpr* const e = model.solver()->CastExpression(v);
    return e != nullptr && (v->Max() < e->Max() || v->Min() > e->Min());
  };
  for (const RoutingDimension* const dim : model.GetDimensions()) {
    std::vector<int> reps;  // one vehicle per class
    std::vector<char> seen(nv + 1, 0);
    for (int v = 0; v < nv && dim->IsUnary(); ++v) {
      char& s = seen[std::min<int64_t>(dim->vehicle_to_class(v), nv)];
      if (!s) reps.push_back(v);
      s = 1;
    }
    int64_t least = 0;  // not unary: the same minimum at all indices, 0 or none
    for (int64_t i = 0; i < size; ++i) {
      if (dim->FixedTransitVar(i)->Min() == kFastIlsUcMin) least = kFastIlsUcMin;
    }
    for (int64_t i = 0; i < size; ++i) {  // transits are only read as arcs
      const IntVar* const fixed = dim->FixedTransitVar(i);
      int64_t lo = reps.empty() ? least : kFastIlsUcMax, hi = lo;
      for (const int v : reps) {
        const int64_t t = dim->GetUnaryTransitEvaluator(v)(i);
        hi = v == reps[0] ? t : std::max(hi, t);
        lo = std::min(lo, t);
      }
      // CloseModel fixes the transits that do not depend on the vehicle.
      const bool own = !reps.empty() && lo == hi && fixed->Bound() && fixed->Min() == lo;
      if ((!own && (fixed->Min() > lo || fixed->Max() != kFastIlsUcMax)) ||
          cut(dim->TransitVar(i))) {
        return fail("TransitVar domain of " + dim->name());
      }
    }
  }
  if (model.CostVar() != nullptr && cut(model.CostVar())) {
    return fail("CostVar domain");
  }
  return true;
}

// Marks the kUcLin over end cumuls of one dimension with coefficients > 0.
void FastIlsUcMarkEnds(const RoutingModel& model, FastIlsUcModel* uc) {
  for (FastIlsUcNode& x : uc->nodes) {
    if (x.op != kUcLin || x.kid.size() < 2) continue;
    x.ends = true;
    for (size_t i = 0; i < x.kid.size(); ++i) {
      const FastIlsUcNode& y = uc->nodes[x.kid[i]];
      x.ends &= x.coef[i] > 0 && y.op == kUcCum && model.IsEnd(y.a);
      if (x.ends) x.ends = i == 0 || y.dim == x.dim;
      if (i == 0) x.dim = y.dim;
      if (!x.ends) break;
    }
    if (!x.ends) x.dim = -1;
  }
}

std::shared_ptr<const FastIlsUcModel> FastIlsUcGet(const RoutingModel& model) {
  FastIlsOwnRegistry& registry = FastIlsOwn();
  std::lock_guard<std::mutex> lock(registry.mu);
  const auto it = registry.map.find(&model);
  return it == registry.map.end() ? nullptr : it->second.uc;
}

bool FastIlsUcPrepare(const RoutingModel& model) {
  auto uc = std::make_shared<FastIlsUcModel>();
  const std::shared_ptr<const FastIlsUcRaw> raw = FastIlsUcCollect(model);
  if (!raw->complete) {
    uc->why = "constraints of the solver that cannot be listed";
  } else {
    bool ok = true;
    if (raw->num_user > 0) {
      FastIlsUcParser parser(model, *raw);
      ok = parser.Parse(uc.get()) && FastIlsUcUnary(model, parser, uc.get());
      if (ok) FastIlsUcDropImplied(model, uc.get());
    }
    if (ok && FastIlsUcDomains(model, uc.get())) FastIlsUcMarkEnds(model, uc.get());
  }
  // Path precedences that RoutingModelInspector read from a kept constraint:
  // CumulVar(a) <= CumulVar(b) on one dimension, its only pattern.
  for (int t = 0; t < static_cast<int>(uc->tops.size()); ++t) {
    const FastIlsUcNode *a = nullptr, *b = nullptr;
    FastIlsUcRange in;
    if (!FastIlsUcDiff(*uc, t, &a, &b, &in) || a->op != kUcCum ||
        b->op != kUcCum || a->dim != b->dim) {
      continue;
    }
    if (in.hi <= 0) uc->prec.push_back({a->dim, a->a, b->a});
    if (in.lo >= 0) uc->prec.push_back({a->dim, b->a, a->a});
  }
  const bool ok = uc->why.empty();
  if (!ok) FastIlsWhy(("user constraint: " + uc->why).c_str());
  FastIlsOwnRegistry& registry = FastIlsOwn();
  std::lock_guard<std::mutex> lock(registry.mu);
  registry.map[&model].uc = std::move(uc);
  return ok;
}

// The path precedence tail -> head of dim comes from a kept user constraint.
bool FastIlsUcPrec(const RoutingModel& model, const RoutingDimension* dim,
                   int64_t tail, int64_t head) {
  const auto uc = FastIlsUcGet(model);
  if (uc == nullptr) return false;
  for (const auto& [d, a, b] : uc->prec) {
    if (model.GetDimensions()[d] == dim && a == tail && b == head) return true;
  }
  return false;
}

}  // namespace
