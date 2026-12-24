// Fragment of routing_ils.cc (textual include): [d25c] user constraints that
// need no check: read by older code (Handled), names of break times (BreakCast),
// or implied by a pickup & delivery pair with alternatives (the
// official pattern Sum(VehicleVar pickups) == Sum(VehicleVar deliveries), or
// VehicleVar(delivery) == Max(VehicleVar pickups)).
namespace {

// A variable that only names the start (end...) of a break: no constraint.
bool FastIlsUcParser::BreakCast(const FastIlsUcShape& s) const {
  if (s.type != ModelVisitor::kLinkExprVar || !s.target->IsVar()) return false;
  const IntVar* const v = s.target->Var();
  const IntExpr* e = s.expr;
  if (e == nullptr || v->Min() > e->Min() || v->Max() < e->Max() ||
      v->Size() != static_cast<uint64_t>(v->Max() - v->Min()) + 1) {
    return false;
  }
  while (e != nullptr && breaks_.count(e) == 0) {
    const FastIlsUcShape x = FastIlsUcShapeOf(e);
    e = x.type == ModelVisitor::kSum ? x.expr : nullptr;  // start + duration
  }
  return e != nullptr;
}

// Constraints that the older code reads: RoutingModelInspector, dock scan.
bool FastIlsUcParser::Handled(const FastIlsUcShape& s) const {
  using V = ModelVisitor;
  if (s.type == V::kCumulative || s.type == V::kDisjunctive) return true;
  const auto atom = [this](const IntExpr* e, FastIlsUcOp op) -> const AtomId* {
    const auto it = e == nullptr ? atoms_.end() : atoms_.find(e);
    return it == atoms_.end() || it->second.op != op ? nullptr : &it->second;
  };
  if (s.type == V::kNotMember) {
    const AtomId* c = atom(s.expr, kUcCum);
    if (c == nullptr) return false;
    const auto& f = model_.GetDimensions()[c->dim]->forbidden_intervals();
    return c->a < static_cast<int>(f.size()) && f[c->a].NumIntervals() > 0;
  }
  if (s.type == V::kEquality) {
    const AtomId* a = atom(s.left, kUcVeh);
    const AtomId* b = atom(s.right, kUcVeh);
    if (a != nullptr && b != nullptr) {
      const auto& same = model_.GetSameVehicleIndicesOfIndex(a->a);
      return std::find(same.begin(), same.end(), b->a) != same.end();
    }
    a = atom(s.left, kUcAct);
    b = atom(s.right, kUcAct);
    if (a == nullptr || b == nullptr) return false;
    const auto& same = model_.GetSameActivityIndicesOfIndex(a->a);
    return std::find(same.begin(), same.end(), b->a) != same.end();
  }
  if (s.type == V::kLessOrEqual) {  // pickup before its own delivery
    const AtomId* a = atom(s.left, kUcCum);
    const AtomId* b = atom(s.right, kUcCum);
    if (a == nullptr || b == nullptr || a->dim != b->dim) return false;
    bool pair = false;
    for (const auto& p : model_.GetPickupAndDeliveryPairs()) {
      pair |= p.pickup_alternatives == std::vector<int64_t>{a->a} &&
              p.delivery_alternatives == std::vector<int64_t>{b->a};
    }
    if (!pair) return false;
    for (const int h : model_.GetDimensions()[a->dim]->GetPathPrecedenceGraph()[a->a]) {
      if (h == b->a) return true;
    }
  }
  return false;
}

// Indices of the VehicleVar atoms below node id; false if any other atom.
bool FastIlsUcVehicles(const FastIlsUcModel& uc, int id, std::set<int>* out) {
  const FastIlsUcNode& x = uc.nodes[id];
  if (x.op == kUcVeh) out->insert(x.a);
  if (x.Atom() && x.op != kUcVeh) return false;
  for (const int y : x.kid) {
    if (!FastIlsUcVehicles(uc, y, out)) return false;
  }
  return true;
}

// The pair leaves nothing or one pickup and one delivery on one vehicle
// (FastIlsPdaltOk refuses any other use of alternatives). Top node `id` holds
// in all these states.
bool FastIlsUcPairImplies(const RoutingModel& model, const FastIlsUcModel& uc,
                          int id, const PickupDeliveryPair& pair) {
  const auto holds = [&](int64_t p, int64_t d, int v) {
    const FastIlsUcRange r = FastIlsUcEval(
        uc.nodes, id,
        [&](const FastIlsUcNode& x) {
          const int64_t y = x.a == p || x.a == d ? v : -1;
          return FastIlsUcRange{y, y};
        },
        [](const FastIlsUcNode&) { return kFastIlsUcMax; });
    return r.lo != 0;
  };
  if (!holds(-1, -1, -1)) return false;
  for (const int64_t p : pair.pickup_alternatives) {
    for (const int64_t d : pair.delivery_alternatives) {
      for (int v = 0; v < model.vehicles(); ++v) {
        if (!holds(p, d, v)) return false;
      }
    }
  }
  return true;
}

void FastIlsUcDropImplied(const RoutingModel& model, FastIlsUcModel* uc) {
  std::unordered_map<int64_t, const PickupDeliveryPair*> pair_of;
  for (const PickupDeliveryPair& pair : model.GetPickupAndDeliveryPairs()) {
    if (pair.pickup_alternatives.size() < 2 && pair.delivery_alternatives.size() < 2) {
      continue;
    }
    for (const auto* side : {&pair.pickup_alternatives, &pair.delivery_alternatives}) {
      for (const int64_t i : *side) {
        const auto [it, fresh] = pair_of.insert({i, &pair});
        if (!fresh) it->second = nullptr;  // in two pairs
      }
    }
  }
  if (pair_of.empty()) return;
  size_t kept = 0;
  for (size_t t = 0; t < uc->tops.size(); ++t) {
    std::set<int> visits;
    bool implied = FastIlsUcVehicles(*uc, uc->tops[t], &visits) && !visits.empty();
    const PickupDeliveryPair* pair = nullptr;
    for (const int i : visits) {
      const auto it = pair_of.find(i);
      const PickupDeliveryPair* p = it == pair_of.end() ? nullptr : it->second;
      implied &= p != nullptr && (pair == nullptr || pair == p);
      pair = p;
    }
    if (implied && FastIlsUcPairImplies(model, *uc, uc->tops[t], *pair)) continue;
    if (kept != t) uc->texts[kept] = std::move(uc->texts[t]);
    uc->tops[kept++] = uc->tops[t];
  }
  uc->tops.resize(kept);
  uc->texts.resize(kept);
}

}  // namespace
