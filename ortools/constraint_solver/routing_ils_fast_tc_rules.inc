// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the user
// constraints on vehicles and activity, checked by their meaning, whatever
// their form: they must hold in every plan of an order, and forbid each of the
// broken ones. Constraints on one visit are kept for the windows.
namespace {

void FastIlsTcAtoms(const std::vector<FastIlsUcNode>& nodes, int id,
                    std::vector<const FastIlsUcNode*>* out) {
  const FastIlsUcNode& x = nodes[id];
  if (x.Atom()) out->push_back(&x);
  for (const int y : x.kid) FastIlsTcAtoms(nodes, y, out);
}

// SlackVar(i) <= x on the time dimension: true, kept in m->slack.
bool FastIlsTcSlackRule(FastIlsTc* m, int top) {
  const FastIlsUcNode& x = m->uc.nodes[top];
  if (x.op != kUcIn || x.in.size() != 1 || x.in[0].lo > 0 || x.in[0].hi < 0) return false;
  const FastIlsUcNode& y = m->uc.nodes[x.kid[0]];
  if (y.op != kUcSlack || y.dim != m->time_dim || y.a >= m->model.Size() ||
      m->role[y.a].order < 0) {
    return false;
  }
  m->slack[y.a] = std::min(m->slack[y.a], x.in[0].hi);
  return true;
}

// Sorts m->uc.tops: node_tops, order_tops, or synchronization of a hub (sync).
bool FastIlsTcSortTops(FastIlsTc* m, std::vector<FastIlsTcSync>* sync) {
  m->node_tops.assign(m->role.size(), {});
  m->order_tops.assign(m->orders.size(), {});
  m->slack.assign(m->role.size(), kTcNoLimit);
  std::vector<const FastIlsUcNode*> atoms;
  for (int t = 0; t < static_cast<int>(m->uc.tops.size()); ++t) {
    const std::string& text = m->uc.texts[t];
    const std::string bad = "user constraint not known: " + text;
    atoms.clear();
    FastIlsTcAtoms(m->uc.nodes, m->uc.tops[t], &atoms);
    if (FastIlsTcSlackRule(m, m->uc.tops[t])) continue;
    int64_t one = -1;
    int order = -1;
    bool single = true, plain = true, position = true;
    for (const FastIlsUcNode* const x : atoms) {
      if (x->op != kUcVeh && x->op != kUcAct && x->op != kUcCum) return m->Fail(bad);
      if (x->a >= m->model.Size() || m->role[x->a].order < 0) return m->Fail(bad);
      if (order >= 0 && order != m->role[x->a].order) return m->Fail(bad);
      order = m->role[x->a].order;
      single &= one < 0 || one == x->a;
      one = x->a;
      plain &= x->op != kUcCum;
      position &= x->op != kUcCum || x->dim == m->position_dim;
      if (x->op == kUcCum && x->dim != m->time_dim && x->dim != m->position_dim) {
        return m->Fail(bad);
      }
    }
    if (atoms.empty()) return m->Fail(bad);
    if (single && (plain || !position)) {
      m->node_tops[one].push_back(m->uc.tops[t]);
      continue;
    }
    if (plain || position) {
      m->order_tops[order].push_back(m->uc.tops[t]);
      continue;
    }
    const FastIlsUcNode *a = nullptr, *b = nullptr;
    FastIlsUcRange in;
    if (!FastIlsUcDiff(m->uc, t, &a, &b, &in) || a->op != kUcCum || b->op != kUcCum) {
      return m->Fail(bad);
    }
    const FastIlsTcRole &ra = m->role[a->a], &rb = m->role[b->a];
    if (ra.hub < 0 || ra.hub != rb.hub || ra.kind == rb.kind) return m->Fail(bad);
    if (ra.kind == kTcL) {
      sync->push_back({b->a, in.lo, in.hi});
    } else {
      sync->push_back({a->a, in.hi == kFastIlsUcMax ? kFastIlsUcMin : -in.hi,
                       in.lo == kFastIlsUcMin ? kFastIlsUcMax : -in.lo});
    }
  }
  return true;
}

}  // namespace
