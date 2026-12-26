// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: user constraints
// on intervals. Work of a visit: FixedDurationIntervalVar(CumulVar(i), work
// time, ActiveVar(i)). Stay of an order at a hub: an optional interval from the
// begin of the drop to the end of the take. Cumulative over the works of one
// location: docks; over the stays of one hub: stock.
namespace {

class FastIlsTcWork {
 public:
  explicit FastIlsTcWork(FastIlsTc* m) : m_(*m) {}

  // Roles of the intervals; (*dock)[i]: length of the interval of visit i or -1.
  bool Read(std::vector<int64_t>* dock) {
    dock->assign(m_.role.size(), -1);
    if (m_.cts.empty()) return true;
    for (int64_t i = 0; i < static_cast<int64_t>(m_.role.size()); ++i) {
      if (m_.role[i].order >= 0) cumul_[m_.time->CumulVar(i)] = i;
    }
    for (FastIlsTcCt& c : m_.cts) {
      if (!Kind(&c)) return false;
    }
    // More than the docks there are: such a visit is left out.
    for (const FastIlsTcCt& c : m_.cts) {
      if (c.type != ModelVisitor::kCumulative) continue;
      for (size_t k = 0; k < c.ivs.size(); ++k) {
        if (m_.stay.count(c.ivs[k]) > 0 || c.demands[k] <= c.cap || Idle(c.ivs[k])) continue;
        m_.idle[Work(c.ivs[k])] = 1;  // one of no length too
      }
    }
    FastIlsTcSweep(&m_);
    for (const auto& [iv, i] : m_.work) {
      if (i >= 0 && !m_.idle[i]) (*dock)[i] = iv->DurationMin();
    }
    return Stays();
  }

 private:
  struct Stay {
    int64_t drop = -1, take = -1;
    IntervalVar *begin = nullptr, *end = nullptr;
  };

  bool Bad(const FastIlsTcCt& c) {
    return m_.Fail("interval constraint not known: " + c.text);
  }

  // The meaning of one constraint.
  bool Kind(FastIlsTcCt* c) {
    if (!c->ok) return Bad(*c);
    if (c->type == ModelVisitor::kDisjunctive) {  // what a capacity of 1 gives
      c->type = ModelVisitor::kCumulative;
      c->disjunctive = true;
      c->cap = 1;
      c->demands.assign(c->ivs.size(), 1);
    }
    if (c->type == kFastIlsTcLink) {
      return (Work(c->iv) >= 0 && c->start == c->iv->StartExpr()) || Bad(*c);
    }
    if (c->type == ModelVisitor::kIntervalBinaryRelation) return Side(*c);
    return c->type == ModelVisitor::kCumulative ? Resource(c) : Bad(*c);
  }

  // One end of a stay.
  bool Side(const FastIlsTcCt& c) {
    const bool swap = m_.stay.count(c.left) == 0;
    const IntervalVar* const stay = swap ? c.right : c.left;
    const int64_t i = Work(swap ? c.left : c.right);
    if (i < 0 || m_.stay.count(stay) == 0) return Bad(c);
    Stay& s = stays_[stay];
    int64_t* const side = c.relation == Solver::STARTS_AT_START ? &s.drop
                          : c.relation == Solver::ENDS_AT_END   ? &s.take
                                                                : nullptr;
    if (side == nullptr || *side >= 0) return Bad(c);
    *side = i;
    (side == &s.drop ? s.begin : s.end) = swap ? c.left : c.right;
    return true;
  }

  // Docks or a stock.
  bool Resource(FastIlsTcCt* ct) {
    FastIlsTcCt& c = *ct;
    if (c.ivs.empty()) return true;  // of nothing
    if (c.demands.size() != c.ivs.size() || c.cap < 0) return Bad(c);
    size_t none = 0, some = 0;  // intervals of no length, of some
    bool half = false;  // no two of some demand fit
    for (size_t k = 0; k < c.ivs.size(); ++k) {
      IntervalVar* const iv = c.ivs[k];
      if (Idle(iv) || m_.stay.count(iv) > 0 || c.demands[k] > c.cap) continue;  // left out
      half |= c.demands[k] > c.cap / 2;
      ++(iv->MayBePerformed() && iv->DurationMin() == 0 ? none : some);
    }
    c.points = c.disjunctive && none > 0 && some > 0;
    m_.unsure |= c.points;
    m_.points |= c.points;
    int64_t all = 0;
    for (const int64_t x : c.demands) all = CapAdd(all, x);
    c.stays = m_.stay.count(c.ivs[0]) > 0 && all >= c.cap;
    // With both kinds and several docks the solver refuses plans that fit
    // (its edge finder, used below 50 intervals; its sequence of the demands
    // over half of the capacity).
    if (!c.disjunctive && none > 0 && some > 0 && (half || none + some < 50)) return Bad(c);
    for (IntervalVar* const iv : c.ivs) {
      if (m_.stay.count(iv) == 0 && Work(iv) < 0) return Bad(c);
    }
    return true;
  }

  // Both ends of every stay are those of one order at one hub, and it is free.
  bool Stays() {
    for (const auto& [iv, i] : m_.stay) {  // may be performed: FastIlsTcStays
      const auto it = stays_.find(iv);
      const FastIlsTcRole& r = m_.role[i];
      if (it == stays_.end() || r.hub < 0) return m_.Fail("interval of unknown meaning");
      const FastIlsTcOrder& o = m_.orders[r.order];
      if (it->second.drop != o.u[r.hub] || it->second.take != o.l[r.hub]) {
        return m_.Fail("interval that is not the stay of an order at a hub");
      }
      m_.stay_ends[iv] = {it->second.begin, it->second.end};
      if (m_.idle[i]) continue;
      if (iv->StartMin() > 0 || iv->StartMax() < m_.last || iv->DurationMin() > 0 ||
          iv->DurationMax() < m_.last || iv->EndMin() > 0 || iv->EndMax() < m_.last) {
        return m_.Fail("bounded stay at a hub");
      }
    }
    return true;
  }

  // Work of a visit that nothing may serve.
  bool Idle(IntervalVar* iv) const {
    const auto at = cumul_.find(iv->StartExpr());
    if (at == cumul_.end() || !m_.idle[at->second]) return false;
    const IntExpr* const on = iv->PerformedExpr();
    return on == m_.model.ActiveVar(at->second) || on->Max() == 0;
  }

  // The visit whose work iv is, -1: none.
  int64_t Work(IntervalVar* iv) {
    if (iv == nullptr) return -1;
    const auto [it, fresh] = m_.work.insert({iv, -1});
    if (!fresh) return it->second;
    if (Idle(iv)) return it->second = cumul_.at(iv->StartExpr());
    if (!iv->MayBePerformed() || iv->DurationMin() != iv->DurationMax()) return -1;
    const auto at = cumul_.find(iv->StartExpr());
    if (at == cumul_.end()) return -1;
    const int64_t i = at->second;
    const IntExpr* const performed = iv->PerformedExpr();
    if (performed != m_.model.ActiveVar(i) &&
        !(performed->Min() == 1 && m_.model.ActiveVar(i)->Min() == 1)) {
      return -1;
    }
    const IntVar* const t = m_.time->CumulVar(i);
    if (iv->StartMin() > t->Min() || iv->StartMax() < t->Max()) return -1;  // cut by hand
    return it->second = i;
  }

  FastIlsTc& m_;
  std::unordered_map<const IntExpr*, int64_t> cumul_;
  std::unordered_map<const IntervalVar*, Stay> stays_;
};

}  // namespace
