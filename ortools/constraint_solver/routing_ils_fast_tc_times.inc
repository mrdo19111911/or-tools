// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: solutions of the
// search to values of the variables of the model. Nothing here propagates: the
// values are computed.
namespace {

// Begin and end of an interval of the model in a plan.
struct FastIlsTcSpan {
  bool known = false, performed = false;
  int64_t start = 0, end = 0;
};

FastIlsTcSpan FastIlsTcSpanOf(const FastIlsTc& m, const FastIlsTcPlan& p,
                              const IntervalVar* iv) {
  FastIlsTcSpan out;
  const std::vector<int64_t>& t = p.cumul[m.time_dim];
  if (m.loose.count(iv) > 0) {
    return {true, true, iv->StartMin(), iv->StartMin() + iv->DurationMin()};
  }
  if (const auto it = m.breaks.find(iv); it != m.breaks.end()) {
    return {true, true, p.brk[it->second], p.brk[it->second] + iv->DurationMin()};
  }
  if (const auto it = m.work.find(iv); it != m.work.end() && it->second >= 0) {
    const int64_t i = it->second;
    if (m.idle[i]) return {true, false, t[i], t[i]};
    return {true, p.vehicle[i] >= 0, t[i], t[i] + iv->DurationMin()};
  }
  if (const auto it = m.stay_ends.find(iv); it != m.stay_ends.end()) {
    const FastIlsTcSpan u = FastIlsTcSpanOf(m, p, it->second[0]);
    const FastIlsTcSpan l = FastIlsTcSpanOf(m, p, it->second[1]);
    return {u.known && l.known, p.vehicle[m.stay.at(iv)] >= 0, u.start, l.end};
  }
  return out;
}

// Begin of the break of vehicle v if the search does not place it: over before
// the start, or of no length; the latter must not cut a work.
int64_t FastIlsTcIdleBreak(const FastIlsTc& m, const FastIlsTcPlan& p, int v) {
  if (!m.time->HasBreakConstraints() || m.time->GetBreakIntervalsOfVehicle(v).empty()) return 0;
  const IntervalVar* const b = m.time->GetBreakIntervalsOfVehicle(v)[0];
  int64_t at = b->StartMin();
  if (b->DurationMin() > 0 || p.routes[v].empty()) return at;
  const auto& pre = m.model.TransitCallback(m.time->GetPreTravelEvaluatorOfVehicle(v));
  const std::vector<int64_t>& t = p.cumul[m.time_dim];
  for (int64_t i = m.model.Start(v); !m.model.IsEnd(i); i = p.next[i]) {
    const int64_t over = t[i] + pre(i, p.next[i]);
    if (t[i] < at && at < over) at = over;
  }
  return std::min(at, b->StartMax());
}

// Start of a used route: the vehicle can wait there before it leaves if its start
// is bounded, unless the search was told that it cannot (TcVehicle::leave_hi).
int64_t FastIlsTcStart(const FastIlsTc& m, const TcRoute& r) {
  const TcVehicle& v = m.d.vehicles[r.vehicle];
  const IntVar* const c = m.time->CumulVar(m.model.Start(r.vehicle));
  if (r.leave <= c->Max() && (v.leave_hi < kTcNoLimit || v.slack_start < kTcNoLimit)) {
    return r.leave;
  }
  const int64_t at = std::min(r.leave, c->Max());
  // A break before leaving is in the wait: not cut by the start.
  return r.has_break && r.brk < at && r.brk + v.brk_dur > at ? std::max(c->Min(), r.brk) : at;
}

// Cumul of another dimension at a visit left out. A count: in the order of the
// visits of an order, rules on it hold for those left out too.
int64_t FastIlsTcAside(const FastIlsTc& m, int dim, int64_t i) {
  const IntVar* const c = m.model.GetDimensions()[dim]->CumulVar(i);
  if (dim != m.position_dim || m.role[i].order < 0) return c->Min();
  static constexpr int kRank[] = {1, 1, 2, 3, 4};  // by FastIlsTcKind
  return std::clamp<int64_t>(kRank[m.role[i].kind], c->Min(), c->Max());
}

// By order: the hub it goes through, position in FastIlsTcOrder::u, or -1.
std::vector<int> FastIlsTcHubsUsed(const FastIlsTc& m, const TcSolution& s) {
  std::vector<int> hub(m.orders.size(), -1);
  for (const TcRoute& r : s.routes) {
    for (const TcAct& a : r.acts) {
      if (a.kind != kTcDrop) continue;
      const auto& u = m.orders[a.order].u;
      for (int h = 0; h < static_cast<int>(u.size()); ++h) {
        if (m.loc[u[h]] == a.loc) hub[a.order] = h;
      }
    }
  }
  return hub;
}

// The visit of an action, h: as in FastIlsTcHubsUsed; -1: none.
int64_t FastIlsTcVisitOf(const FastIlsTcOrder& o, int kind, int h) {
  if (kind == kTcDeliver) return o.d;
  if (kind == kTcLoad) return h >= 0 ? o.q : o.p;
  if (h < 0) return -1;
  return kind == kTcDrop ? o.u[h] : o.l[h];
}

// Nothing is served.
void FastIlsTcEmptyPlan(const FastIlsTc& m, FastIlsTcPlan* p) {
  const RoutingModel& model = m.model;
  const auto& dims = model.GetDimensions();
  const int64_t size = model.Size();
  p->routes.assign(model.vehicles(), {});
  p->next.resize(size);
  std::iota(p->next.begin(), p->next.end(), 0);
  p->vehicle.assign(size + model.vehicles(), -1);
  p->cumul.assign(dims.size(), std::vector<int64_t>(size + model.vehicles()));
  for (size_t k = 0; k < dims.size(); ++k) {
    for (int64_t i = 0; i < size + model.vehicles(); ++i) {  // kept if left out
      p->cumul[k][i] = static_cast<int>(k) == m.time_dim ? m.rest[i] : FastIlsTcAside(m, k, i);
    }
  }
  p->brk.resize(model.vehicles());
  for (int v = 0; v < model.vehicles(); ++v) {
    const auto& [start, end, brk] = m.empty[v];
    p->cumul[m.time_dim][model.Start(v)] = start;
    p->cumul[m.time_dim][model.End(v)] = end;
    p->brk[v] = brk;
  }
}

// False: a visit of the solution is not one of the model.
bool FastIlsTcToPlan(const FastIlsTc& m, const TcSolution& s, FastIlsTcPlan* p) {
  const RoutingModel& model = m.model;
  const auto& dims = model.GetDimensions();
  FastIlsTcEmptyPlan(m, p);
  const std::vector<int> hub = FastIlsTcHubsUsed(m, s);
  std::vector<int64_t>& time = p->cumul[m.time_dim];
  std::vector<char> used(model.vehicles(), 0);
  for (const TcRoute& r : s.routes) {
    const int v = r.vehicle;
    if (r.acts.empty()) continue;
    if (used[v]++) return false;
    time[model.End(v)] = r.arrive;
    p->brk[v] = r.brk;
    for (const TcAct& a : r.acts) {
      const int64_t i = FastIlsTcVisitOf(m.orders[a.order], a.kind, hub[a.order]);
      if (i < 0 || p->vehicle[i] >= 0) return false;
      p->routes[v].push_back(i);
      p->vehicle[i] = v;
      time[i] = a.t + m.shift[i];
    }
    time[model.Start(v)] = FastIlsTcStart(m, r);
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    const int64_t start = model.Start(v), end = model.End(v);
    p->vehicle[start] = p->vehicle[end] = v;
    int64_t at = start;
    const auto go = [&](int64_t to) {
      p->next[at] = to;
      for (int k = 0; k < static_cast<int>(dims.size()); ++k) {
        if (k == m.time_dim) continue;
        p->cumul[k][to] = p->cumul[k][at] + dims[k]->GetTransitValue(at, to, v);
      }
      at = to;
    };
    for (const int64_t i : p->routes[v]) go(i);
    go(end);
    if (used[v] && !m.d.vehicles[v].has_break) p->brk[v] = FastIlsTcIdleBreak(m, *p, v);
  }
  return true;
}

}  // namespace
