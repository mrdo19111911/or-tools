// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: visits that nothing
// may serve (forbidden by hand, by a rule, by the vehicles or by their times) and
// what follows: orders that only go through a hub (that also if the pickup for the
// hub must be served), hubs closed to an order, orders that are always left out.
// The solver writes the rules of such visits with constants, so that they do not
// tie two visits any more: they are not asked for.
namespace {

// Takes the direct pickup of o out of the visits to plan.
void FastIlsTcForbid(FastIlsTc* m, FastIlsTcOrder* o) {
  o->direct = false;
  if (o->p < 0) return;
  m->idle[o->p] = 1;
  o->gone = std::exchange(o->p, -1);
}

// What follows from the idle visits of order k.
void FastIlsTcSettle(FastIlsTc* m, int k) {
  FastIlsTcOrder& o = m->orders[k];
  std::vector<char>& idle = m->idle;
  o.shut.resize(o.u.size(), 0);
  for (size_t h = 0; h < o.u.size(); ++h) {
    if (idle[o.d] || idle[o.q] || idle[o.u[h]] || idle[o.l[h]]) {
      o.shut[h] = idle[o.u[h]] = idle[o.l[h]] = 1;
    }
  }
  if (o.q >= 0 && o.hubs() == 0) idle[o.q] = 1;
  if (o.p >= 0 && (idle[o.d] || idle[o.p])) FastIlsTcForbid(m, &o);
  if (o.p >= 0 || o.hubs() > 0) return;
  o.dead = true;
  idle[o.d] = 1;
  const size_t nd = m->loads.size();  // its loads, maybe huge, do not matter
  for (size_t j = 0; j < nd; ++j) m->d.quantity[k * nd + j] = 0;
}

void FastIlsTcSweep(FastIlsTc* m) {
  for (int k = 0; k < static_cast<int>(m->orders.size()); ++k) FastIlsTcSettle(m, k);
  std::erase_if(m->visits, [m](int64_t i) { return m->idle[i] != 0; });
}

// Whether the rules of visit i alone can hold on vehicle v, -1: left out.
bool FastIlsTcMay(const FastIlsTc& m, int64_t i, int v) {
  const auto& dims = m.model.GetDimensions();
  for (const int t : m.node_tops[i]) {
    const FastIlsUcRange r = FastIlsUcEval(
        m.uc.nodes, t,
        [&](const FastIlsUcNode& x) -> FastIlsUcRange {
          if (x.op == kUcCum) {
            const IntVar* const c = dims[x.dim]->CumulVar(i);
            return {c->Min(), c->Max()};
          }
          if (x.op == kUcVeh) return {v, v};
          return {v >= 0, v >= 0};
        },
        [](const FastIlsUcNode&) { return kFastIlsUcMax; });
    if (r.hi == 0) return false;
  }
  return true;
}

// rules false: what the variables tell; true: what the constraints and the
// vehicles tell, once they are read.
bool FastIlsTcHubOnly(FastIlsTc* m, bool rules) {
  const RoutingModel& model = m->model;
  const int nv = model.vehicles();
  const auto none = [nv](const auto& may) {
    for (int v = 0; v < nv; ++v) {
      if (may(v)) return false;
    }
    return true;
  };
  for (const int64_t i : m->visits) {
    m->idle[i] |= rules ? none([&](int v) {
      return FastIlsVehicleAllowed(model, v, i) && FastIlsTcMay(*m, i, v);
    }) : model.ActiveVar(i)->Max() == 0 || model.VehicleVar(i)->Max() < 0;
  }
  for (int k = 0; k < static_cast<int>(m->orders.size()); ++k) {
    FastIlsTcOrder& o = m->orders[k];
    if (o.u.empty()) continue;
    if (!rules) {
      o.forced = model.ActiveVar(o.q)->Min() == 1;
      if (o.forced) FastIlsTcForbid(m, &o);
      continue;
    }
    if (!FastIlsTcMay(*m, o.q, -1)) {
      o.forced = true;
      m->d.orders[k].mandatory = true;
      m->d.orders[k].penalty = 0;
      FastIlsTcForbid(m, &o);
    }
    const int64_t pickup = std::max(o.p, o.gone);
    if (pickup >= 0 && !FastIlsTcMay(*m, pickup, -1)) {
      return m->Fail("rule that forces " + FastIlsTcName(*m, pickup));
    }
    if (o.p < 0 || m->idle[o.p]) continue;
    if (none([&](int v) {
          return FastIlsTcHolds(*m, k, {{o.p, v, -1}, {o.d, v, -1}}, false) != 0;
        })) {
      FastIlsTcForbid(m, &o);
    }
  }
  FastIlsTcSweep(m);
  return true;
}

// Direct pickups whose times are never allowed.
bool FastIlsTcNeverOpen(FastIlsTc* m) {
  for (FastIlsTcOrder& o : m->orders) {
    if (o.u.empty() || o.p < 0) continue;
    if (absl::c_all_of(m->win, [&](const auto& win) { return win[o.p].empty(); })) {
      FastIlsTcForbid(m, &o);
    }
  }
  FastIlsTcSweep(m);
  return true;
}

}  // namespace
