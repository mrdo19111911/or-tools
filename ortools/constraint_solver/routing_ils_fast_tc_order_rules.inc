// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the rules on the visits
// of one order, tried on the ways to serve it.
namespace {

// Vehicle (-1: left out) and position of the visits of one order.
using FastIlsTcState = std::vector<std::array<int64_t, 3>>;

// 1: every rule holds, 0: one is broken, -1: depends on more. active_only: only
// the rules that do not look at the vehicles.
int FastIlsTcHolds(const FastIlsTc& m, int order, const FastIlsTcState& s,
                   bool active_only) {
  const RoutingModel& model = m.model;
  const auto vehicle = [&s](int64_t i) {
    for (const auto& x : s) {
      if (x[0] == i) return x[1];
    }
    return int64_t{-1};
  };
  for (const auto& x : s) {
    for (const int k : model.GetSameActivityIndicesOfIndex(x[0])) {
      if ((vehicle(k) >= 0) != (x[1] >= 0)) return 0;
    }
    for (const int k : model.GetSameVehicleIndicesOfIndex(x[0])) {
      if (!active_only && vehicle(k) != x[1]) return 0;
    }
  }
  bool sure = true;
  for (const int t : m.order_tops[order]) {
    if (active_only) {
      std::vector<const FastIlsUcNode*> atoms;
      FastIlsTcAtoms(m.uc.nodes, t, &atoms);
      if (std::any_of(atoms.begin(), atoms.end(), [](const FastIlsUcNode* x) {
            return x->op != kUcAct;
          })) {
        continue;
      }
    }
    const FastIlsUcRange r = FastIlsUcEval(
        m.uc.nodes, t,
        [&](const FastIlsUcNode& x) -> FastIlsUcRange {
          const int64_t v = vehicle(x.a);
          if (x.op == kUcVeh) return {v, v};
          if (x.op == kUcAct) return {v >= 0, v >= 0};
          for (const auto& y : s) {
            if (y[0] == x.a && y[2] >= 0) return {y[2], y[2]};
          }
          return {1, m.model.Size() - 1};
        },
        [](const FastIlsUcNode&) { return kFastIlsUcMax; });
    if (r.hi == 0) return 0;
    sure &= r.lo != 0;
  }
  return sure ? 1 : -1;
}

// The rule treats all vehicles alike: it only asks if two visits (or the last
// vehicle of some and another) are on one vehicle.
bool FastIlsTcAlike(const std::vector<FastIlsUcNode>& nodes, int id) {
  const FastIlsUcNode& x = nodes[id];
  if (x.op == kUcVeh) return false;
  if (x.op == kUcIn && x.in.size() == 1 && x.in[0].lo == 0 && x.in[0].hi == 0) {
    const FastIlsUcNode& y = nodes[x.kid[0]];
    const auto vehicles = [&nodes](int k) {
      const FastIlsUcNode& z = nodes[k];
      return z.op == kUcVeh || (z.op == kUcMax && absl::c_all_of(z.kid, [&](int a) {
                                  return nodes[a].op == kUcVeh;
                                }));
    };
    if (y.op == kUcLin && y.k == 0 && y.kid.size() == 2 && y.coef[0] == -y.coef[1] &&
        vehicles(y.kid[0]) && vehicles(y.kid[1])) {
      return true;
    }
  }
  return absl::c_all_of(x.kid, [&](int k) { return FastIlsTcAlike(nodes, k); });
}

// Whether the rules on the visits of one order are those of the search: exactly one
// way for each order served, each leg on one vehicle, any vehicle.
class FastIlsTcOrderRule {
 public:
  // vehicles: those to try.
  FastIlsTcOrderRule(FastIlsTc* m, int k, const std::vector<int>& vehicles)
      : m_(*m), k_(k), o_(m->orders[k]), vehicles_(vehicles), must_(m->d.orders[k].mandatory) {
    const IntVar* const to = m->model.VehicleVar(o_.d);
    fixed_ = must_ && to->Bound() && to->Min() >= 0;
    one_ = fixed_ ? to->Min() : m->model.vehicles() > 1 ? 1 : 0;
    act_ = o_.hubs() + o_.direct > 1;
  }

  bool Run() {
    // An order that must be served is never left out by the search: its rules may
    // be written without its delivery, and even with the one vehicle it may have.
    if (!must_ && Holds({}) != 1) return Restricted("order that cannot be left out");
    if (o_.dead) return true;
    if (o_.direct && !Direct()) return false;
    if (Holds({{o_.d, one_, -1}}, act_) != 0 ||
        (o_.direct && !must_ && Holds({{o_.p, one_, -1}}, act_) != 0)) {
      return Missing("no rule for exactly one pickup per delivery");
    }
    for (size_t h = 0; h < o_.u.size(); ++h) {
      if (!o_.shut[h] && !(Legs(h) && Hub(h))) return false;
    }
    return true;
  }

 private:
  int Holds(const FastIlsTcState& s, bool active_only = false) const {
    return FastIlsTcHolds(m_, k_, s, active_only);
  }
  bool Restricted(const std::string& what) {
    return m_.Fail(what + (m_.order_tops[k_].empty() ? std::string()
                                                     : absl::StrCat(", rules of order ", k_)));
  }
  bool Missing(const std::string& what) {
    return m_.Fail(absl::StrCat(what, " (order ", k_, ")"));
  }

  bool Direct() {
    const int w = one_;
    if (fixed_ && Holds({{o_.p, w, -1}, {o_.d, w, -1}}) != 1) {
      return Restricted("direct delivery restricted by a rule");
    }
    for (const int v : vehicles_) {
      if (!fixed_ && Holds({{o_.p, v, -1}, {o_.d, v, -1}}) != 1) {
        return Restricted("direct delivery restricted by a rule");
      }
      if (v != w && Holds({{o_.p, v, -1}, {o_.d, w, -1}}) != 0) {
        return Missing("pickup and delivery not tied to one vehicle");
      }
    }
    return true;
  }

  // By way of hub h: vehicles of the visits, positions of drop and take.
  FastIlsTcState Way(size_t h, int64_t vq, int64_t vu, int64_t vl, int64_t vd,
                     int64_t pu = -1, int64_t pl = -1) const {
    return {{o_.q, vq, -1}, {o_.u[h], vu, pu}, {o_.l[h], vl, pl}, {o_.d, vd, -1}};
  }

  // Each leg on one vehicle, any one.
  bool Legs(size_t h) {
    const int w = one_;
    for (const int v : vehicles_) {
      if (v == w) continue;
      if (Holds(Way(h, v, v, w, w)) != 1 || (!fixed_ && Holds(Way(h, w, w, v, v)) != 1)) {
        return Restricted("delivery through a hub restricted by a rule");
      }
      if (Holds(Way(h, v, w, w, w)) != 0 || Holds(Way(h, w, v, w, w)) != 0 ||
          Holds(Way(h, w, w, v, w)) != 0 || (!fixed_ && Holds(Way(h, w, w, w, v)) != 0)) {
        return Missing("a leg of the hub delivery not tied to one vehicle");
      }
    }
    return true;
  }

  // All of the visits or none; both legs may be on one vehicle, in any position.
  bool Hub(size_t h) {
    const int w = one_;
    const int64_t far = m_.model.Size() - 1;
    if (Holds(Way(h, -1, w, w, w), act_) != 0 || Holds({{o_.q, 0, -1}}, act_) != 0) {
      return Missing("no rule for exactly one drop per hub pickup");
    }
    if (!must_ && Holds(Way(h, w, w, w, -1), act_) != 0) {
      return Missing("no rule for exactly one pickup per delivery");
    }
    if (Holds(Way(h, w, w, w, w, 1, 2)) != 1 || Holds(Way(h, w, w, w, w, 1, far)) != 1 ||
        Holds(Way(h, w, w, w, w, far - 1, far)) != 1) {
      return Restricted("one vehicle for both legs restricted by a rule");
    }
    return true;
  }

  FastIlsTc& m_;
  const int k_;
  const FastIlsTcOrder& o_;
  const std::vector<int>& vehicles_;
  const bool must_;  // it must be served
  bool fixed_;       // only one vehicle may deliver it
  int one_;          // a vehicle to compare with, that one if there is one
  bool act_;  // several ways: rules on the activity decide; else one vehicle says it all
};

bool FastIlsTcOrderRules(FastIlsTc* m) {
  const int nv = m->model.vehicles();
  std::vector<int> many;  // vehicles tried: all, or 24 of them
  for (int k = 0; k < std::min(nv, 24); ++k) many.push_back(k * int64_t{nv} / std::min(nv, 24));
  const std::vector<int> few = nv > 1 ? std::vector<int>{0, nv - 1} : many;
  for (int k = 0; k < static_cast<int>(m->orders.size()); ++k) {
    const bool alike = absl::c_all_of(
        m->order_tops[k], [m](int t) { return FastIlsTcAlike(m->uc.nodes, t); });
    if (!FastIlsTcOrderRule(m, k, k > 8 && alike ? few : many).Run()) return false;
  }
  return true;
}

}  // namespace
