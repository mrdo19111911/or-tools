// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: orders and the
// role of every index, from the pickup and delivery pairs, the activity groups
// and the disjunctions.
namespace {

// One hub and no direct pickup: Q, U, L, D may all have one activity, so that
// the pairs {Q} -> {U} and {L} -> {D} seem to feed each other. Tells U and L, tied
// by a precedence, both free to leave out or at least at one place, from D and Q.
class FastIlsTcJoined {
 public:
  explicit FastIlsTcJoined(const RoutingModel& model) : model_(model) {
    for (const RoutingDimension* const dim : model.GetDimensions()) {
      for (const auto& x : dim->GetNodePrecedences()) {
        after_.insert({x.first_node, x.second_node});
      }
    }
  }
  int operator()(int64_t drop, int64_t take) const {
    const int here = model_.GetArcCostForVehicle(drop, take, 0) == 0 &&
                     model_.GetArcCostForVehicle(take, drop, 0) == 0;
    return 4 * after_.count({drop, take}) + 2 * Free(drop, take) + here;
  }

 private:
  // Nothing to pay for leaving them out: not so for D, often.
  bool Free(int64_t a, int64_t b) const {
    const auto free = [this](int64_t i) {
      const auto& d = model_.GetDisjunctionIndices(i);
      return !d.empty() && model_.GetDisjunctionPenalty(d[0]) == 0;
    };
    return free(a) && free(b);
  }

  const RoutingModel& model_;
  std::set<std::pair<int64_t, int64_t>> after_;
};

// The pairs that lead to a hub, {Q} -> {U...}.
struct FastIlsTcLegs {
  std::vector<int> feeds;  // by pair: the pair of the last leg it feeds, or -1
  std::vector<int> leg;    // the other way round
  std::vector<std::vector<int64_t>> takes;  // by pair: the takes of its drops
};

// pickup_of: by index, the pair it is a pickup of, or -1.
bool FastIlsTcReadLegs(FastIlsTc* m, const std::vector<int>& pickup_of, FastIlsTcLegs* out) {
  const RoutingModel& model = m->model;
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  std::vector<int>&feeds = out->feeds, &leg = out->leg;
  std::vector<std::vector<int64_t>>& takes = out->takes;
  feeds.assign(pairs.size(), -1);
  leg.assign(pairs.size(), -1);
  takes.resize(pairs.size());
  std::optional<FastIlsTcJoined> joined;
  for (int k = 0; k < static_cast<int>(pairs.size()); ++k) {
    const PickupDeliveryPair& p = pairs[k];
    if (p.pickup_alternatives.size() != 1) continue;
    for (const int64_t u : p.delivery_alternatives) {
      const int64_t l = FastIlsTcTakeOf(model, pickup_of, u, k);
      if (l < 0) continue;
      const PickupDeliveryPair& to = pairs[pickup_of[l]];
      const int64_t q = p.pickup_alternatives[0], d = to.delivery_alternatives[0];
      if (to.pickup_alternatives.size() == 1 && to.delivery_alternatives.size() == 1 &&
          FastIlsTcTakeOf(model, pickup_of, d, pickup_of[l]) == q) {
        if (!joined) joined.emplace(model);
        const int here = (*joined)(u, l), there = (*joined)(d, q);
        if (here == there) return m->Fail("not clear which drop feeds which take");
        if (here < there) continue;
      }
      takes[k].push_back(l);
    }
    if (takes[k].empty()) {
      if (p.delivery_alternatives.size() == 1) continue;  // direct order
      return m->Fail("drop at a hub without a take tied to it (ActiveVar ==)");
    }
    if (takes[k].size() != p.delivery_alternatives.size()) {
      return m->Fail("drop at a hub without a take tied to it (ActiveVar ==)");
    }
    for (const int64_t l : takes[k]) {
      if (feeds[k] >= 0 && feeds[k] != pickup_of[l]) {
        return m->Fail("drops of one leg feed several orders");
      }
      feeds[k] = pickup_of[l];
    }
    if (std::exchange(leg[feeds[k]], k) >= 0) {
      return m->Fail("order fed by several hub legs");
    }
  }
  return true;
}

bool FastIlsTcOrders(FastIlsTc* m) {
  const RoutingModel& model = m->model;
  const int64_t size = model.Size();
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  std::vector<int> pickup_of(size, -1), delivery_of(size, -1);
  for (int k = 0; k < static_cast<int>(pairs.size()); ++k) {
    for (const int64_t i : pairs[k].pickup_alternatives) {
      if (std::exchange(pickup_of[i], k) >= 0) return m->Fail("index in two pairs");
    }
    for (const int64_t i : pairs[k].delivery_alternatives) {
      if (std::exchange(delivery_of[i], k) >= 0) return m->Fail("index in two pairs");
    }
  }
  FastIlsTcLegs legs;
  if (!FastIlsTcReadLegs(m, pickup_of, &legs)) return false;
  const auto& [feeds, leg, takes] = legs;
  std::vector<std::pair<int64_t, int>> last_legs;  // delivery, pair
  for (int k = 0; k < static_cast<int>(pairs.size()); ++k) {
    if (feeds[k] >= 0) continue;
    if (pairs[k].delivery_alternatives.size() != 1) {
      return m->Fail("several delivery alternatives");
    }
    last_legs.push_back({pairs[k].delivery_alternatives[0], k});
  }
  std::sort(last_legs.begin(), last_legs.end());
  m->role.assign(size + model.vehicles(), FastIlsTcRole());
  m->orders.clear();
  const auto put = [m](int64_t i, FastIlsTcKind kind, int hub) {
    m->role[i].order = static_cast<int>(m->orders.size());
    m->role[i].kind = kind;
    m->role[i].hub = hub;
    m->visits.push_back(i);
  };
  for (const auto& [d, k] : last_legs) {
    FastIlsTcOrder o;
    o.d = d;
    if (leg[k] >= 0) {
      if (feeds[k] >= 0) return m->Fail("more than one hub on the way");
      o.q = pairs[leg[k]].pickup_alternatives[0];
      o.u = pairs[leg[k]].delivery_alternatives;
      o.l = takes[leg[k]];
    }
    for (const int64_t p : pairs[k].pickup_alternatives) {
      if (std::find(o.l.begin(), o.l.end(), p) != o.l.end()) continue;
      if (o.p >= 0) {
        return m->Fail("several pickups that no drop at a hub feeds");
      }
      o.p = p;
    }
    o.direct = o.p >= 0;
    if (o.direct) put(o.p, kTcP, -1);
    if (o.q >= 0) put(o.q, kTcQ, -1);
    for (int h = 0; h < static_cast<int>(o.u.size()); ++h) {
      put(o.u[h], kTcU, h);
      put(o.l[h], kTcL, h);
    }
    put(o.d, kTcD, -1);
    m->orders.push_back(std::move(o));
  }
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i) && m->role[i].order < 0) {
      return m->Fail("visit without a pickup and delivery pair");
    }
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (model.GetPickupAndDeliveryPolicyOfVehicle(v) !=
        RoutingModel::PICKUP_AND_DELIVERY_NO_ORDER) {
      return m->Fail("pickup and delivery policy");
    }
  }
  return true;
}

// Groups of indices with the same vehicle or activity: only within one leg.
bool FastIlsTcGroups(FastIlsTc* m) {
  const RoutingModel& model = m->model;
  for (const int64_t i : m->visits) {
    const FastIlsTcRole& r = m->role[i];
    const FastIlsTcOrder& o = m->orders[r.order];
    const bool one = o.hubs() == 1;  // of those it may use
    const size_t h = std::find(o.shut.begin(), o.shut.end(), 0) - o.shut.begin();
    const bool none = o.hubs() == 0;
    const auto in = [](int64_t x, std::initializer_list<int64_t> set) {
      return absl::c_linear_search(set, x);
    };
    for (const int k : model.GetSameVehicleIndicesOfIndex(i)) {
      if (k == i) continue;
      const bool ok = none ? in(k, {o.p, o.d})
                      : !one      ? false
                      : in(i, {o.q, o.u[h]})
                          ? in(k, {o.q, o.u[h]})
                          : !o.direct && in(i, {o.l[h], o.d}) && in(k, {o.l[h], o.d});
      if (!ok) return m->Fail("same vehicle group with " + FastIlsTcName(*m, i));
    }
    for (const int k : model.GetSameActivityIndicesOfIndex(i)) {
      if (k == i) continue;
      bool ok = none && (k == o.p || k == o.d);
      if (r.hub >= 0) ok = k == o.u[r.hub] || k == o.l[r.hub] || (one && k == o.q);
      if (r.kind == kTcQ) ok = one && (k == o.u[h] || k == o.l[h]);
      if (!o.direct) {
        ok |= (in(i, {o.q, o.d}) && in(k, {o.q, o.d})) ||
              (one && in(k, {o.q, o.u[h], o.l[h], o.d}));
      }
      if (!ok) return m->Fail("same activity group with " + FastIlsTcName(*m, i));
    }
  }
  return true;
}

// {D} with the penalty (or mandatory); {P, L...}, {Q}, {U...} free to leave out,
// at most one served. Nothing else.
bool FastIlsTcDisjunctions(FastIlsTc* m) {
  const RoutingModel& model = m->model;
  const auto check = [&](const std::vector<int64_t>& set, int64_t* penalty) {
    const auto& in = model.GetDisjunctionIndices(set[0]);
    if (in.size() != 1) return false;
    std::vector<int64_t> a = model.GetDisjunctionNodeIndices(in[0]), b = set;
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    if (a != b || model.GetDisjunctionMaxCardinality(in[0]) != 1) return false;
    for (const int64_t i : set) {
      if (model.GetDisjunctionIndices(i).size() != 1) return false;
    }
    *penalty = model.GetDisjunctionPenalty(in[0]);
    return true;
  };
  int64_t count = 0;
  for (size_t k = 0; k < m->orders.size(); ++k) {
    const FastIlsTcOrder& o = m->orders[k];
    const std::string name = absl::StrCat(" of order ", k);
    std::vector<int64_t> first = o.l;
    if (std::max(o.p, o.gone) >= 0) first.push_back(std::max(o.p, o.gone));
    std::vector<std::vector<int64_t>> legs = {first};
    if (o.q >= 0) {
      legs.push_back({o.q});
      legs.push_back(o.u);
    }
    for (const auto& set : legs) {
      int64_t penalty = -1;
      if (!check(set, &penalty) || penalty != 0) {
        return m->Fail("pickups or drops" + name +
                       " not in one disjunction, penalty 0, at most one served");
      }
      ++count;
      for (const int64_t i : set) {
        if (m->idle[i] || (i == o.q && o.forced)) continue;
        if (model.ActiveVar(i)->Bound() || !model.VehicleVar(i)->Contains(-1)) {
          return m->Fail("visit forced or forbidden: " + FastIlsTcName(*m, i));
        }
      }
    }
    TcOrder& out = m->d.orders.emplace_back();
    if (model.GetDisjunctionIndices(o.d).empty()) {
      out.mandatory = true;
      continue;
    }
    int64_t penalty = 0;
    if (!check({o.d}, &penalty)) return m->Fail("disjunction of the delivery" + name);
    ++count;
    out.mandatory = penalty < 0 || o.forced || model.ActiveVar(o.d)->Min() == 1;
    out.penalty = out.mandatory ? 0 : penalty;
    if (out.penalty > kFastIlsMaxPenalty) return m->Fail("penalty too large");
  }
  if (count != model.GetNumberOfDisjunctions()) return m->Fail("other disjunctions");
  return true;
}

}  // namespace
