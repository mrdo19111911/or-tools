// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: visits into
// locations. 400 orders and 5 hubs give 5200 visits but about 400 locations:
// the arcs of all pairs of visits are never read. Two visits are at one location
// if the arcs between them are free and take only the work time of the first,
// and if they look the same from a few others. The arcs of the other visits are
// then checked on samples (FastIlsTcMatrices), and those used by the final check.
namespace {

class FastIlsTcPlaces {
 public:
  FastIlsTcPlaces(FastIlsTc* m, const std::vector<int>& tag)
      : m_(*m), t0_(m->time_rep[0]), tag_(tag) {
    const int64_t n = m_.visits.size();
    for (int64_t k = 0; k < std::min<int64_t>(8, n); ++k) {
      probes_.push_back(m_.visits[k * n / std::min<int64_t>(8, n)]);
    }
  }

  // The visits, new locations appended to m->at.
  bool Group(const std::vector<int64_t>& visits) {
    std::unordered_map<std::string, std::vector<int>> places;
    std::vector<int> mine;
    std::vector<int64_t> probes;
    for (const int64_t i : visits) {
      const bool probe = std::find(probes_.begin(), probes_.end(), i) != probes_.end();
      (probe ? probes : rest_).push_back(i);
    }
    const auto put = [&](int64_t i, std::vector<int>* some) {
      for (const int l : *some) {
        if (Taken(i, l) || !Same(i, m_.at[l][0])) continue;
        m_.loc[i] = l;
        m_.at[l].push_back(i);
        return;
      }
      m_.loc[i] = static_cast<int>(m_.at.size());
      some->push_back(m_.loc[i]);
      m_.at.push_back({i});
    };
    std::vector<int64_t> sig;
    int count = 0;
    for (const int64_t i : rest_) {
      if ((++count & 63) == 0 && m_.Late()) return m_.Fail("no time left to read the model");
      sig.assign(1, tag_[i]);
      for (const int64_t p : probes_) {
        for (size_t k = 0; k < std::min<size_t>(3, m_.cost_rep.size()); ++k) {
          sig.push_back(FastIlsTcCost(m_, m_.cost_rep[k], p, i));
        }
        for (size_t k = 0; k < std::min<size_t>(2, m_.time_rep.size()); ++k) {
          sig.push_back(FastIlsTcTime(m_, m_.time_rep[k], p, i));
        }
      }
      std::string key(reinterpret_cast<const char*>(sig.data()), sig.size() * sizeof(int64_t));
      std::vector<int>& some = places[key];
      const size_t before = some.size();
      put(i, &some);
      if (some.size() > before) mine.push_back(some.back());
    }
    rest_.clear();
    // A probe does not see itself: compared with every location.
    for (const int64_t i : probes) put(i, &mine);
    return true;
  }

  // Takes at the hub of their drop, if they are at one place.
  void Takes() {
    for (const FastIlsTcOrder& o : m_.orders) {
      for (size_t h = 0; h < o.u.size(); ++h) {
        if (o.shut[h]) continue;
        const bool same = Same(o.l[h], m_.at[m_.loc[o.u[h]]][0]);
        m_.loc[o.l[h]] = same ? m_.loc[o.u[h]] : static_cast<int>(m_.at.size());
        if (!same) m_.at.emplace_back();
        m_.at[m_.loc[o.l[h]]].push_back(o.l[h]);
      }
    }
  }

 private:
  // Another hub of the same order: no way between them, but not one hub.
  bool Taken(int64_t i, int l) const {
    if (m_.role[i].kind != kTcU) return false;
    const auto& u = m_.orders[m_.role[i].order].u;
    return std::any_of(u.begin(), u.end(), [&](int64_t x) { return m_.loc[x] == l; });
  }
  bool Same(int64_t i, int64_t r) {
    if (tag_[i] != tag_[r]) return false;
    for (const int v : m_.cost_rep) {
      if (FastIlsTcCost(m_, v, i, r) != 0 || FastIlsTcCost(m_, v, r, i) != 0) return false;
    }
    const int64_t a = FastIlsTcTime(m_, t0_, i, r), b = FastIlsTcTime(m_, t0_, r, i);
    if (a < 0 || b < 0 || (m_.var_known[r] && m_.var[r] != b) ||
        (m_.var_known[i] && m_.var[i] != a)) {
      return false;
    }
    for (const int v : m_.time_rep) {
      if (FastIlsTcTime(m_, v, i, r) != a || FastIlsTcTime(m_, v, r, i) != b) return false;
    }
    int tries = 0;
    for (const int64_t x : probes_) {
      if (x == i || x == r) continue;
      if (FastIlsTcTime(m_, t0_, i, x) - a != FastIlsTcTime(m_, t0_, r, x) - b ||
          FastIlsTcTime(m_, t0_, x, i) != FastIlsTcTime(m_, t0_, x, r) ||
          FastIlsTcCost(m_, m_.cost_rep[0], i, x) !=
              FastIlsTcCost(m_, m_.cost_rep[0], r, x)) {
        return false;
      }
      if (++tries == 3) break;
    }
    m_.var[i] = a;
    m_.var[r] = b;
    m_.var_known[i] = m_.var_known[r] = 1;
    return true;
  }

  FastIlsTc& m_;
  const int t0_;
  const std::vector<int>& tag_;
  std::vector<int64_t> probes_, rest_;
};

// Work times that something other than the arcs between locations tells: arcs
// between the two visits of an order at one place, the one that breaks may not
// overlap, the length of the dock interval. The others are part of all the arcs
// of a visit, any share of it will do.
bool FastIlsTcWorkTimes(FastIlsTc* m, const std::vector<int64_t>& dock) {
  const RoutingModel& model = m->model;
  const RoutingDimension& t = *m->time;
  const auto set = [m](int64_t i, int64_t w, const char* what) {
    if (m->var_known[i] && m->var[i] != w) {
      return m->Fail(absl::StrCat(what, " not the work time of the arcs, ",
                                  FastIlsTcName(*m, i)));
    }
    m->var[i] = w;
    m->var_known[i] = 1;
    return true;
  };
  for (const FastIlsTcOrder& o : m->orders) {
    if (m->arrive) set(o.d, 0, "");  // its work is in the arcs that lead to it
    if (o.q < 0) continue;
    const int v = m->time_rep[0];
    if (o.p >= 0) {
      set(o.p, FastIlsTcTime(*m, v, o.p, o.q), "");
      set(o.q, FastIlsTcTime(*m, v, o.q, o.p), "");
    }
    for (size_t h = 0; h < o.u.size(); ++h) {
      set(o.u[h], FastIlsTcTime(*m, v, o.u[h], o.l[h]), "");
      set(o.l[h], FastIlsTcTime(*m, v, o.l[h], o.u[h]), "");
    }
  }
  for (int v = 0; v < model.vehicles() && t.HasBreakConstraints(); ++v) {
    if (t.GetBreakIntervalsOfVehicle(v).empty()) continue;
    const auto& pre = model.TransitCallback(t.GetPreTravelEvaluatorOfVehicle(v));
    if (pre(model.Start(v), model.End(v)) != 0) return m->Fail("break after work at a start");
    for (const int64_t i : m->visits) {
      if (!set(i, pre(i, i), "work time of the breaks")) return false;
    }
  }
  for (const int64_t i : m->visits) {
    if (dock[i] < 0) continue;
    if (m->var_known[i] && m->var[i] != dock[i]) {
      m->odd[i] = 1;  // refused if a dock or a stock needs it (FastIlsTcWork)
    } else {
      set(i, dock[i], "");
    }
  }
  return true;
}

bool FastIlsTcLocations(FastIlsTc* m, const std::vector<int64_t>& dock,
                        const std::vector<int>& tag) {
  m->var.assign(m->role.size(), 0);
  m->var_known.assign(m->role.size(), 0);
  m->loc.assign(m->role.size(), -1);
  m->odd.assign(m->role.size(), 0);
  std::vector<int64_t> depots, hubs, customers;  // never one location
  for (const int64_t i : m->visits) {
    const FastIlsTcKind kind = m->role[i].kind;
    if (kind == kTcL) continue;  // FastIlsTcPlaces::Takes
    (kind == kTcD ? customers : kind == kTcU ? hubs : depots).push_back(i);
  }
  if (!FastIlsTcWorkTimes(m, dock)) return false;
  FastIlsTcPlaces places(m, tag);
  for (const auto* const set : {&depots, &hubs, &customers}) {
    if (!places.Group(*set)) return false;
  }
  places.Takes();
  FastIlsTcSplitByWindows(m, tag);
  if (absl::c_any_of(m->orders, [](const FastIlsTcOrder& o) { return o.dead; })) {
    m->nowhere = static_cast<int>(m->at.size());
    m->at.resize(m->at.size() + 2, {m->visits[0]});  // the arcs of some visit
  }
  return true;
}

}  // namespace
