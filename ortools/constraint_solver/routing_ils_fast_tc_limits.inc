// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: docks of the
// locations and stocks of the hubs, from the Cumulative constraints whose
// intervals FastIlsTcWork has understood.
namespace {

class FastIlsTcLimits {
 public:
  explicit FastIlsTcLimits(FastIlsTc* m) : m_(*m) {}

  // Visits tied by Cumulative constraints, or being one stay at a hub, have one
  // tag; -1: in none. Places with several tags are told apart, even if the way
  // between them is free.
  std::vector<int> Tags() {
    std::vector<int> tag(m_.role.size(), -1), up(m_.role.size());
    std::iota(up.begin(), up.end(), 0);
    const auto top = [&up](int64_t i) {
      while (up[i] != i) i = up[i] = up[up[i]];
      return static_cast<int>(i);
    };
    for (const FastIlsTcCt& c : m_.cts) {
      if (c.type != ModelVisitor::kCumulative) continue;
      const auto first = [&](IntervalVar* iv) {
        const auto it = m_.stay.find(iv);
        return it == m_.stay.end() ? m_.work.at(iv) : it->second;
      };
      for (IntervalVar* const iv : c.ivs) {
        const int64_t i = first(iv);
        up[top(i)] = top(first(c.ivs[0]));
        tag[i] = 0;
      }
    }
    for (const FastIlsTcOrder& o : m_.orders) {
      for (size_t h = 0; h < o.u.size(); ++h) {
        up[top(o.l[h])] = top(o.u[h]);
        tag[o.u[h]] = tag[o.l[h]] = std::max(tag[o.u[h]], tag[o.l[h]]);
      }
    }
    for (size_t i = 0; i < tag.size(); ++i) {
      if (tag[i] >= 0) tag[i] = top(i);
    }
    return tag;
  }

  // Docks and stocks, once the locations and the hubs are known.
  bool Read() {
    std::vector<char> done(m_.d.hubs.size() * m_.d.num_dims, 0);
    for (const FastIlsTcCt& c : m_.cts) {
      if (c.type != ModelVisitor::kCumulative || c.ivs.empty()) continue;
      if (m_.stay.count(c.ivs[0]) > 0 ? !Stock(c, &done) : !Docks(c)) return false;
    }
    TcData& d = m_.d;
    for (size_t h = 0; h < d.hubs.size(); ++h) {
      for (int k = 0; k < d.num_dims && d.hubs[h].has_cap; ++k) {
        if (!done[h * d.num_dims + k]) d.hub_cap[h * d.num_dims + k] = AllAt(h, k);
      }
    }
    return true;
  }

 private:
  bool Bad(const FastIlsTcCt& c) {
    return m_.Fail("interval constraint not known: " + c.text);
  }

  bool Docks(const FastIlsTcCt& c) {
    for (IntervalVar* const iv : c.ivs) {
      const int64_t i = m_.work.at(iv);
      if (i < 0 || !m_.odd[i] || m_.idle[i]) continue;
      if (static_cast<int64_t>(c.ivs.size()) <= c.cap) return true;  // never full
      return m_.Fail(absl::StrCat("dock held for ", iv->DurationMin(), ", work of ", m_.var[i],
                                  ", ", FastIlsTcName(m_, i)));
    }
    int at = -1;
    size_t count = 0;
    std::set<int64_t> seen;
    for (size_t k = 0; k < c.ivs.size(); ++k) {
      const int64_t i = m_.work.at(c.ivs[k]);
      if (i < 0 || c.demands[k] != 1 || !seen.insert(i).second) return Bad(c);
      if (m_.idle[i] || m_.var[i] == 0) continue;
      if (at >= 0 && at != m_.loc[i]) {
        return m_.Fail("docks shared by several places or windows: " + c.text);
      }
      at = m_.loc[i];
      ++count;
    }
    if (at < 0) return true;
    for (const int64_t i : m_.at[at]) count -= m_.var[i] > 0;
    if (count != 0) return m_.Fail("docks that not all visits of the place use: " + c.text);
    if (c.cap < 1) return Bad(c);
    int& docks = m_.d.docks[at];
    docks = static_cast<int>(std::min<int64_t>(docks > 0 ? docks : c.cap, c.cap));
    return true;
  }

  int64_t AllAt(int hub, int dim) const {
    int64_t sum = 0;
    for (size_t o = 0; o < m_.d.orders.size(); ++o) {
      for (const TcOrderHub& h : m_.d.orders[o].hubs) {
        if (h.hub == hub) sum += m_.d.quantity[o * m_.d.num_dims + dim];
      }
    }
    return sum;
  }

  // The stay k of `c`, begun by the drop u: long enough for the solver, and over
  // with the work of the take, as the search has it.
  bool Long(const FastIlsTcCt& c, size_t k, int64_t u, int hub) {
    const FastIlsTcRole& r = m_.role[u];
    const int64_t l = m_.orders[r.order].l[r.hub];
    const int64_t work = m_.stay_ends[c.ivs[k]][1]->DurationMin();
    if (work > m_.var[l]) {
      return m_.Fail(absl::StrCat("stay at a hub until ", work, " after the begin of the take, work of ",
                                  m_.var[l], ", ", FastIlsTcName(m_, l)));
    }
    if (!c.stays || c.demands[k] == 0) return true;
    for (TcOrderHub& h : m_.d.orders[r.order].hubs) {
      if (h.hub != hub) continue;
      const int64_t least = h.var_drop + h.buffer + m_.shift[l] - m_.shift[u] + work;
      if (least < 1) h.buffer += 1 - least;
    }
    return true;
  }

  bool Stock(const FastIlsTcCt& c, std::vector<char>* done) {
    TcData& d = m_.d;
    int hub = -1;
    std::unordered_map<int, int64_t> demand;  // by order
    for (size_t k = 0; k < c.ivs.size(); ++k) {
      const auto it = m_.stay.find(c.ivs[k]);
      if (it == m_.stay.end()) return Bad(c);
      if (m_.idle[it->second]) continue;
      const FastIlsTcRole& r = m_.role[it->second];
      const auto& shut = m_.orders[r.order].shut;  // not in TcOrder::hubs
      const int h = d.orders[r.order]
                        .hubs[r.hub - std::count(shut.begin(), shut.begin() + r.hub, 1)].hub;
      if ((hub >= 0 && h != hub) || !demand.insert({r.order, c.demands[k]}).second) {
        return m_.Fail("stock shared by several hubs: " + c.text);
      }
      hub = h;
      if (!Long(c, k, it->second, h)) return false;
    }
    if (hub < 0) return true;
    if (!d.hubs[hub].storage) return m_.Fail("stock of a hub with direct transfers");
    for (int k = 0; k < d.num_dims; ++k) {
      bool same = !(*done)[hub * d.num_dims + k];
      for (size_t o = 0; o < d.orders.size() && same; ++o) {
        const bool uses = std::any_of(d.orders[o].hubs.begin(), d.orders[o].hubs.end(),
                                      [hub](const TcOrderHub& h) { return h.hub == hub; });
        const auto it = demand.find(static_cast<int>(o));
        same = !uses || d.quantity[o * d.num_dims + k] ==
                            (it == demand.end() ? 0 : it->second);
      }
      if (!same) continue;
      (*done)[hub * d.num_dims + k] = 1;
      d.hubs[hub].has_cap = true;
      d.hub_cap[hub * d.num_dims + k] = c.cap;
      return true;
    }
    return m_.Fail("stock at a hub that is not that of a load dimension: " + c.text);
  }

  FastIlsTc& m_;
};

}  // namespace
