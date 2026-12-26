// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: work times, windows
// and hubs into TcData, once the visits have their locations.
namespace {

void FastIlsTcWindowsOut(FastIlsTc* m) {
  TcData& d = m->d;
  d.win_begin = {0};
  std::vector<TcWindow> w;
  for (size_t k = 0; k < m->type_rep.size(); ++k) {
    for (int l = 0; l < d.num_locs; ++l) {
      FastIlsTcOneWindow(*m, m->at[l], static_cast<int>(k), &w);
      if (m->nowhere >= 0 && l >= m->nowhere) w.clear();
      d.allowed.push_back(!w.empty());
      d.win.insert(d.win.end(), w.begin(), w.end());
      d.win_begin.push_back(static_cast<int>(d.win.size()));
    }
  }
}

// Bounds of cumul(take) - cumul(drop), by drop, in the times of the search.
using FastIlsTcGaps = std::unordered_map<int64_t, std::pair<int64_t, int64_t>>;

bool FastIlsTcReadGaps(FastIlsTc* m, const std::vector<FastIlsTcSync>& extra, FastIlsTcGaps* gap) {
  const auto narrow = [gap, m](int64_t u, int64_t lo, int64_t hi) {
    const auto it = gap->insert({u, {kFastIlsUcMin, kFastIlsUcMax}}).first;
    const FastIlsTcRole& r = m->role[u];
    const int64_t by = m->shift[u] - m->shift[m->orders[r.order].l[r.hub]];
    if (lo > kFastIlsUcMin) lo = CapAdd(lo, by);
    if (hi < kFastIlsUcMax) hi = CapAdd(hi, by);
    it->second = {std::max(it->second.first, lo), std::min(it->second.second, hi)};
  };
  for (const FastIlsTcSync& s : extra) narrow(s.u, s.lo, s.hi);
  for (const auto& p : m->time->GetNodePrecedences()) {
    const FastIlsTcRole &a = m->role[p.first_node], &b = m->role[p.second_node];
    if (a.order < 0 || a.order != b.order || a.hub < 0 || a.hub != b.hub ||
        a.kind == b.kind) {
      return m->Fail("node precedence other than between a drop and its take");
    }
    if (a.kind == kTcU) narrow(p.first_node, p.offset, kFastIlsUcMax);
    if (a.kind == kTcL) narrow(p.second_node, kFastIlsUcMin, CapOpp(p.offset));
  }
  return true;
}

// Hub by location, with a storage or not.
using FastIlsTcHubIds = std::map<std::pair<int, bool>, int>;

// The hubs that order k may use, in the order of FastIlsTcOrder::u.
bool FastIlsTcHubsOf(FastIlsTc* m, size_t k, const FastIlsTcGaps& gap, FastIlsTcHubIds* hubs) {
  TcData& d = m->d;
  const FastIlsTcOrder& o = m->orders[k];
  TcOrder& out = d.orders[k];
  for (size_t h = 0; h < o.u.size(); ++h) {
    if (o.shut[h]) continue;
    const int64_t u = o.u[h], l = o.l[h];
    const std::string name = absl::StrCat(" at a hub, order ", k);
    if (m->loc[u] != m->loc[l]) {
      return m->Fail("drop and take of different places or windows" + name);
    }
    const auto it = gap.find(u);
    if (it == gap.end()) return m->Fail("take not after the drop" + name);
    const auto [lo, hi] = it->second;
    const bool storage = hi == kFastIlsUcMax;
    if (storage ? lo < m->var[u] : lo != 0 || hi != 0) {
      return m->Fail(storage ? "take before the end of the drop" + name
                             : "bounded time between drop and take" + name);
    }
    const int64_t buffer = storage ? lo - m->var[u] : 0;
    const auto [hub, fresh] =
        hubs->insert({{m->loc[u], storage}, static_cast<int>(d.hubs.size())});
    if (fresh) d.hubs.push_back({m->loc[u], storage, false});
    out.hubs.push_back({hub->second, m->var[u], m->var[l], m->slack[u], m->slack[l],
                        buffer});
  }
  return true;
}

bool FastIlsTcPlacesOut(FastIlsTc* m, const std::vector<FastIlsTcSync>& extra) {
  TcData& d = m->d;
  d.num_locs = m->at.size();
  d.docks.assign(d.num_locs, 0);
  FastIlsTcWindowsOut(m);
  FastIlsTcGaps gap;
  if (!FastIlsTcReadGaps(m, extra, &gap)) return false;
  FastIlsTcHubIds hubs;
  for (size_t k = 0; k < m->orders.size(); ++k) {
    const FastIlsTcOrder& o = m->orders[k];
    TcOrder& out = d.orders[k];
    if (o.dead) {
      out.depot = m->nowhere;
      out.customer = m->nowhere + 1;
      continue;
    }
    out.depot = m->loc[o.load()];
    out.direct = o.direct;
    out.slack_load = m->slack[o.load()];
    out.slack_deliver = m->slack[o.d];
    out.customer = m->loc[o.d];
    out.var_load = m->var[o.load()];
    out.var_deliver = m->var[o.d];
    const bool two = o.p >= 0 && o.q >= 0 && !m->idle[o.q];
    if (two && (m->loc[o.q] != out.depot || m->var[o.q] != out.var_load)) {
      return m->Fail(absl::StrCat("two pickups of order ", k, " differ (place, time, windows)"));
    }
    if (two && m->slack[o.q] != out.slack_load) {
      return m->Fail(absl::StrCat("two pickups of order ", k, " differ (slack_max)"));
    }
    if (!FastIlsTcHubsOf(m, k, gap, &hubs)) return false;
  }
  d.hub_cap.assign(d.hubs.size() * d.num_dims, 0);
  return true;
}

}  // namespace
