// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: vehicle types
// (same arcs, same windows, same allowed visits) and the ranges of the time
// cumul of every visit for each of them.
namespace {

// Whether v may serve i, but for its capacities: OR-Tools forbids the vehicles too
// small for a visit, which would tell apart the visits of one location.
bool FastIlsTcAllowed(const FastIlsTc& m, int v, int64_t i) {
  if (FastIlsVehicleAllowed(m.model, v, i)) return true;
  const size_t nd = m.loads.size(), o = m.role[i].order;
  for (size_t k = 0; k < nd; ++k) {
    if (m.d.quantity[o * nd + k] > m.loads[k]->vehicle_capacities()[v]) return true;
  }
  return false;
}

// Splits the vehicles by what the rules of single visits see of them.
bool FastIlsTcSplitTypes(FastIlsTc* m) {
  const RoutingModel& model = m->model;
  const int nv = model.vehicles();
  std::set<std::vector<char>> sets;
  std::vector<char> bits(nv);
  std::set<std::vector<std::pair<int64_t, int64_t>>> seen;
  for (const int64_t i : m->visits) {
    bool all = true;
    for (int v = 0; v < nv; ++v) all &= bits[v] = FastIlsTcAllowed(*m, v, i);
    if (!all) sets.insert(bits);
    for (const int t : m->node_tops[i]) {
      std::vector<int> open = {t};
      while (!open.empty()) {
        const FastIlsUcNode& x = m->uc.nodes[open.back()];
        open.pop_back();
        if (x.op == kUcVeh) {  // used as a number
          for (int v = 0; v < nv; ++v) {
            std::fill(bits.begin(), bits.end(), 0);
            bits[v] = 1;
            sets.insert(bits);
          }
        }
        if (x.op == kUcIn && m->uc.nodes[x.kid[0]].op == kUcVeh) {
          std::vector<std::pair<int64_t, int64_t>> key;
          for (const FastIlsUcRange& r : x.in) key.push_back({r.lo, r.hi});
          if (!seen.insert(key).second) continue;
          for (int v = 0; v < nv; ++v) bits[v] = FastIlsUcInside(x.in, {v, v}) == 1;
          sets.insert(bits);
          continue;
        }
        open.insert(open.end(), x.kid.begin(), x.kid.end());
      }
    }
  }
  std::map<std::vector<int>, int> types;
  std::map<int, int> cost, time;
  m->type_of.resize(nv);
  for (int v = 0; v < nv; ++v) {
    const int c = model.GetCostClassIndexOfVehicle(v).value();
    const int t = m->time->vehicle_to_class(v);
    if (cost.insert({c, v}).second) m->cost_rep.push_back(v);
    if (time.insert({t, v}).second) m->time_rep.push_back(v);
    std::vector<int> key = {c, t};
    for (const std::vector<char>& s : sets) key.push_back(s[v]);
    const auto [it, fresh] = types.insert({key, static_cast<int>(types.size())});
    if (fresh) m->type_rep.push_back(v);
    m->type_of[v] = it->second;
  }
  if (types.size() > 256) return m->Fail("more than 256 vehicle types");
  return true;
}

bool FastIlsTcWindows(FastIlsTc* m) {
  if (!FastIlsTcSplitTypes(m)) return false;
  const auto& caps = m->time->vehicle_capacities();
  m->cumul_max = std::min(m->last, *std::max_element(caps.begin(), caps.end()));
  const int nk = m->type_rep.size();
  m->win.assign(nk, std::vector<std::vector<FastIlsUcRange>>(m->role.size()));
  for (const int64_t i : m->visits) {
    if ((i & 63) == 0 && m->Late()) return m->Fail("no time left to read the model");
    if (m->time->SlackVar(i)->Min() != 0 || !FastIlsRxFull(m->time->SlackVar(i))) {
      return m->Fail("waiting forced after " + FastIlsTcName(*m, i));
    }
    // As long as a day: no limit.
    m->slack[i] = std::min(m->slack[i], m->time->SlackVar(i)->Max());
    if (m->slack[i] >= m->last - m->first) m->slack[i] = kTcNoLimit;
    const std::vector<int>& tops = m->node_tops[i];
    for (int k = 0; k < nk; ++k) {
      const int v = m->type_rep[k];
      if (!FastIlsTcAllowed(*m, v, i)) continue;
      std::vector<FastIlsUcRange>& out = m->win[k][i];
      // Nobody works after the last route: larger bounds are cut.
      for (FastIlsUcRange r : m->open[i]) {
        r.hi = std::min(r.hi, m->cumul_max);
        if (r.lo <= r.hi) FastIlsTcRuleRanges(*m, tops, v, r.lo, r.hi, &out);
      }
    }
  }
  for (const int64_t i : m->visits) {  // to the times of the search
    if (m->shift[i] == 0) continue;
    for (int k = 0; k < nk; ++k) {
      for (FastIlsUcRange& r : m->win[k][i]) {
        r = {std::max<int64_t>(0, r.lo - m->shift[i]), r.hi - m->shift[i]};
      }
      std::erase_if(m->win[k][i], [](const FastIlsUcRange& r) { return r.hi < r.lo; });
    }
  }
  return true;
}

}  // namespace
