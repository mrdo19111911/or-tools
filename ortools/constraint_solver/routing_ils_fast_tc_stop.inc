// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the search stops by
// itself when the user asked for no metaheuristic, that is for a search that ends
// at a local optimum: see routing_ils_fast_tc_rounds.inc.
namespace {

// Whether the fast path is on without having been asked for. A model that cannot
// tell (a bool): whether it is on.
template <class Model>
bool FastIlsTcByDefault(const Model& model) {
  if constexpr (std::is_same_v<decltype(model.ils_fast_path_), bool>) {
    return model.ils_fast_path_;
  } else {
    return model.ils_fast_path_ == 2;
  }
}

// Not in strict mode, whose time is used up.
bool FastIlsTcStopsEarly(const RoutingModel& model, const RoutingSearchParameters& p) {
  const auto meta = p.local_search_metaheuristic();
  return FastIlsTcByDefault(model) && !FastIlsStrict(model) &&
         !p.use_iterated_local_search() && p.local_search_metaheuristics().empty() &&
         (meta == LocalSearchMetaheuristic::UNSET ||
          meta == LocalSearchMetaheuristic::AUTOMATIC ||
          meta == LocalSearchMetaheuristic::GREEDY_DESCENT);
}

// Time of the first round, of all of them, and the limit if the user set none.
absl::Duration FastIlsTcStopFirst(const RoutingModel& model) {
  return absl::Milliseconds(std::max<int64_t>(15, model.Size()));
}
absl::Duration FastIlsTcStopMost(const RoutingModel& model) {
  return absl::Milliseconds(std::clamp<int64_t>(80 * model.Size(), 2000, 60000));
}
absl::Duration FastIlsTcStopLimit(const RoutingModel& model) {
  return absl::Seconds(std::clamp(0.1 * model.Size(), 10.0, 600.0));
}

// The data with the vehicles of `fleet` only.
TcData FastIlsTcFleet(const TcData& d, const std::vector<int>& fleet) {
  TcData out = d;
  out.vehicles.clear();
  out.capacity.clear();
  for (const int v : fleet) {
    out.vehicles.push_back(d.vehicles[v]);
    const auto from = d.capacity.begin() + static_cast<int64_t>(v) * d.num_dims;
    out.capacity.insert(out.capacity.end(), from, from + d.num_dims);
  }
  return out;
}

// The data with all orders through hubs, then through one hub, the most used
// ones, at most 4. An order that may not is as it was.
std::vector<TcData> FastIlsTcWays(const TcData& d) {
  std::vector<TcData> out;
  std::vector<std::pair<int, int>> uses(d.hubs.size());
  for (size_t h = 0; h < d.hubs.size(); ++h) uses[h] = {0, static_cast<int>(h)};
  for (const TcOrder& o : d.orders) {
    for (const TcOrderHub& h : o.hubs) --uses[h.hub].first;
  }
  std::erase_if(uses, [](const auto& x) { return x.first == 0; });
  if (uses.empty()) return out;
  std::sort(uses.begin(), uses.end());
  for (int k = uses.size() == 1 ? 0 : -1; k < std::min<int>(4, uses.size()); ++k) {
    TcData& x = out.emplace_back(d);
    for (TcOrder& o : x.orders) {
      std::vector<TcOrderHub> hubs = o.hubs;
      if (k >= 0) std::erase_if(hubs, [&](const TcOrderHub& h) { return h.hub != uses[k].second; });
      if (hubs.empty()) continue;
      o.hubs = std::move(hubs);
      o.direct = false;
    }
  }
  return out;
}

// The vehicles of a plan but one, for each kind of vehicle in it, at most 8.
// Of a plan with one vehicle: one of each other kind with no higher fixed cost,
// hard to change to when all orders are in it.
std::vector<std::vector<int>> FastIlsTcFewer(const TcData& d, const TcSolution& s) {
  std::vector<int> used;
  for (const TcRoute& r : s.routes) {
    if (!r.acts.empty()) used.push_back(r.vehicle);
  }
  std::vector<std::vector<int>> out;
  if (used.empty()) return out;
  std::vector<std::vector<int64_t>> kinds;
  const auto kind_of = [&d](int v) {
    const TcVehicle& x = d.vehicles[v];
    std::vector<int64_t> kind = {x.type, x.first_cost, x.last_cost, x.fixed_cost, x.time_cost};
    for (int k = 0; k < d.num_dims; ++k) kind.push_back(d.capacity[v * d.num_dims + k]);
    return kind;
  };
  if (used.size() == 1) {
    kinds.push_back(kind_of(used[0]));
    for (int v = 0; v < static_cast<int>(d.vehicles.size()) && out.size() < 8; ++v) {
      std::vector<int64_t> kind = kind_of(v);
      if (d.vehicles[v].fixed_cost > d.vehicles[used[0]].fixed_cost) continue;
      if (absl::c_linear_search(kinds, kind)) continue;
      kinds.push_back(std::move(kind));
      out.push_back({v});
    }
    return out;
  }
  for (const int v : used) {
    std::vector<int64_t> kind = kind_of(v);
    if (out.size() == 8 || absl::c_linear_search(kinds, kind)) continue;
    kinds.push_back(std::move(kind));
    std::vector<int>& fleet = out.emplace_back(used);
    fleet.erase(std::find(fleet.begin(), fleet.end(), v));
  }
  return out;
}

// The data with the mandatory orders only, *some: which ones.
TcData FastIlsTcMust(const TcData& d, std::vector<int>* some) {
  TcData out = d;
  out.orders.clear();
  out.quantity.clear();
  for (size_t o = 0; o < d.orders.size(); ++o) {
    if (!d.orders[o].mandatory) continue;
    some->push_back(static_cast<int>(o));
    out.orders.push_back(d.orders[o]);
    const auto from = d.quantity.begin() + static_cast<int64_t>(o) * d.num_dims;
    out.quantity.insert(out.quantity.end(), from, from + d.num_dims);
  }
  return out;
}

// A solution of the orders `some`, as one of all: the others are left out.
void FastIlsTcWithAll(const TcData& d, const std::vector<int>& some, TcSolution* s) {
  std::vector<char> known(d.orders.size(), 0);
  for (const int o : some) known[o] = 1;
  for (TcRoute& r : s->routes) {
    for (TcAct& a : r.acts) a.order = some[a.order];
  }
  for (int& o : s->dropped) o = some[o];
  for (size_t o = 0; o < d.orders.size(); ++o) {
    if (known[o]) continue;
    s->dropped.push_back(static_cast<int>(o));
    s->cost += d.orders[o].penalty;
  }
}

}  // namespace
