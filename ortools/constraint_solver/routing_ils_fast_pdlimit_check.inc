// Fragment of routing_ils.cc (textual include), [c21]: ORT_ILS_FAST_CHECK of
// the pickup-to-delivery limits and node precedences, independent of the
// fast-path data (model callbacks and variables only). Included before
// routing_ils_fast_check.inc (FastIlsCheck calls FastIlsCheckStn).
//
// For each dimension with limits or precedences: one time line for all the
// routes (precedences may join two routes), start times >= the cumul
// minimum, <= the cumul maximum and the vehicle capacity, t(next) >= t(cur) +
// transit (<= with the slack maximum added), limit and precedence edges
// between performed visits. Least solution by Bellman-Ford (at most
// |visits| + 1 passes); no solution = a problem.
namespace {

void FastIlsCheckStn(const RoutingModel& model, const FastIlsResult& result,
                     int& problems) {
  const int64_t size = model.Size();
  const int64_t num_indices = size + model.vehicles();  // + ends
  constexpr int64_t kBig = std::numeric_limits<int64_t>::max() / 4;
  struct Edge {
    int64_t a, b, w;  // t(b) >= t(a) + w
  };
  for (const RoutingDimension* dim : model.GetDimensions()) {
    const bool lim = dim->HasPickupToDeliveryLimits();
    const auto& precs = dim->GetNodePrecedences();
    if (!lim && precs.empty()) continue;
    std::vector<int64_t> lb(num_indices, 0), ub(num_indices, kBig);
    std::vector<int> veh(num_indices, -1);
    std::vector<Edge> edges;
    int64_t nodes = 0;
    for (int v = 0; v < model.vehicles(); ++v) {
      if (v >= static_cast<int>(result.routes.size())) break;
      const std::vector<int64_t>& r = result.routes[v];
      if (r.empty()) continue;
      const int64_t cap = dim->vehicle_capacities()[v];
      std::vector<int64_t> path = {model.Start(v)};
      path.insert(path.end(), r.begin(), r.end());
      path.push_back(model.End(v));
      for (size_t k = 0; k < path.size(); ++k) {
        const int64_t i = path[k];
        const IntVar* cumul = dim->CumulVar(i);
        lb[i] = std::max<int64_t>(lb[i], cumul->Min());
        ub[i] = std::min({ub[i], cumul->Max(), cap});
        veh[i] = v;
        ++nodes;
        if (k + 1 == path.size()) break;
        const int64_t j = path[k + 1];
        const int64_t tr = dim->GetTransitValue(i, j, v);
        edges.push_back({i, j, tr});
        const int64_t smax = dim->SlackVar(i)->Max();
        if (smax < kBig) edges.push_back({j, i, -CapAdd(tr, smax)});
      }
    }
    int64_t bounds = 0;
    if (lim) {
      const auto& pairs = model.GetPickupAndDeliveryPairs();
      for (int k = 0; k < static_cast<int>(pairs.size()); ++k) {
        const auto& pa = pairs[k].pickup_alternatives;
        const auto& da = pairs[k].delivery_alternatives;
        for (int a = 0; a < static_cast<int>(pa.size()); ++a) {
          for (int b = 0; b < static_cast<int>(da.size()); ++b) {
            if (veh[pa[a]] < 0 || veh[da[b]] < 0) continue;
            const int64_t x = dim->GetPickupToDeliveryLimitForPair(k, a, b);
            if (x >= kBig) continue;
            edges.push_back({da[b], pa[a], -x});
            ++bounds;
          }
        }
      }
    }
    for (const auto& pr : precs) {
      if (veh[pr.first_node] < 0 || veh[pr.second_node] < 0) continue;
      edges.push_back({pr.first_node, pr.second_node, pr.offset});
      ++bounds;
    }
    bool ok = true;
    for (int64_t i = 0; i < num_indices && ok; ++i) {
      ok = veh[i] < 0 || lb[i] <= ub[i];
    }
    bool changed = true;
    for (int64_t pass = 0; ok && changed; ++pass) {
      if (pass > nodes + 1) {
        ok = false;  // positive cycle
        break;
      }
      changed = false;
      for (const Edge& e : edges) {
        const int64_t t = CapAdd(lb[e.a], e.w);
        if (t > lb[e.b]) {
          lb[e.b] = t;
          changed = true;
          if (t > ub[e.b]) {
            ok = false;
            break;
          }
        }
      }
    }
    if (!ok) {
      ++problems;
      fprintf(stderr,
              "fastils check: %s: no schedule meets the pickup-delivery "
              "limits / node precedences (%lld bounds)\n",
              dim->name().c_str(), static_cast<long long>(bounds));
    } else if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
      fprintf(stderr, "fastils check: %s: %lld pair bounds / precedences ok\n",
              dim->name().c_str(), static_cast<long long>(bounds));
    }
  }
}

}  // namespace
