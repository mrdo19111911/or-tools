// Fragment of routing_ils.cc (textual include, after
// routing_ils_fast_prec.inc): [dot21] FastIlsContraDimOk refuses node
// precedences and pickup-to-delivery limits of a dimension that contradict
// each other or the routes (the model then has no solution with the nodes
// concerned visited; the fast path is not the place to find that out):
// - a cycle of precedences with a positive total offset;
// - a precedence delivery -> pickup with a positive offset inside a pair
//   (the pickup comes first on the route, transits >= 0);
// - a limit below the shortest transit path pickup -> delivery (slacks >= 0)
//   for every vehicle class, on a mandatory pair (an optional one is left
//   out by the search).
// Conservative: optional nodes are refused too for precedences.
namespace {

// Longest paths over the precedence graph: a positive cycle remains improving
// after as many rounds as nodes.
bool FastIlsPrecPositiveCycle(
    const std::vector<RoutingDimension::NodePrecedence>& precs) {
  absl::flat_hash_map<int64_t, int64_t> dist;
  for (const auto& p : precs) {
    dist[p.first_node] = 0;
    dist[p.second_node] = 0;
  }
  const int rounds = dist.size() + 1;
  for (int r = 0; r < rounds; ++r) {
    bool changed = false;
    for (const auto& p : precs) {
      const int64_t v = CapAdd(dist[p.first_node], p.offset);
      if (v > dist[p.second_node]) {
        dist[p.second_node] = v;
        changed = true;
      }
    }
    if (!changed) return false;
  }
  return true;
}

// Shortest transit path from -> to over all nodes (Dijkstra, O(n^2)), or -1
// if a negative transit is seen (no bound then).
int64_t FastIlsShortestTransit(const RoutingModel& model,
                               const RoutingDimension* dim, int vehicle,
                               int64_t from, int64_t to) {
  const int64_t n = model.Size() + model.vehicles();
  const auto& transit = dim->transit_evaluator(vehicle);
  std::vector<int64_t> dist(n, std::numeric_limits<int64_t>::max());
  std::vector<char> done(n, 0);
  dist[from] = 0;
  for (;;) {
    int64_t u = -1;
    for (int64_t i = 0; i < n; ++i) {
      if (!done[i] && dist[i] != std::numeric_limits<int64_t>::max() &&
          (u < 0 || dist[i] < dist[u])) {
        u = i;
      }
    }
    if (u < 0) return -1;
    if (u == to) return dist[u];
    done[u] = 1;
    if (u != from && (u >= model.Size() || model.IsStart(u))) continue;
    for (int64_t j = 0; j < model.Size(); ++j) {
      if (done[j] || j == u || model.IsStart(j)) continue;
      const int64_t t = transit(u, j);
      if (t < 0) return -1;
      dist[j] = std::min(dist[j], CapAdd(dist[u], t));
    }
  }
}

// i must be visited: no disjunction, or a mandatory one of i alone.
bool FastIlsMustVisit(const RoutingModel& model, int64_t i) {
  const auto& djs = model.GetDisjunctionIndices(i);
  for (const auto dj : djs) {
    if (model.GetDisjunctionPenalty(dj) < 0 &&
        model.GetDisjunctionNodeIndices(dj).size() == 1) {
      return true;
    }
  }
  return djs.empty();
}

bool FastIlsContraDimOk(const RoutingModel& model,
                        const RoutingDimension* dim) {
  const auto& precs = dim->GetNodePrecedences();
  if (!precs.empty()) {
    if (FastIlsPrecPositiveCycle(precs)) {
      return FastIlsWhy("node precedences in a cycle with a positive offset");
    }
    for (const auto& pr : precs) {
      if (pr.offset > 0 &&
          FastIlsPrecPair(model, pr.second_node, pr.first_node) >= 0) {
        return FastIlsWhy("node precedence delivery -> pickup in a pair");
      }
    }
  }
  if (!dim->HasPickupToDeliveryLimits()) return true;
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  for (int k = 0; k < static_cast<int>(pairs.size()); ++k) {
    if (pairs[k].pickup_alternatives.size() != 1 ||
        pairs[k].delivery_alternatives.size() != 1) {
      continue;  // refused by FastIlsPdLimitDimOk if limited
    }
    const int64_t lim = dim->GetPickupToDeliveryLimitForPair(k, 0, 0);
    if (lim == std::numeric_limits<int64_t>::max()) continue;
    const int64_t p = pairs[k].pickup_alternatives[0];
    const int64_t d = pairs[k].delivery_alternatives[0];
    if (!FastIlsMustVisit(model, p) && !FastIlsMustVisit(model, d)) continue;
    bool all_below = true;
    std::vector<char> seen_class(model.vehicles(), 0);
    for (int v = 0; v < model.vehicles() && all_below; ++v) {
      const int c = dim->vehicle_to_class(v);
      if (seen_class[c]) continue;
      seen_class[c] = 1;
      if (dim->transit_evaluator(v)(p, d) <= lim) {
        all_below = false;  // direct arc fits: no Dijkstra
        break;
      }
      const int64_t sp = FastIlsShortestTransit(model, dim, v, p, d);
      if (sp < 0 || sp <= lim) all_below = false;
    }
    if (all_below) {
      return FastIlsWhy("pickup-delivery limit below the shortest transit");
    }
  }
  return true;
}

}  // namespace
