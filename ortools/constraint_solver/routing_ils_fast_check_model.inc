// Fragment of routing_ils.cc (textual include): ORT_ILS_FAST_CHECK diagnostic
// of RunFastIls: breaks, visit types, pairs, pair order (from the model only).
namespace {

  // [patch brk] Driver breaks, independent of the fast-path data: from the
  // model's transits, visit transits (pre-travel evaluator of each arc),
  // cumul ranges and break intervals, a dynamic program over the number of
  // breaks done (earliest cumul at each node); a break starts after the
  // visit of the node it follows ends and before the next cumul, the leg
  // needs transit + break durations; breaks left must start after the end.
int FastIlsCheckBreaks(const RoutingModel& model, const FastIlsData& data,
                       const FastIlsDimensions& dims,
                       const FastIlsResult& result, int& problems) {
  int brk_routes = 0;
  if (dims.time != nullptr && dims.time->HasBreakConstraints()) {
    const RoutingDimension* td = dims.time;
    const int64_t kBig = std::numeric_limits<int64_t>::max() / 4;
    for (int v = 0; v < data.num_vehicles; ++v) {
      const std::vector<int64_t>& r = result.routes[v];
      const auto& ivs = td->GetBreakIntervalsOfVehicle(v);
      if (r.empty() || ivs.empty()) continue;
      ++brk_routes;
      std::vector<std::pair<int64_t, int>> order;
      for (int k = 0; k < static_cast<int>(ivs.size()); ++k) {
        order.push_back({ivs[k]->StartMin(), k});
      }
      std::sort(order.begin(), order.end());
      std::vector<int64_t> ba, bb, bd;
      for (const auto& [x, k] : order) {
        ba.push_back(ivs[k]->StartMin());
        bb.push_back(ivs[k]->StartMax());
        bd.push_back(ivs[k]->DurationMin());
      }
      const int nb = ba.size();
      std::vector<int64_t> path = {model.Start(v)};
      path.insert(path.end(), r.begin(), r.end());
      path.push_back(model.End(v));
      const int64_t cap = td->vehicle_capacities()[v];
      const int ev = td->GetPreTravelEvaluatorOfVehicle(v);
      std::vector<int64_t> cur(nb + 1, kBig), nxt(nb + 1);
      {
        const IntVar* c0 = td->CumulVar(path[0]);
        int64_t end_prev = std::numeric_limits<int64_t>::min() / 4;
        for (int k = 0; k <= nb; ++k) {
          if (k > 0) {
            const int64_t sb = std::max(end_prev, ba[k - 1]);
            if (sb > bb[k - 1]) break;
            end_prev = sb + bd[k - 1];
          }
          const int64_t t = std::max(std::max<int64_t>(0, c0->Min()),
                                     end_prev);
          if (t <= std::min(cap, c0->Max())) cur[k] = t;
        }
      }
      bool feasible = true;
      for (size_t j = 0; j + 1 < path.size() && feasible; ++j) {
        const int64_t tr = td->GetTransitValue(path[j], path[j + 1], v);
        const int64_t sv =
            ev >= 0 ? model.TransitCallback(ev)(path[j], path[j + 1]) : 0;
        const IntVar* cn = td->CumulVar(path[j + 1]);
        const int64_t open = std::max<int64_t>(0, cn->Min());
        const int64_t close = std::min(cap, cn->Max());
        std::fill(nxt.begin(), nxt.end(), kBig);
        for (int k = 0; k <= nb; ++k) {
          const int64_t s = cur[k];
          if (s >= kBig) continue;
          int64_t t = s + sv;
          int64_t rest = 0;
          for (int m = 0; k + m <= nb; ++m) {
            if (m > 0) {
              const int b = k + m - 1;
              const int64_t sb = std::max(t, ba[b]);
              if (sb > bb[b]) break;
              t = sb + bd[b];
              rest += bd[b];
            }
            const int64_t arr = m > 0 ? std::max(s + tr + rest, t) : s + tr;
            const int64_t x = std::max(arr, open);
            if (x <= close) nxt[k + m] = std::min(nxt[k + m], x);
          }
        }
        cur.swap(nxt);
        feasible = false;
        for (int k = 0; k <= nb; ++k) {
          if (cur[k] < kBig && (j + 2 < path.size() || k == nb ||
                                cur[k] <= bb[k])) {
            feasible = true;
          }
        }
      }
      if (!feasible) {
        ++problems;
        fprintf(stderr, "fastils check: vehicle %d no break schedule\n", v);
      }
    }
  }
  return brk_routes;
}

  // [patch inc] Visit types, from the model only: its own checker (the one
  // of the CP constraint TypeRegulationsConstraint, temporal and hard
  // incompatibilities) and the rule of TypeRegulationsFilter (the types of
  // the visits whose policy is not ADDED_TYPE_REMOVED_FROM_VEHICLE, start
  // included, pairwise without hard incompatibility).
int FastIlsCheckTypes(const RoutingModel& model, const FastIlsData& data,
                      const FastIlsResult& result, int& problems) {
  int inc_routes = 0;
  if (model.HasTypeRegulations()) {
    TypeIncompatibilityChecker checker(model, true);
    TypeRequirementChecker req_checker(model);
    const int num_types = model.GetNumberOfVisitTypes();
    std::vector<int64_t> next(model.Size(), -1);
    std::vector<int> count(std::max(num_types, 0));
    for (int v = 0; v < data.num_vehicles; ++v) {
      const std::vector<int64_t>& r = result.routes[v];
      if (r.empty()) continue;
      ++inc_routes;
      int64_t p = model.Start(v);
      for (const int64_t i : r) {
        next[p] = i;
        p = i;
      }
      next[p] = model.End(v);
      auto acc = [&next](int64_t i) { return next[i]; };
      if (!checker.CheckVehicle(v, acc) || !req_checker.CheckVehicle(v, acc)) {
        ++problems;
        fprintf(stderr, "fastils check: vehicle %d type regulations violated\n",
                v);
      }
      std::fill(count.begin(), count.end(), 0);
      for (int64_t i = model.Start(v); !model.IsEnd(i); i = next[i]) {
        const int t = model.GetVisitType(i);
        if (t >= 0 && model.GetVisitTypePolicy(i) !=
                          RoutingModel::ADDED_TYPE_REMOVED_FROM_VEHICLE) {
          ++count[t];
        }
      }
      for (int t = 0; t < num_types; ++t) {
        if (count[t] == 0) continue;
        for (const int u : model.GetHardTypeIncompatibilitiesOfType(t)) {
          if (u >= 0 && u < num_types && count[u] > 0) {
            ++problems;
            fprintf(stderr,
                    "fastils check: vehicle %d hard incompatible types %d "
                    "%d\n",
                    v, t, u);
          }
        }
      }
    }
  }
  return inc_routes;
}

  // [patch pd] Pairs: same route, pickup first. [patch pdo] Or both left
  // out (their penalties are added, and a mandatory one reported, by the
  // loop over the unvisited indices below); never half served.
int FastIlsCheckPairs(const RoutingModel& model, const FastIlsData& data,
                      const FastIlsResult& result, int& problems) {
  int pairs_out = 0;
  {
    std::vector<int> route_of(model.Size(), -1), pos(model.Size(), -1);
    for (int v = 0; v < data.num_vehicles; ++v) {
      const std::vector<int64_t>& r = result.routes[v];
      for (int k = 0; k < static_cast<int>(r.size()); ++k) {
        route_of[r[k]] = v;
        pos[r[k]] = k;
      }
    }
    for (const auto& pair : model.GetPickupAndDeliveryPairs()) {
      const int64_t p = pair.pickup_alternatives[0];
      const int64_t q = pair.delivery_alternatives[0];
      if (FastIlsPaIndex(model, p)) continue;  // [dot20 pdalt] CheckPa
      if (route_of[p] < 0 && route_of[q] < 0) {
        ++pairs_out;
        continue;
      }
      if (route_of[p] < 0 || route_of[q] < 0) {
        ++problems;
        fprintf(stderr,
                "fastils check: pair (%lld, %lld) half served (routes %d "
                "%d)\n",
                static_cast<long long>(p), static_cast<long long>(q),
                route_of[p], route_of[q]);
        continue;
      }
      if (route_of[p] != route_of[q] || pos[p] > pos[q]) {
        ++problems;
        fprintf(stderr,
                "fastils check: pair (%lld, %lld) routes %d %d positions %d "
                "%d\n",
                static_cast<long long>(p), static_cast<long long>(q),
                route_of[p], route_of[q], pos[p], pos[q]);
      }
    }
  }
  return pairs_out;
}

  // [patch lifo] Pair order, from the model only (pairs, policies), as
  // PickupDeliveryFilter::AcceptPathOrdered: along each route with policy
  // LIFO / FIFO a stack / queue of the pickups, every delivery must be its
  // top / front, empty at the end.
int FastIlsCheckPolicies(const RoutingModel& model, const FastIlsData& data,
                         const FastIlsResult& result, int& problems) {
  int pol_routes = 0;
  if (!model.GetPickupAndDeliveryPairs().empty()) {
    std::vector<int> pair_of(model.Size(), -1);
    std::vector<char> is_pickup(model.Size(), 0);
    const auto& pairs = model.GetPickupAndDeliveryPairs();
    for (int k = 0; k < static_cast<int>(pairs.size()); ++k) {
      for (const int64_t i : pairs[k].pickup_alternatives) {
        pair_of[i] = k;
        is_pickup[i] = 1;
      }
      for (const int64_t i : pairs[k].delivery_alternatives) pair_of[i] = k;
    }
    for (int v = 0; v < data.num_vehicles; ++v) {
      const RoutingModel::PickupAndDeliveryPolicy policy =
          model.GetPickupAndDeliveryPolicyOfVehicle(v);
      if (policy == RoutingModel::PICKUP_AND_DELIVERY_NO_ORDER) continue;
      const std::vector<int64_t>& r = result.routes[v];
      if (r.empty()) continue;
      ++pol_routes;
      const bool lifo = policy == RoutingModel::PICKUP_AND_DELIVERY_LIFO;
      std::deque<int> open;
      bool ok = true;
      for (const int64_t i : r) {
        if (pair_of[i] < 0) continue;
        if (is_pickup[i]) {
          open.push_back(pair_of[i]);
          continue;
        }
        if (open.empty() ||
            (lifo ? open.back() : open.front()) != pair_of[i]) {
          ok = false;
          break;
        }
        if (lifo) {
          open.pop_back();
        } else {
          open.pop_front();
        }
      }
      if (!ok || !open.empty()) {
        ++problems;
        fprintf(stderr, "fastils check: vehicle %d pair order (%s) violated\n",
                v, lifo ? "LIFO" : "FIFO");
      }
    }
  }
  return pol_routes;
}

}  // namespace
