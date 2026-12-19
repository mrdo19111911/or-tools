// Fragment of routing_ils.cc (textual include, before
// routing_ils_fast_build.inc): [dot20 pdalt] FastIlsBuildPa fills
// FastIlsData::pa from the model; FastIlsCheckPa is the self-check
// (ORT_ILS_FAST_CHECK) of the pairs with alternatives, from the model only.
namespace {

// Called by BuildFastIlsData after FastIlsBuildDisj, before
// FinalizeFastIlsData (pairs already marked has_pd with their first
// alternatives). Every alternative gets pd_role 1 / 2 and the penalty of its
// side (-1 for all if one side is mandatory); the default choice of each
// request is its cheapest arc pickup -> delivery (as a fixed choice would
// take it, the search changes it, see routing_ils_fast_pdalt.inc).
void FastIlsBuildPa(const RoutingModel& model, FastIlsData* d) {
  FastIlsPdAlt& x = d->pa;
  x = FastIlsPdAlt();
  if (!d->valid) return;
  std::vector<int> ps, ds;
  for (const auto& pair : model.GetPickupAndDeliveryPairs()) {
    if (pair.pickup_alternatives.size() == 1 &&
        pair.delivery_alternatives.size() == 1) {
      continue;
    }
    ps.clear();
    ds.clear();
    for (int side = 0; side < 2; ++side) {
      for (const int64_t i : side == 0 ? pair.pickup_alternatives
                                       : pair.delivery_alternatives) {
        const int c = d->index_to_local[i];
        if (c <= 0) {
          d->valid = FastIlsWhy("pickup or delivery alternative off the "
                                "fast path");
          return;
        }
        (side == 0 ? ps : ds).push_back(c);
      }
    }
    x.Add(ps, ds, d->m);
  }
  if (!x.Any()) return;
  if (!d->lock.empty()) {
    d->valid = FastIlsWhy("pickup and delivery alternatives with locks");
    return;
  }
  if (!d->has_pd || d->sibling.size() < static_cast<size_t>(d->m + 1)) {
    d->valid = false;
    return;
  }
  FastIlsPaFinish(d);
}

// Self-check: every pair with alternatives has one active pickup and one
// active delivery on one route, pickup first, or none; a side without an
// active index costs its disjunction penalty (mandatory: a problem). Adds the
// cost to *cost, returns the problems.
int FastIlsCheckPa(const RoutingModel& model, const FastIlsResult& result,
                   const std::vector<int>& visits, int64_t* cost) {
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  const auto& pdd = model.GetPickupAndDeliveryDisjunctions();
  std::vector<int> route_of, pos;
  int problems = 0;
  for (size_t k = 0; k < pairs.size() && k < pdd.size(); ++k) {
    const auto& pair = pairs[k];
    if (pair.pickup_alternatives.size() == 1 &&
        pair.delivery_alternatives.size() == 1) {
      continue;
    }
    if (route_of.empty()) {
      route_of.assign(model.Size(), -1);
      pos.assign(model.Size(), -1);
      for (int v = 0; v < static_cast<int>(result.routes.size()); ++v) {
        const auto& r = result.routes[v];
        for (int i = 0; i < static_cast<int>(r.size()); ++i) {
          route_of[r[i]] = v;
          pos[r[i]] = i;
        }
      }
    }
    int64_t on[2] = {0, 0}, at[2] = {-1, -1};
    for (int side = 0; side < 2; ++side) {
      for (const int64_t i : side == 0 ? pair.pickup_alternatives
                                       : pair.delivery_alternatives) {
        if (visits[i] > 0) {
          ++on[side];
          at[side] = i;
        }
      }
      const int64_t pen =
          model.GetDisjunctionPenalty(side == 0 ? pdd[k].first : pdd[k].second);
      if (on[side] > 0) continue;
      if (pen < 0) {
        ++problems;
        fprintf(stderr, "fastils check: pair set %d side %d not served\n",
                static_cast<int>(k), side);
      } else {
        *cost = CapAdd(*cost, pen);
      }
    }
    if (on[0] > 1 || on[1] > 1 || on[0] != on[1]) {
      ++problems;
      fprintf(stderr, "fastils check: pair set %d has %lld pickups %lld "
              "deliveries\n", static_cast<int>(k),
              static_cast<long long>(on[0]), static_cast<long long>(on[1]));
    } else if (on[0] == 1 && (route_of[at[0]] != route_of[at[1]] ||
                              pos[at[0]] > pos[at[1]])) {
      ++problems;
      fprintf(stderr, "fastils check: pair set %d route / order\n",
              static_cast<int>(k));
    }
  }
  return problems;
}

}  // namespace
