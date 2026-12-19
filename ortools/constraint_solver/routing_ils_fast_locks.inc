// Fragment of routing_ils.cc (textual include): [dot14] locks of the model
// (RoutingModel::ApplyLocks / ApplyLocksToAllVehicles), read from its
// pre-assignment into FastIlsData::lock / closed (search side:
// routing_ils_fast_lock_search.inc).
//
// Semantics (routing.cc): both fill PreAssignment() with fixed NextVar
// values, restored by the CP search before its first solution.
// - ApplyLocks(locks) (one vehicle): Next(locks[k]) = locks[k + 1] for the
//   consecutive active indices; the last one stays free. With locks[0] =
//   Start(0) this locks the first visits of the route.
// - ApplyLocksToAllVehicles(locks, close_routes): Next(Start(v)) =
//   locks[v][0], Next(locks[v][k]) = locks[v][k + 1]; with close_routes the
//   last one goes to End(v), the vehicles past locks.size() stay empty and
//   every other index is made inactive (Next(i) = i).
// The fast path keeps: the chain of locked visits hanging from each vehicle
// start as the fixed head of its route (never removed, nothing inserted
// before or inside it, the route never changes vehicle), closed routes as
// they are (nothing inserted), Next(i) = i as a forced-inactive index
// (penalty paid; mandatory: rejected). Rejected ("fastils: locks: ..."):
// any other pre-assignment, a locked chain not hanging from a vehicle start
// or ending at another vehicle's end, a pickup & delivery pair partly
// locked (but [dot17] a locked pickup with a free delivery on an open route
// without order policy) or locked apart. [dot17] Same-vehicle groups: the locked members
// on one vehicle (the free ones follow: GroupRoute), not partly on a closed
// route; a member locked out makes the whole group out (free optional
// members marked out too; else rejected).
namespace {

struct FastIlsLocks {
  std::vector<std::vector<int64_t>> chain;  // per vehicle, model indices
  std::vector<char> closed;                 // per vehicle
  std::vector<char> out;                    // per index: Next(i) == i
  std::vector<int64_t> half;  // [dot17] free deliveries of locked pickups
  bool any = false;
};

bool FastIlsReadLocks(const RoutingModel& model, FastIlsLocks* lk,
                      const char** why) {
  const int64_t size = model.Size();
  const int nv = model.vehicles();
  lk->chain.assign(nv, {});
  lk->closed.assign(nv, 0);
  lk->out.assign(size, 0);
  lk->half.clear();
  lk->any = false;
  const Assignment* pre = model.PreAssignment();
  if (pre == nullptr) return true;
  if (!pre->IntervalVarContainer().Empty() ||
      !pre->SequenceVarContainer().Empty()) {
    *why = "locks: interval or sequence pre-assignment unsupported";
    return false;
  }
  std::vector<int64_t> nxt(size, -1);
  std::unordered_map<const IntVar*, int64_t> next_of;
  int count = 0;
  for (const IntVarElement& e : pre->IntVarContainer().elements()) {
    const IntVar* var = e.Var();
    if (!e.Activated() || (e.Min() <= var->Min() && e.Max() >= var->Max())) {
      continue;  // no restriction (e.g. the last index of ApplyLocks)
    }
    if (next_of.empty()) {
      for (int64_t i = 0; i < size; ++i) next_of[model.NextVar(i)] = i;
    }
    const auto it = next_of.find(var);
    if (it == next_of.end() || e.Min() != e.Max()) {
      *why = "locks: pre-assignment other than fixed next values unsupported";
      return false;
    }
    nxt[it->second] = e.Min();
    ++count;
  }
  if (count == 0) return true;
  lk->any = true;
  std::vector<char> seen(size, 0);
  int used = 0;  // locked arcs met from the starts
  for (int v = 0; v < nv; ++v) {
    int64_t i = model.Start(v);
    while (nxt[i] >= 0) {
      ++used;
      const int64_t j = nxt[i];
      if (model.IsEnd(j)) {
        if (j != model.End(v)) {
          *why = "locks: route locked to the end of another vehicle";
          return false;
        }
        lk->closed[v] = 1;
        break;
      }
      if (j < 0 || j >= size || j == i || model.IsStart(j) || seen[j]) {
        *why = "locks: invalid locked chain";
        return false;
      }
      seen[j] = 1;
      if (FastIlsInactive(model, j) || !FastIlsVehicleAllowed(model, v, j)) {
        *why = "locks: locked index inactive or not allowed on its vehicle";
        return false;
      }
      lk->chain[v].push_back(j);
      i = j;
    }
  }
  for (int64_t i = 0; i < size; ++i) {
    if (nxt[i] != i) continue;
    ++used;
    if (model.IsStart(i) || seen[i] ||
        (!FastIlsInactive(model, i) && FastIlsPenalty(model, i) < 0)) {
      *why = "locks: a mandatory index is locked inactive";
      return false;
    }
    lk->out[i] = 1;
  }
  if (used != count) {
    *why = "locks: locked chain not attached to a vehicle start";
    return false;
  }
  // Pairs: both visits locked on one route (pickup first), or both out, or
  // none locked.
  std::vector<int> veh(size, -1), pos(size, -1);
  for (int v = 0; v < nv; ++v) {
    for (int k = 0; k < static_cast<int>(lk->chain[v].size()); ++k) {
      veh[lk->chain[v][k]] = v;
      pos[lk->chain[v][k]] = k;
    }
  }
  auto locked = [&](int64_t i) { return veh[i] >= 0 || lk->out[i]; };
  for (const auto& pair : model.GetPickupAndDeliveryPairs()) {
    const int64_t p = pair.pickup_alternatives[0];
    const int64_t q = pair.delivery_alternatives[0];
    // [dot17] Locked pickup, free delivery (no order policy, open route):
    // the delivery is a mandatory visit of that route (FastIlsSetLocks).
    if (veh[p] >= 0 && !locked(q) && !lk->closed[veh[p]] &&
        model.GetPickupAndDeliveryPolicyOfVehicle(veh[p]) ==
            RoutingModel::PICKUP_AND_DELIVERY_NO_ORDER) {
      lk->half.push_back(q);
      continue;
    }
    if (locked(p) != locked(q) || (veh[p] >= 0) != (veh[q] >= 0)) {
      *why = "locks: pickup and delivery pair partly locked";
      return false;
    }
    if (veh[p] >= 0 && (veh[p] != veh[q] || pos[p] > pos[q])) {
      *why = "locks: pickup and delivery pair locked apart";
      return false;
    }
  }
  for (int64_t i = 0; i < size; ++i) {
    if (model.IsStart(i) || !locked(i)) continue;
    const auto& same = model.GetSameVehicleIndicesOfIndex(i);
    if (same.size() <= 1 ||
        (same.size() == 2 && (model.IsPickup(i) || model.IsDelivery(i)))) {
      continue;  // no group, or the pair itself
    }
    for (const int j : same) {
      if (j < 0 || j >= size || model.IsStart(j)) {
        *why = "locks: invalid same-vehicle group";
      } else if (lk->out[i] ? veh[j] >= 0 : lk->out[j] != 0) {
        *why = "locks: same-vehicle group locked both in and out";
      } else if (lk->out[i]) {
        if (!FastIlsInactive(model, j) && FastIlsPenalty(model, j) < 0) {
          *why = "locks: a mandatory index is locked inactive";
        }
        lk->out[j] = 1;  // the whole group is out
      } else if (veh[j] >= 0 && veh[j] != veh[i]) {
        *why = "locks: same-vehicle group locked on several vehicles";
      } else if (veh[j] < 0 && lk->closed[veh[i]]) {
        *why = "locks: same-vehicle group partly locked on a closed route";
      }
      if (*why != nullptr) return false;
    }
  }
  return true;
}

// FastIlsSetLocks (routing_ils_fast_group.inc) puts them into FastIlsData.

// FastIlsIsApplicable part (reason printed with ORT_ILS_FAST_WHY).
bool FastIlsLocksOk(const RoutingModel& model) {
  FastIlsLocks lk;
  const char* why = nullptr;
  if (FastIlsReadLocks(model, &lk, &why)) return true;
  return FastIlsWhy(why);
}

// [dot20] FastIlsIsApplicable: multi disjunctions, same-activity groups and
// pairs with alternatives are not combined with locks / same-vehicle groups
// (FastIlsBuildDisj, FastIlsBuildPa refuse them too; refusing here lets the
// CP-based ILS run instead of returning the first solution).
bool FastIlsDisjLocksOk(const RoutingModel& model,
                        const std::vector<int64_t>& sibling) {
  bool dj = false, pa = false;
  for (int k = 0; k < model.GetNumberOfDisjunctions() && !dj; ++k) {
    dj = FastIlsDisjMultiK(model, k);
  }
  for (int g = 0; g < model.GetSameActivityGroupsCount() && !dj; ++g) {
    const std::vector<int>& idx = model.GetSameActivityIndicesOfGroup(g);
    dj = idx.size() >= 2 && !FastIlsSaIsPair(idx, sibling);
  }
  for (const auto& pair : model.GetPickupAndDeliveryPairs()) {
    pa |= pair.pickup_alternatives.size() > 1 ||
          pair.delivery_alternatives.size() > 1;
  }
  if (!dj && !pa) return true;
  FastIlsLocks lk;
  const char* why = nullptr;
  if (FastIlsReadLocks(model, &lk, &why) && lk.any) {
    return FastIlsWhy(dj ? "disjunctions of several indices or same-activity "
                           "groups with locks"
                         : "pickup and delivery alternatives with locks");
  }
  if (!dj) return true;
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i) || model.IsPickup(i) || model.IsDelivery(i)) continue;
    if (model.GetSameVehicleIndicesOfIndex(i).size() > 1) {
      return FastIlsWhy("disjunctions of several indices or same-activity "
                        "groups with same-vehicle groups");
    }
  }
  return true;
}

}  // namespace
