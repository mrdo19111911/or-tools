// Fragment of routing_ils.cc (textual include): [dot13] same-vehicle groups
// of the model (VehicleVar(a) == VehicleVar(b) found by the model inspection,
// RoutingModel::GetSameVehicleIndicesOfIndex) into FastIlsData (grp,
// grp_first, grp_mem). Pairs {pickup, delivery} are left to the pair code.
// FastIlsLocksAndGroupsOk (routing_ils_fast_sub_model.inc) accepted them:
// active, not in a pair ([dot17] optional or not).
namespace {

void FastIlsBuildGroups(const RoutingModel& model, FastIlsData* d) {
  d->grp.clear();
  d->grp_first.clear();
  d->grp_mem.clear();
  std::vector<int> grp(d->m + 1, 0);
  std::vector<int> first = {0}, mem;
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i) || d->index_to_local[i] <= 0) continue;
    const int c = d->index_to_local[i];
    if (grp[c] != 0) continue;
    const auto& same = model.GetSameVehicleIndicesOfIndex(i);
    if (same.size() <= 1 || model.IsPickup(i) || model.IsDelivery(i)) continue;
    const int g = first.size();  // 1 + group id
    for (const int j : same) {
      const int cj = j >= 0 && j < static_cast<int>(d->index_to_local.size())
                         ? d->index_to_local[j] : -1;
      if (cj <= 0 || grp[cj] != 0) {
        d->valid = false;  // checked by FastIlsLocksAndGroupsOk
        return;
      }
      grp[cj] = g;
      mem.push_back(cj);
    }
    first.push_back(mem.size());
    // [dot17] A group with a mandatory member is never left out.
    bool mandatory = false;
    for (int k = first[g - 1]; k < first[g]; ++k) {
      mandatory |= d->penalty[mem[k]] < 0;
    }
    for (int k = first[g - 1]; k < first[g] && mandatory; ++k) {
      d->penalty[mem[k]] = -1;
    }
  }
  if (mem.empty()) return;
  d->grp = std::move(grp);
  d->grp_first = std::move(first);
  d->grp_mem = std::move(mem);
}

// [dot14] Locked visits of `lk` into the data (local ids, after the customers).
void FastIlsSetLocks(const FastIlsLocks& lk, FastIlsData* d) {
  if (!lk.any) return;
  d->lock.assign(d->num_vehicles, {});
  d->closed.assign(d->num_vehicles, 0);
  for (int v = 0; v < d->num_vehicles; ++v) {
    for (const int64_t i : lk.chain[v]) {
      const int c = d->index_to_local[i];
      if (c <= 0) {
        d->valid = false;
        return;
      }
      d->lock[v].push_back(c);
    }
    d->closed[v] = lk.closed[v];
  }
  // [dot17] Locked pickup p, free delivery q: no longer a pair but a
  // same-vehicle group {p, q}, q mandatory (behind the locked visits, so
  // after p); the running load is checked once the route is complete
  // (has_half, Recreate).
  if (lk.half.empty()) return;
  if (d->grp.empty()) {
    d->grp.assign(d->m + 1, 0);
    d->grp_first = {0};
  }
  for (const int64_t iq : lk.half) {
    const int q = d->index_to_local[iq];
    const int p = q > 0 && d->has_pd ? d->sibling[q] : 0;
    if (p <= 0 || d->grp[p] != 0 || d->grp[q] != 0) {
      d->valid = false;
      return;
    }
    d->sibling[p] = d->sibling[q] = 0;
    d->pd_role[p] = d->pd_role[q] = 0;
    d->penalty[p] = d->penalty[q] = -1;
    d->grp[p] = d->grp[q] = d->grp_first.size();
    d->grp_mem.push_back(p);
    d->grp_mem.push_back(q);
    d->grp_first.push_back(d->grp_mem.size());
  }
  d->has_half = true;
}

}  // namespace
