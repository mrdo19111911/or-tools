// Fragment of routing_ils.cc (textual include): [dot13] same-vehicle groups
// of the model (VehicleVar(a) == VehicleVar(b) found by the model inspection,
// RoutingModel::GetSameVehicleIndicesOfIndex) into FastIlsData (grp,
// grp_first, grp_mem). Pairs {pickup, delivery} are left to the pair code.
// FastIlsLocksAndGroupsOk (routing_ils_fast_sub_model.inc) accepted them:
// mandatory, active, not in a pair.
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
}

}  // namespace
