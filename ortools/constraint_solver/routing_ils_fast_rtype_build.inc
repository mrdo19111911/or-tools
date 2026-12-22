// Fragment of routing_ils.cc (textual include): [d23a] FastIlsBuildRt, the
// visit types of the local nodes (FastIlsRtData, when FastIlsTypeMasks
// refused the model and FastIlsRtAccept took it; FastIlsRtMasks), and
// FastIlsRtCombos, the features not combined with it yet (called once the
// data is complete).
namespace {

void FastIlsBuildRt(const RoutingModel& model, FastIlsData* d) {
  FastIlsRtData& r = d->rt;
  FastIlsRtTables(model, &r);
  const int n = d->m + 1;
  r.type.assign(n, -1);
  r.pol.assign(n, kRtAdded);
  for (int a = 1; a < n; ++a) {
    const int64_t ia = d->local_to_index[a];
    const int t = model.GetVisitType(ia);
    if (t < 0 || t >= r.nt) continue;
    r.type[a] = t;
    r.pol[a] = static_cast<uint8_t>(model.GetVisitTypePolicy(ia));
  }
  r.on = true;
}

// FastIlsTypeMasks, or else (FastIlsApplicable took the model with
// FastIlsRtAccept) the tables of d->rt and no mask: true.
bool FastIlsRtMasks(const RoutingModel& model,
                    const std::vector<int64_t>& sibling,
                    std::vector<uint64_t>* bit, std::vector<uint64_t>* bad,
                    const char** why, FastIlsData* d) {
  if (FastIlsTypeMasks(model, sibling, bit, bad, why)) return true;
  FastIlsBuildRt(model, d);
  bit->assign(model.Size(), 0);
  bad->assign(model.Size(), 0);
  return true;
}

// Refuses (d->valid = false, reason with ORT_ILS_FAST_WHY) the features not
// combined with the visit types yet, and a mandatory visit whose type is
// hard incompatible with itself (no route can serve it).
void FastIlsRtCombos(FastIlsData* d) {
  const FastIlsRtData& r = d->rt;
  if (!r.on || !d->valid) return;
  const char* why = nullptr;
  if (d->res.on) why = "visit types with resource groups";
  if (d->rl.on) why = "visit types with reloads";
  if (!d->grp.empty()) why = "visit types with same-vehicle groups";
  if (d->pa.Any()) why = "visit types with pickup and delivery alternatives";
  if (!d->lock.empty()) why = "visit types with locks";
  if (d->dj.Any()) why = "visit types with multi-visit disjunctions";
  for (int a = 1; a <= d->m && why == nullptr; ++a) {
    const int t = r.type[a];
    if (t >= 0 && r.pol[a] != kRtRemoved && r.self_hard[t] &&
        d->penalty[a] < 0) {
      why = "mandatory visit of a type hard incompatible with itself";
    }
  }
  if (why != nullptr) {
    FastIlsWhy(why);
    d->valid = false;
  }
}

}  // namespace
