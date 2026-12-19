// Fragment of routing_ils.cc (textual include, before
// routing_ils_fast_build.inc): [dot20] FastIlsBuildDisj fills
// FastIlsData::dj from the model; FastIlsCheckDisj is the self-check
// (ORT_ILS_FAST_CHECK) of the disjunctions of several indices and of the
// same-activity groups, from the model only.
namespace {

// Called by BuildFastIlsData after FastIlsSetLocks, before
// FinalizeFastIlsData. The members of multi disjunctions have penalty 0
// (FastIlsPenalty) or -1 (forced active); a same-activity group with a
// mandatory member is mandatory as a whole (no group kept).
void FastIlsBuildDisj(const RoutingModel& model, FastIlsData* d) {
  FastIlsDisj& x = d->dj;
  x = FastIlsDisj();
  if (!d->valid) return;
  x.first = {0};
  for (int k = 0; k < model.GetNumberOfDisjunctions(); ++k) {
    if (!FastIlsDisjMultiK(model, k)) continue;
    const RoutingModel::DisjunctionIndex dj(k);
    for (const int64_t i : model.GetDisjunctionNodeIndices(dj)) {
      const int c = d->index_to_local[i];
      if (c > 0) x.mem.push_back(c);  // else never active: counts 0
    }
    x.first.push_back(x.mem.size());
    x.card.push_back(model.GetDisjunctionMaxCardinality(dj));
    const int64_t pen = model.GetDisjunctionPenalty(dj);
    x.pen.push_back(pen < 0 ? -1 : pen);
    x.once.push_back(model.GetDisjunctionMaxCardinality(dj) == 1 ||
                     model.GetDisjunctionPenaltyCostBehavior(dj) ==
                         RoutingModel::PenaltyCostBehavior::PENALIZE_ONCE);
  }
  if (x.first.size() == 1) x.first.clear();
  x.Index(d->m);
  std::vector<int64_t> sibling;
  FastIlsPairsSupported(model, &sibling);
  for (int g = 0; g < model.GetSameActivityGroupsCount(); ++g) {
    const std::vector<int>& idx = model.GetSameActivityIndicesOfGroup(g);
    if (idx.size() < 2 || FastIlsSaIsPair(idx, sibling)) continue;
    bool mandatory = false;
    for (const int i : idx) {
      const int c = d->index_to_local[i];
      if (c <= 0) {  // e.g. locked out
        d->valid = FastIlsWhy("same-activity group with an index off the "
                              "fast path");
        return;
      }
      mandatory |= d->penalty[c] < 0;
    }
    if (mandatory) {
      for (const int i : idx) d->penalty[d->index_to_local[i]] = -1;
      continue;
    }
    if (x.sa.empty()) {
      x.sa.assign(d->m + 1, 0);
      x.sa_first = {0};
    }
    for (const int i : idx) {
      x.sa_mem.push_back(d->index_to_local[i]);
      x.sa[d->index_to_local[i]] = x.sa_first.size();
    }
    x.sa_first.push_back(x.sa_mem.size());
  }
  if (!x.Any()) return;
  if (!d->lock.empty()) {
    d->valid = FastIlsWhy("disjunctions of several indices or same-activity "
                          "groups with locks");
  } else if (!d->grp.empty()) {
    d->valid = FastIlsWhy("disjunctions of several indices or same-activity "
                          "groups with same-vehicle groups");
  }
  d->has_optional = true;
}

// Self-check: active members and cost of every multi disjunction (exact
// model semantics, see routing_ils_fast_disj_data.inc), same-activity groups
// all active or all inactive. Adds the cost to *cost, returns the problems.
int FastIlsCheckDisj(const RoutingModel& model, const std::vector<int>& visits,
                     int64_t* cost) {
  int problems = 0;
  for (int k = 0; k < model.GetNumberOfDisjunctions(); ++k) {
    if (!FastIlsDisjMultiK(model, k)) continue;
    const RoutingModel::DisjunctionIndex dj(k);
    int64_t n = 0;
    for (const int64_t i : model.GetDisjunctionNodeIndices(dj)) {
      n += visits[i] > 0;
    }
    const int64_t card = model.GetDisjunctionMaxCardinality(dj);
    const int64_t pen = model.GetDisjunctionPenalty(dj);
    if (n > card || (pen < 0 && n != card)) {
      ++problems;
      fprintf(stderr, "fastils check: disjunction %d has %lld active of %lld\n",
              k, static_cast<long long>(n), static_cast<long long>(card));
    }
    if (pen < 0 || n >= card) continue;
    const bool once = model.GetDisjunctionPenaltyCostBehavior(dj) ==
                      RoutingModel::PenaltyCostBehavior::PENALIZE_ONCE;
    *cost = CapAdd(*cost, once ? pen : CapProd(pen, card - n));
  }
  for (int g = 0; g < model.GetSameActivityGroupsCount(); ++g) {
    const std::vector<int>& idx = model.GetSameActivityIndicesOfGroup(g);
    int on = 0;
    for (const int i : idx) on += visits[i] > 0;
    if (on != 0 && on != static_cast<int>(idx.size())) {
      ++problems;
      fprintf(stderr, "fastils check: same-activity group %d half active\n",
              g);
    }
  }
  return problems;
}

}  // namespace
