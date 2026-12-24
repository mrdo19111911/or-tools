// Fragment of routing_ils.cc (textual include, before
// routing_ils_fast_arcs.inc): [dot20] which disjunctions and same-activity
// groups the fast path takes (data: routing_ils_fast_disj_data.inc; build and
// self-check: routing_ils_fast_disj_build.inc; search:
// routing_ils_fast_disj.inc, routing_ils_fast_sameact.inc).
namespace {

// Same bound as kFastIlsMaxPenalty (routing_ils_fast_arcs.inc).
constexpr int64_t kFastIlsDisjMaxPenalty = int64_t{1} << 42;
constexpr int64_t kFastIlsDisjMaxCard = int64_t{1} << 16;

// [dot20 pdalt] True if disjunction k (several indices, max cardinality 1)
// is the pickup or delivery side of a pair with alternatives
// (AddPickupAndDeliverySets): handled by routing_ils_fast_pdalt*.inc (and
// refused by FastIlsPairsSupported without them), not as a multi one.
bool FastIlsDisjPdAltK(const RoutingModel& model, int k) {
  const RoutingModel::DisjunctionIndex dj(k);
  const auto& nodes = model.GetDisjunctionNodeIndices(dj);
  if (nodes.size() < 2 || model.GetDisjunctionMaxCardinality(dj) != 1) {
    return false;
  }
  const int64_t i = nodes[0];
  if (i < 0 || i >= model.Size()) return false;
  const auto pp = model.GetPickupPosition(i);
  const auto dp = model.GetDeliveryPosition(i);
  if (!pp.has_value() && !dp.has_value()) return false;
  const int pair = pp.has_value() ? pp->pd_pair_index : dp->pd_pair_index;
  const auto& pdd = model.GetPickupAndDeliveryDisjunctions();
  if (pair < 0 || pair >= static_cast<int>(pdd.size())) return false;
  return (pp.has_value() ? pdd[pair].first : pdd[pair].second) == dj;
}

// True if disjunction k is not a plain optional visit: several indices, a
// max cardinality other than 1, or its index is in another disjunction too.
bool FastIlsDisjMultiK(const RoutingModel& model, int k) {
  const RoutingModel::DisjunctionIndex dj(k);
  const auto& nodes = model.GetDisjunctionNodeIndices(dj);
  if (FastIlsDisjPdAltK(model, k)) return false;  // [dot20 pdalt]
  if (FastIlsPdjIs(model, k)) return false;  // [d25e] {pickup, delivery}
  if (nodes.size() != 1 || model.GetDisjunctionMaxCardinality(dj) != 1) {
    return true;
  }
  return model.GetDisjunctionIndices(nodes[0]).size() > 1 &&
         !FastIlsSingleDisjs(model, nodes[0]);  // [d25b]
}

// True if index i is in a disjunction of FastIlsDisjMultiK (O(1)).
bool FastIlsDisjMultiIndex(const RoutingModel& model, int64_t i) {
  const auto& ds = model.GetDisjunctionIndices(i);
  if (ds.empty()) return false;
  if (FastIlsPdjNode(model, i)) return false;  // [d25e]
  if (ds.size() > 1) return !FastIlsSingleDisjs(model, i);  // [d25b]
  if (FastIlsDisjPdAltK(model, ds[0].value())) return false;  // [dot20 pdalt]
  return model.GetDisjunctionNodeIndices(ds[0]).size() != 1 ||
         model.GetDisjunctionMaxCardinality(ds[0]) != 1;
}

// True if the same-activity group of indices idx is exactly a pickup and
// delivery pair (always served or left out whole by the fast path).
bool FastIlsSaIsPair(const std::vector<int>& idx,
                     const std::vector<int64_t>& sibling) {
  return idx.size() == 2 && sibling[idx[0]] == idx[1];
}

// FastIlsIsApplicable check of the disjunctions, same-activity and ordered
// activity groups (sibling: see FastIlsPairsSupported). Disjunctions of
// several indices, with any max cardinality, an index in several of them:
// taken. Refused (`fastils: ...`): ordered activity groups, a penalty above
// 2^42, a max cardinality < 1 or above 2^16, a pickup/delivery index in a
// multi disjunction or in a same-activity group (other than its own pair),
// a same-activity group with a vehicle start/end, a forced-inactive index or
// an index of a multi disjunction. With locks or same-vehicle groups:
// refused by FastIlsBuildDisj.
bool FastIlsDisjOk(const RoutingModel& model,
                   const std::vector<int64_t>& sibling) {
  if (!model.GetOrderedActivityGroups().empty()) {
    return FastIlsWhy("ordered activity groups");
  }
  for (int k = 0; k < model.GetNumberOfDisjunctions(); ++k) {
    const RoutingModel::DisjunctionIndex dj(k);
    if (model.GetDisjunctionPenalty(dj) > kFastIlsDisjMaxPenalty) {
      return FastIlsWhy("disjunction penalty too large");
    }
    const int64_t card = model.GetDisjunctionMaxCardinality(dj);
    if (card < 1 || card > kFastIlsDisjMaxCard) {
      return FastIlsWhy("disjunction max cardinality < 1 or too large");
    }
    if (!FastIlsDisjMultiK(model, k)) continue;
    for (const int64_t i : model.GetDisjunctionNodeIndices(dj)) {
      if (model.IsStart(i) || model.IsEnd(i)) {
        return FastIlsWhy("disjunction with a vehicle start or end");
      }
      if (sibling[i] >= 0) {
        return FastIlsWhy(FastIlsPdjWhy(model, dj));  // [d25e]
      }
    }
  }
  for (int g = 0; g < model.GetSameActivityGroupsCount(); ++g) {
    const std::vector<int>& idx = model.GetSameActivityIndicesOfGroup(g);
    if (idx.size() < 2 || FastIlsSaIsPair(idx, sibling)) continue;
    for (const int i : idx) {
      if (model.IsStart(i) || model.IsEnd(i)) {
        return FastIlsWhy("same-activity group with a vehicle start or end");
      }
      if (sibling[i] >= 0) {
        return FastIlsWhy("same-activity group with pickup or delivery");
      }
      if (model.ActiveVar(i)->Max() == 0) {
        return FastIlsWhy("same-activity group with an inactive index");
      }
      if (FastIlsDisjMultiIndex(model, i)) {
        return FastIlsWhy("same-activity group with a disjunction of "
                          "several indices");
      }
    }
  }
  return true;
}

}  // namespace
