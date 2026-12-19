// Fragment of routing_ils.cc (textual include), [c21]: FastIlsData::stn from
// the model (pickup-to-delivery limits, precedences inside a pair; checks in
// routing_ils_fast_pdlimit.inc / routing_ils_fast_prec.inc). Included after
// routing_ils_fast_prec.inc and routing_ils_fast_data.inc, before
// routing_ils_fast_build.inc (BuildFastIlsData calls FastIlsBuildStn after
// the time dimension block: windows d->open / d->close are set).
namespace {

// Precedences not inside one pair and not implied by the windows (accepted by
// FastIlsPrecDimOk): narrows the windows of first f and second s at a split
// m (FastIlsNarrowWindows): close f <= m - off, open s >= m. Chains see the
// windows narrowed so far. False (fast path invalid) if no split exists.
bool FastIlsNarrowPrec(const RoutingModel& model, const RoutingDimension* dim,
                       FastIlsData* d) {
  auto local = [&](int64_t index) {
    return index >= 0 && index < static_cast<int64_t>(d->index_to_local.size())
               ? d->index_to_local[index]
               : -1;
  };
  for (const auto& pr : dim->GetNodePrecedences()) {
    if (FastIlsPrecPair(model, pr.first_node, pr.second_node) >= 0 ||
        FastIlsPrecPair(model, pr.second_node, pr.first_node) >= 0) {
      continue;  // inside a pair: FastIlsStnData
    }
    const int f = local(pr.first_node);
    const int s = local(pr.second_node);
    if (f <= 0 || s <= 0) return false;
    const int64_t off = std::clamp(pr.offset, -kFastIlsStnInf, kFastIlsStnInf);
    if (d->close[f] + off <= d->open[s]) continue;  // implied
    if (!FastIlsNarrowWindows(d, f, s, off)) {
      return FastIlsWhy("node precedence that no schedule meets");
    }
    d->stn.narrow = true;
  }
  return true;
}

void FastIlsBuildStn(const RoutingModel& model, const RoutingDimension* dim,
                     FastIlsData* d) {
  FastIlsStnData& st = d->stn;
  st = FastIlsStnData();
  if (dim == nullptr || !d->has_tw) return;
  const bool lim = dim->HasPickupToDeliveryLimits();
  const auto& precs = dim->GetNodePrecedences();
  if (!precs.empty() && !FastIlsNarrowPrec(model, dim, d)) {
    d->valid = false;
    return;
  }
  if (!d->has_pd || (!lim && precs.empty())) return;
  const int n = d->m + 1;
  st.on.assign(n, 0);
  st.lo.assign(n, -kFastIlsStnInf);
  st.hi.assign(n, kFastIlsStnInf);
  auto local = [&](int64_t index) {
    return index >= 0 && index < static_cast<int64_t>(d->index_to_local.size())
               ? d->index_to_local[index]
               : -1;
  };
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  if (lim) {
    for (int k = 0; k < static_cast<int>(pairs.size()); ++k) {
      if (pairs[k].pickup_alternatives.size() != 1 ||
          pairs[k].delivery_alternatives.size() != 1) {
        continue;  // no finite limit there (FastIlsPdLimitDimOk)
      }
      const int64_t x = dim->GetPickupToDeliveryLimitForPair(k, 0, 0);
      if (x == std::numeric_limits<int64_t>::max()) continue;
      const int q = local(pairs[k].delivery_alternatives[0]);
      if (q <= 0) continue;
      st.hi[q] = std::min(st.hi[q], std::max(x, -kFastIlsStnInf + 1));
    }
  }
  for (const auto& pr : precs) {
    const bool fwd = FastIlsPrecPair(model, pr.first_node, pr.second_node) >= 0;
    if (!fwd && FastIlsPrecPair(model, pr.second_node, pr.first_node) < 0) {
      continue;  // not in a pair: FastIlsNarrowPrec
    }
    const int64_t off =
        std::clamp(pr.offset, -kFastIlsStnInf + 1, kFastIlsStnInf - 1);
    if (fwd) {  // pickup first: t(delivery) - t(pickup) >= offset
      const int q = local(pr.second_node);
      if (q > 0) st.lo[q] = std::max(st.lo[q], off);
    } else {  // delivery first: t(delivery) - t(pickup) <= -offset
      const int q = local(pr.first_node);
      if (q > 0) st.hi[q] = std::min(st.hi[q], -off);
    }
  }
  // Drop the bounds the windows imply; the others mark their pair.
  for (int q = 1; q < n; ++q) {
    if (d->pd_role[q] != 2) continue;
    const int p = d->sibling[q];
    if (p <= 0) continue;
    if (st.hi[q] >= d->close[q] - d->open[p]) st.hi[q] = kFastIlsStnInf;
    if (st.lo[q] <= d->open[q] - d->close[p]) st.lo[q] = -kFastIlsStnInf;
    if (st.hi[q] < kFastIlsStnInf || st.lo[q] > -kFastIlsStnInf) {
      st.on[p] = st.on[q] = 1;
      st.has = true;
    }
  }
  if (!st.has) {
    const bool narrow = st.narrow;
    st = FastIlsStnData();
    st.narrow = narrow;
  }
}

}  // namespace
