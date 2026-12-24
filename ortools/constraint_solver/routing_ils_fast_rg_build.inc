// Fragment of routing_ils.cc (textual include): [d25b] builds FastIlsData::rg
// and FastIlsData::eb (routing_ils_fast_rg_data.inc). Called by
// BuildFastIlsData right before FinalizeFastIlsData.
namespace {

bool FastIlsBuildRg(const RoutingModel& model, const FastIlsDimensions& dims,
                    FastIlsData* d) {
  FastIlsRg& r = d->rg;
  r = FastIlsRg();
  if (dims.rg.empty()) return true;
  if (!d->valid) return false;
  bool locked = false;
  for (const std::vector<int>& l : d->lock) locked |= !l.empty();
  for (const char c : d->closed) locked |= c != 0;
  if (d->rl.on || d->res.on || d->dk.on || d->tdt.on || d->dep.on || d->rt.on ||
      d->has_brk || d->has_pd || d->has_inc || !d->grp.empty() ||
      !d->dj.sa.empty() || d->pa.Any() || locked) {
    return FastIlsTdimFail(d, "range dimension (fuel) with reloads, resources, "
                              "docks, dependent transits, breaks, pairs, types, "
                              "groups or locks");
  }
  const int n = d->m + 1;
  const int nv = d->num_vehicles;
  const size_t nn = static_cast<size_t>(n) * n;
  const std::vector<int64_t> customers(d->local_to_index.begin() + 1,
                                       d->local_to_index.end());
  constexpr int64_t kTop = int64_t{1} << 58;  // values above never matter
  r.k = dims.rg.size();
  for (auto* x : {&r.lo, &r.hi, &r.s0, &r.s1}) {
    x->assign(static_cast<size_t>(r.k) * n, 0);
  }
  for (auto* x : {&r.slo, &r.shi, &r.ss0, &r.ss1, &r.elo, &r.ehi, &r.cap}) {
    x->assign(static_cast<size_t>(r.k) * nv, 0);
  }
  r.cls.assign(static_cast<size_t>(r.k) * nv, 0);
  r.must.assign(nv, 0);
  r.stn.assign(n, 0);
  r.m.resize(r.k);
  std::vector<int> group, rep, keys, cls;
  int64_t bytes = 0;
  for (int e = 0; e < r.k; ++e) {
    const RoutingDimension* dim = dims.rg[e];
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dim),
                              FastIlsTransitFn(dim), true, &group, &rep, &keys)) {
      return FastIlsTdimFail(d, "too many transit classes (range dimension)");
    }
    const int nc = FastIlsBuildMatrices(model, d->local_to_index, group, rep, keys,
                                        FastIlsTransitFn(dim), true, &r.m[e], &cls);
    bytes += static_cast<int64_t>(nc) * nn * sizeof(int64_t);
    if (bytes > kFastIlsMaxMatrixBytes / 2) {
      return FastIlsTdimFail(d, "range dimension matrices too large");
    }
    for (int a = 1; a < n; ++a) {
      const int64_t i = d->local_to_index[a];
      const size_t o = static_cast<size_t>(e) * n + a;
      r.lo[o] = std::max<int64_t>(0, dim->CumulVar(i)->Min());
      r.hi[o] = std::min(kTop, dim->CumulVar(i)->Max());
      r.s0[o] = dim->SlackVar(i)->Min();
      r.s1[o] = std::min(kTop, dim->SlackVar(i)->Max());
      // Stations: visits the search adds and removes by itself.
      if (d->penalty[a] >= 0 && !d->dj.IsMultiNode(a) && r.s1[o] > r.s0[o] &&
          r.s1[o] > 0) {
        r.stn[a] = 1;
      }
    }
    for (int v = 0; v < nv; ++v) {
      const size_t o = static_cast<size_t>(e) * nv + v;
      const int64_t s = model.Start(v), t = model.End(v);
      r.cls[o] = cls[v];
      r.cap[o] = std::min(kTop, dim->vehicle_capacities()[v]);
      r.slo[o] = std::max<int64_t>(0, dim->CumulVar(s)->Min());
      r.shi[o] = std::min(r.cap[o], dim->CumulVar(s)->Max());
      r.ss0[o] = dim->SlackVar(s)->Min();
      r.ss1[o] = std::min(kTop, dim->SlackVar(s)->Max());
      r.elo[o] = std::max<int64_t>(0, dim->CumulVar(t)->Min());
      r.ehi[o] = std::min(r.cap[o], dim->CumulVar(t)->Max());
      const int64_t se = r.m[e][nn * cls[v]];
      const int64_t lo = std::max(r.elo[o], r.slo[o] + r.ss0[o] + se);
      const int64_t hi = std::min(r.ehi[o], r.shi[o] + r.ss1[o] + se);
      if (lo > hi) r.must[v] = 1;
    }
  }
  for (int a = 1; a < n; ++a) r.any_stn |= r.stn[a] != 0;
  for (const char x : r.must) r.any_must |= x != 0;
  r.on = true;
  return true;
}

bool FastIlsBuildEb(const RoutingModel& model, const FastIlsDimensions& dims,
                    FastIlsData* d) {
  FastIlsEb& x = d->eb;
  x = FastIlsEb();
  if (!d->valid) return false;
  const int nv = d->num_vehicles;
  for (int k = 0; k < d->num_dims; ++k) {
    const RoutingDimension* dim = dims.capacity[k];
    std::vector<FastIlsEb::Bound> b(nv);
    bool any = false;
    for (int v = 0; v < nv; ++v) {
      const int64_t end = model.End(v);
      b[v].base = dim->GetUnaryTransitEvaluator(v)(model.Start(v));
      if (dim->HasCumulVarSoftUpperBound(end)) {
        b[v].ub = dim->GetCumulVarSoftUpperBound(end);
        b[v].cu = dim->GetCumulVarSoftUpperBoundCoefficient(end);
      }
      if (dim->HasCumulVarSoftLowerBound(end)) {
        b[v].lb = dim->GetCumulVarSoftLowerBound(end);
        b[v].cl = dim->GetCumulVarSoftLowerBoundCoefficient(end);
      }
      any |= b[v].cu > 0 || b[v].cl > 0;
    }
    if (!any) continue;
    x.dim.push_back(k);
    x.b.insert(x.b.end(), b.begin(), b.end());
  }
  x.on = !x.dim.empty();
  if (x.on && d->rl.on) {
    return FastIlsTdimFail(d, "soft bounds on route end loads with reloads");
  }
  return true;
}

}  // namespace
