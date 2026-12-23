// Fragment of routing_ils.cc (textual include): [d24a] builds FastIlsData::td
// (routing_ils_fast_tdim_data.inc) from FastIlsDimensions::xlen / time2
// (routing_ils_fast_tdim_model.inc). Called by BuildFastIlsData right before
// FinalizeFastIlsData (vehicle classes then split on td.SameVeh).
namespace {

bool FastIlsTdimFail(FastIlsData* d, const char* why) {
  FastIlsWhy(why);
  d->valid = false;
  return false;
}

// Transposes the (m+1)x(m+1) matrices of `a` (back to back) into *t.
void FastIlsTdimTranspose(const std::vector<int64_t>& a, int n,
                          std::vector<int64_t>* t) {
  const size_t nn = static_cast<size_t>(n) * n;
  t->assign(a.size(), 0);
  for (size_t o = 0; o < a.size(); o += nn) {
    for (int x = 0; x < n; ++x) {
      for (int y = 0; y < n; ++y) {
        (*t)[o + static_cast<size_t>(y) * n + x] = a[o + static_cast<size_t>(x) * n + y];
      }
    }
  }
}

// Upper bound on any route length under the matrices of `a` (each node is
// left at most once), capped far from overflows.
int64_t FastIlsTdimBound(const std::vector<int64_t>& a, int n, int c) {
  const size_t nn = static_cast<size_t>(n) * n;
  const int64_t* mm = a.data() + nn * c;
  int64_t bound = 0;
  for (int x = 0; x < n; ++x) {
    int64_t mx = 0;
    for (int y = 0; y < n; ++y) mx = std::max(mx, mm[static_cast<size_t>(x) * n + y]);
    bound = CapAdd(bound, mx);
  }
  return std::min<int64_t>(bound, int64_t{1} << 60);
}

bool FastIlsBuildTdim(const RoutingModel& model, const FastIlsDimensions& dims,
                      FastIlsData* d) {
  FastIlsTdim& t = d->td;
  t = FastIlsTdim();
  if (dims.xlen.empty() && dims.time2 == nullptr) return true;
  if (!d->valid) return false;
  if (d->rl.on || d->res.on || d->dk.on) {
    return FastIlsTdimFail(d, "extra length / second time dimension with "
                              "reloads, resources or dock limits");
  }
  const int n = d->m + 1;
  const int nv = d->num_vehicles;
  const size_t nn = static_cast<size_t>(n) * n;
  const std::vector<int64_t> customers(d->local_to_index.begin() + 1,
                                       d->local_to_index.end());
  std::vector<int> group, rep, keys, cls;
  std::vector<int64_t> mat;
  int64_t bytes = 0;
  std::vector<std::vector<int>> xcls;
  std::vector<std::vector<int64_t>> xlim;
  for (const RoutingDimension* dim : dims.xlen) {
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dim),
                              FastIlsTransitFn(dim), false, &group, &rep, &keys)) {
      return FastIlsTdimFail(d, "too many transit classes (extra length)");
    }
    const int nc = FastIlsBuildMatrices(model, d->local_to_index, group, rep, keys,
                                        FastIlsTransitFn(dim), false, &mat, &cls);
    bytes += 2 * static_cast<int64_t>(nc) * nn * sizeof(int64_t);
    if (bytes > kFastIlsMaxMatrixBytes / 2) {
      return FastIlsTdimFail(d, "extra length matrices too large");
    }
    std::vector<int64_t> lim(nv, kFastIlsInfinity);
    bool binds = false;
    for (int v = 0; v < nv; ++v) {
      int64_t l = dim->vehicle_capacities()[v];
      l = std::min(l, dim->CumulVar(model.End(v))->Max());
      l = std::min(l, dim->GetSpanUpperBoundForVehicle(v));
      // The empty route (start -> end) must fit as well.
      if (dim->GetTransitValue(model.Start(v), model.End(v), v) > l) {
        return FastIlsTdimFail(d, "extra length: empty route above its limit");
      }
      if (l < FastIlsTdimBound(mat, n, cls[v])) {
        lim[v] = l;
        binds = true;
      }
    }
    if (!binds) continue;  // never reached
    t.m.push_back(mat);
    t.mt.emplace_back();
    FastIlsTdimTranspose(t.m.back(), n, &t.mt.back());
    xcls.push_back(cls);
    xlim.push_back(lim);
  }
  t.k = t.m.size();
  t.cls.assign(static_cast<size_t>(nv) * t.k, 0);
  t.lim.assign(static_cast<size_t>(nv) * t.k, kFastIlsInfinity);
  for (int v = 0; v < nv; ++v) {
    for (int e = 0; e < t.k; ++e) {
      t.cls[v * t.k + e] = xcls[e][v];
      t.lim[v * t.k + e] = xlim[e][v];
    }
  }
  if (const RoutingDimension* dim = dims.time2) {
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dim),
                              FastIlsTransitFn(dim), true, &group, &rep, &keys)) {
      return FastIlsTdimFail(d, "too many transit classes (second time)");
    }
    const int nc = FastIlsBuildMatrices(model, d->local_to_index, group, rep, keys,
                                        FastIlsTransitFn(dim), true, &t.tm, &t.tcls);
    bytes += 2 * static_cast<int64_t>(nc) * nn * sizeof(int64_t);
    if (bytes > kFastIlsMaxMatrixBytes / 2) {
      return FastIlsTdimFail(d, "second time matrices too large");
    }
    FastIlsTdimTranspose(t.tm, n, &t.tmt);
    t.open.assign(n, 0);
    t.close.assign(n, kFastIlsInfinity);
    for (int a = 1; a < n; ++a) {
      const IntVar* cumul = dim->CumulVar(d->local_to_index[a]);
      t.open[a] = cumul->Min();
      t.close[a] = std::min(cumul->Max(), kFastIlsInfinity);
    }
    t.ts.assign(nv, 0);
    t.te.assign(nv, 0);
    for (int v = 0; v < nv; ++v) {
      const int64_t cap = dim->vehicle_capacities()[v];
      t.ts[v] = std::max<int64_t>(0, dim->CumulVar(model.Start(v))->Min());
      t.te[v] = std::min(cap, dim->CumulVar(model.End(v))->Max());
    }
    t.t2 = true;
  }
  return true;
}

}  // namespace
