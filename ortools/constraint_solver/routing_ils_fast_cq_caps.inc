// Fragment of routing_ils.cc (textual include): [d25d] redundant capacity
// dimensions of FastIlsData::cq, for the O(1) route filters of the search (a
// full route is skipped before its gaps are looked at). Called after
// FastIlsBuildEb, which reads the capacity dimensions of the model.
// A visit a changes the cumul of dimension e by at least x2_e(a) and at most
// x3_e(a), so with the start cumul S of a route and its end cumul in [elo, ehi]
//   sum x2_f <= ehi_f - d0_f - S_f   and   sum -x3_e <= S_e + d1_e - elo_e.
// With the range of S, and both added when the starts of e and f are linked,
// these are capacities. Example, deliveries and pickups with linked starts:
// all the deliveries, and all the pickups, of a route fit in the vehicle.
// Necessary conditions only (CqCompute / CqChain stay the exact check), kept
// when no visit has a negative demand: they then hold for partial routes too.
namespace {

void FastIlsCqCaps(FastIlsData* d) {
  if (!d->valid || !d->cq.on) return;
  const FastIlsRg& r = d->rg;
  const FastIlsCq& q = d->cq;
  const int n = d->m + 1, nv = d->num_vehicles;
  std::vector<std::vector<int64_t>> dems, caps;
  // up / down: dimension bounded above / below at the route end, -1: none.
  const auto add = [&](int up, int down) {
    std::vector<int64_t> dem(n, 0), cap(nv, kFastIlsCqFar);
    int64_t sum = 0;
    for (int a = 1; a < n; ++a) {
      if (up >= 0) dem[a] += q.node[up][4 * a + 2];
      if (down >= 0) dem[a] -= q.node[down][4 * a + 3];
      if (dem[a] < 0) return;
      sum += dem[a];
    }
    bool useful = false;
    for (int v = 0; v < nv; ++v) {
      const int u = up * nv + v, w = down * nv + v;
      if (up >= 0 && down >= 0) {
        if (q.grp[u] != q.grp[w]) continue;  // not linked for this vehicle
        cap[v] = r.ehi[u] - q.d0[u] - q.off[u] + q.off[w] + q.d1[w] - r.elo[w];
      } else if (up >= 0) {
        cap[v] = r.ehi[u] - q.d0[u] - r.slo[u];
      } else {
        cap[v] = r.shi[w] + q.d1[w] - r.elo[w];
      }
      useful |= cap[v] < sum;
    }
    if (!useful) return;
    for (size_t k = 0; k < dems.size(); ++k) {
      if (dems[k] != dem) continue;
      for (int v = 0; v < nv; ++v) caps[k][v] = std::min(caps[k][v], cap[v]);
      return;
    }
    dems.push_back(dem);
    caps.push_back(cap);
  };
  for (int e = 0; e < q.k; ++e) {
    // One transit class only: the demands do not depend on the vehicle.
    if (q.node[e].size() != static_cast<size_t>(4) * n) continue;
    add(e, -1);
    add(-1, e);
    for (int f = 0; f < q.k && q.linked; ++f) {
      if (f != e && q.node[f].size() == q.node[e].size()) add(e, f);
    }
  }
  if (dems.empty()) return;
  // Appended after the dimensions of the model (FastIlsEb::dim points to them).
  const int k0 = d->num_dims, k1 = k0 + static_cast<int>(dems.size());
  const auto widen = [k0, k1](std::vector<int64_t>* x, int rows,
                              const std::vector<std::vector<int64_t>>& more) {
    std::vector<int64_t> y(static_cast<size_t>(rows) * k1, 0);
    for (int i = 0; i < rows; ++i) {
      for (int k = 0; k < k1; ++k) {
        y[static_cast<size_t>(i) * k1 + k] =
            k < k0 ? (*x)[static_cast<size_t>(i) * k0 + k] : more[k - k0][i];
      }
    }
    x->swap(y);
  };
  widen(&d->demand, n, dems);
  widen(&d->capacity, nv, caps);
  d->num_dims = k1;
}

}  // namespace
