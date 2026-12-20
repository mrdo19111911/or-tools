// Fragment of routing_ils.cc (textual include): [d22c] FastIlsBuildReload,
// called by BuildFastIlsData before FinalizeFastIlsData (matrices, windows,
// penalties and allowed vehicles are set). FastIlsIsApplicable accepted the
// model (FastIlsReloadOk): the reload nodes empty every reset capacity
// dimension and are optional with a zero penalty.
namespace {

// True if local nodes a and b are interchangeable copies: same arcs in every
// matrix, same per-node data, same allowed vehicles.
bool FastIlsReloadSame(const FastIlsData& d, int a, int b) {
  const int n = d.m + 1;
  const size_t nn = static_cast<size_t>(n) * n;
  auto same_mat = [&](const std::vector<int64_t>& m) {
    if (m.size() < nn) return true;
    for (size_t o = 0; o + nn <= m.size(); o += nn) {
      const int64_t* x = m.data() + o;
      if (x[a * n + b] != x[b * n + a]) return false;
      for (int y = 0; y < n; ++y) {
        if (y == a || y == b) continue;
        if (x[a * n + y] != x[b * n + y] || x[y * n + a] != x[y * n + b]) {
          return false;
        }
      }
    }
    return true;
  };
  auto same_vec = [&](const auto& v) {
    return static_cast<int>(v.size()) <= std::max(a, b) || v[a] == v[b];
  };
  if (!same_mat(d.dist) || !same_mat(d.tt) || !same_mat(d.len) ||
      !same_mat(d.gs)) {
    return false;
  }
  if (!same_vec(d.open) || !same_vec(d.close) || !same_vec(d.soft) ||
      !same_vec(d.late) || !same_vec(d.elo) || !same_vec(d.early) ||
      !same_vec(d.wmax) || !same_vec(d.penalty) || !same_vec(d.ibit) ||
      !same_vec(d.ibad)) {
    return false;
  }
  if (d.has_allowed) {
    const size_t nv = d.num_vehicles;
    for (size_t v = 0; v < nv; ++v) {
      if (d.allowed[a * nv + v] != d.allowed[b * nv + v]) return false;
    }
  }
  return true;
}

void FastIlsBuildReload(const RoutingModel& model,
                        const FastIlsDimensions& dims, FastIlsData* d) {
  FastIlsReload& rl = d->rl;
  const int nd = d->num_dims;
  const int n = d->m + 1;
  rl.reset_dim.assign(nd, 0);
  bool any = false;
  for (int k = 0; k < nd; ++k) {
    const RoutingDimension* dim = dims.capacity[k];
    for (int a = 1; a < n && !rl.reset_dim[k]; ++a) {
      rl.reset_dim[k] = FastIlsReloadNode(model, dim, d->local_to_index[a]);
    }
    any |= rl.reset_dim[k] != 0;
  }
  if (!any) return;
  rl.site.assign(n, -1);
  for (int a = 1; a < n; ++a) {
    const int64_t ia = d->local_to_index[a];
    bool is = true;
    for (int k = 0; k < nd && is; ++k) {
      if (rl.reset_dim[k]) is = FastIlsReloadNode(model, dims.capacity[k], ia);
    }
    if (!is) continue;
    for (int k = 0; k < nd; ++k) d->demand[static_cast<size_t>(a) * nd + k] = 0;
    d->demand_key[a] = 0;
    int s = 0;
    while (s < rl.num_sites && !FastIlsReloadSame(*d, rl.site_nodes[s][0], a)) {
      ++s;
    }
    if (s == rl.num_sites) {
      rl.site_nodes.emplace_back();
      ++rl.num_sites;
    }
    rl.site[a] = s;
    rl.site_nodes[s].push_back(a);
  }
  rl.on = rl.num_sites > 0;
  if (!rl.on) return;
  // Negative demands were those of the reload nodes (no pairs with reloads).
  if (!d->has_pd) d->run_dim = -1;
}

}  // namespace
