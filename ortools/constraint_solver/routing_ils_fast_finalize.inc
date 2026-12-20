// Fragment of routing_ils.cc (textual): FinalizeFastIlsData (also bench).
namespace {

// Completes `d` once m, num_vehicles, num_dims, num_cost_classes, dist,
// cost_class, fixed, demand, capacity, len and limit are set: drops limits
// that can never be reached, computes vehicle classes and neighbors.
void FinalizeFastIlsData(FastIlsData* d) {
  const int n = d->m + 1;
  const size_t nn = static_cast<size_t>(n) * n;
  d->limit.resize(d->num_vehicles, kFastIlsInfinity);
  d->has_limit = false;
  // [patch md] Length / time classes (a single class unless set).
  if (d->len_class.empty()) d->len_class.assign(d->num_vehicles, 0);
  if (d->time_class.empty()) d->time_class.assign(d->num_vehicles, 0);
  d->num_len_classes = std::max<int>(1, d->len.size() / nn);
  d->num_time_classes = std::max<int>(1, d->tt.size() / nn);
  if (!d->len.empty()) {
    // Upper bound on the length of any route: each node is left at most once.
    int64_t bound = 0;
    for (int lc = 0; lc < d->num_len_classes; ++lc) {
      int64_t* lm = d->len.data() + nn * lc;
      lm[0] = 0;
      int64_t class_bound = 0;
      for (int a = 0; a < n; ++a) {
        int64_t mx = 0;
        for (int b = 0; b < n; ++b) {
          mx = std::max(mx, lm[static_cast<size_t>(a) * n + b]);
        }
        class_bound = CapAdd(class_bound, mx);
      }
      bound = std::max(bound, class_bound);
    }
    for (int64_t& l : d->limit) {
      if (l >= bound) l = kFastIlsInfinity;
      d->has_limit |= l < kFastIlsInfinity;
    }
  } else {
    std::fill(d->limit.begin(), d->limit.end(), kFastIlsInfinity);
  }
  if (!d->has_limit) {
    d->len.clear();
    d->num_len_classes = 1;
    d->len_class.assign(d->num_vehicles, 0);
  }
  if (!d->has_tw) {
    d->num_time_classes = 1;
    d->time_class.assign(d->num_vehicles, 0);
    d->has_tcost = false;
    d->has_brk = false;
  }
  // [patch brk] Break tables; classes without any break dropped.
  if (d->has_brk) {
    d->brk_class.resize(d->num_vehicles, -1);
    bool any = false;
    for (int v = 0; v < d->num_vehicles; ++v) {
      int& cls = d->brk_class[v];
      if (cls >= 0 && d->brk[cls].Empty()) cls = -1;
      any |= cls >= 0;
    }
    for (FastIlsBreaks& br : d->brk) {
      br.svc.resize(n, 0);
      br.Build();
    }
    d->has_brk = any;
  }
  if (!d->has_brk) {
    d->brk.clear();
    d->brk_class.assign(d->num_vehicles, -1);
  }
  // [patch soft] Time costs: drop them when all zero.
  if (d->has_tcost) {
    d->wage.resize(d->num_vehicles, 0);
    d->tsmax.resize(d->num_vehicles, kFastIlsInfinity);
    d->soft.resize(n, kFastIlsInfinity);
    d->late.resize(n, 0);
    d->late[0] = 0;
    bool any = false;
    for (const int64_t w : d->wage) any |= w > 0;
    for (int a = 1; a < n; ++a) any |= d->late[a] > 0;
    d->has_tcost = any || d->has_x19;  // [dot19]
  }
  if (!d->has_tcost) {
    for (auto* x : {&d->wage, &d->tsmax, &d->soft, &d->late}) x->clear();
  }
  // [dot12] Multi-interval windows: not with breaks ([dot17] time costs ok).
  d->valid &= !(d->has_mtw && (d->has_brk || !d->has_tw));
  FastIlsFinalizeSub(d);  // [dot13] route duration limits
  FastIlsFinalizeBrkLate(d);  // [dot18] lateness with breaks
  // [patch bal] Global span: start->end entries 0, costs bounded (every
  // route length <= the sum of the row maxima of its matrix).
  if (d->gs_coef <= 0 || d->gs.empty()) d->has_gs = false;
  if (d->has_gs) {
    d->num_gs_classes = std::max<int>(1, d->gs.size() / nn);
    if (d->gs_class.empty()) d->gs_class.assign(d->num_vehicles, 0);
    int64_t bound = 0;
    for (int gc = 0; gc < d->num_gs_classes; ++gc) {
      int64_t* gm = d->gs.data() + nn * gc;
      gm[0] = 0;
      int64_t class_bound = 0;
      for (size_t i = 0; i < nn; ++i) {
        if (gm[i] < 0) d->valid = false;
      }
      for (int a = 0; a < n; ++a) {
        int64_t mx = 0;
        for (int b = 0; b < n; ++b) {
          mx = std::max(mx, gm[static_cast<size_t>(a) * n + b]);
        }
        const int64_t top = int64_t{1} << 61;
        class_bound = mx >= top - class_bound ? top : class_bound + mx;
      }
      bound = std::max(bound, class_bound);
    }
    if (bound > 0 && d->gs_coef > (int64_t{1} << 60) / bound) {
      d->valid = false;
    }
    // Same matrices as the length limit (e.g. one "Distance" dimension with
    // per-vehicle limits): the route lengths are shared.
    d->gs_is_len = d->has_limit && d->len == d->gs && d->len_class == d->gs_class;
  }
  if (!d->has_gs) {
    d->gs_is_len = false;
    d->gs.clear();
    d->gs_coef = 0;
    d->num_gs_classes = 1;
    d->gs_class.assign(d->num_vehicles, 0);
  }
  // [patch md] Cost families (same arcs between customers).
  d->cost_family.assign(d->num_cost_classes, -1);
  d->family_rep.clear();
  for (int cc = 0; cc < d->num_cost_classes; ++cc) {
    const int64_t* dc = d->Dist(cc);
    for (int f = 0; f < static_cast<int>(d->family_rep.size()); ++f) {
      const int64_t* df = d->Dist(d->family_rep[f]);
      bool same = true;
      for (int a = 1; a < n && same; ++a) {
        same = std::equal(dc + static_cast<size_t>(a) * n + 1,
                          dc + static_cast<size_t>(a + 1) * n,
                          df + static_cast<size_t>(a) * n + 1);
      }
      if (same) {
        d->cost_family[cc] = f;
        break;
      }
    }
    if (d->cost_family[cc] < 0) {
      d->cost_family[cc] = d->family_rep.size();
      d->family_rep.push_back(cc);
    }
  }
  d->num_cost_families = d->family_rep.size();
  // [patch md] Sort key of the removed visits: depot arcs (cheapest over the
  // cost classes with several depots).
  d->depot_key.assign(n, 0);
  for (int a = 1; a < n; ++a) {
    d->depot_key[a] = d->D(0, a) + d->D(a, 0);
    if (!d->multi_depot) continue;
    for (int cc = 1; cc < d->num_cost_classes; ++cc) {
      const int64_t* dm = d->Dist(cc);
      d->depot_key[a] = std::min(d->depot_key[a], dm[a] + dm[a * n]);
    }
  }
  // [patch lifo] Pair order policies (only meaningful with pairs).
  d->mixed_pol = false;
  if (d->has_pd && d->has_pol) {
    d->policy.resize(d->num_vehicles, 0);
    d->has_pol = false;
    for (int v = 0; v < d->num_vehicles; ++v) {
      if (d->policy[v] < 0 || d->policy[v] > 2) d->valid = false;
      d->has_pol |= d->policy[v] != 0;
      d->mixed_pol |= d->policy[v] != d->policy[0];
    }
  } else {
    d->has_pol = false;
  }
  if (!d->has_pol) {
    d->mixed_pol = false;
    d->policy.clear();
  }
  // Vehicle classes: same cost matrix, fixed cost, capacities and limit.
  const int nd = d->num_dims;
  d->vehicle_class.assign(d->num_vehicles, -1);
  std::vector<int> base_of(d->num_vehicles, -1);  // [patch lifo]
  int num_classes = 0;
  for (int v = 0; v < d->num_vehicles; ++v) {
    for (int w = 0; w < v && d->vehicle_class[v] < 0; ++w) {
      if (d->fixed[w] != d->fixed[v]) continue;
      if (d->cost_class[w] != d->cost_class[v]) continue;
      if (d->limit[w] != d->limit[v]) continue;
      if (d->has_tw && (d->tstart[w] != d->tstart[v] ||
                        d->tend[w] != d->tend[v] || !FastIlsSameSub(*d, v, w))) {
        continue;
      }
      // [patch soft]
      if (d->has_tcost &&
          (d->wage[w] != d->wage[v] || d->tsmax[w] != d->tsmax[v] ||
           (d->has_x19 && d->x19_class[w] != d->x19_class[v]))) {  // [dot19]
        continue;
      }
      // [patch md]
      if (d->len_class[w] != d->len_class[v]) continue;
      if (d->time_class[w] != d->time_class[v]) continue;
      if (d->brk_class[w] != d->brk_class[v]) continue;  // [patch brk]
      if (d->gs_class[w] != d->gs_class[v]) continue;    // [patch bal]
      if (!d->res.SameVeh(v, w)) continue;  // [d22b]
      // [patch lifo] Different policies: different classes, same base.
      const bool same_pol = !d->mixed_pol || d->policy[w] == d->policy[v];
      bool same = true;
      for (int k = 0; k < nd; ++k) {
        same &= d->capacity[w * nd + k] == d->capacity[v * nd + k];
      }
      if (same && d->has_allowed) {
        const int nv = d->num_vehicles;
        for (int c = 1; c < n && same; ++c) {
          same = d->allowed[static_cast<size_t>(c) * nv + w] ==
                 d->allowed[static_cast<size_t>(c) * nv + v];
        }
      }
      if (same) {
        if (base_of[v] < 0) base_of[v] = base_of[w];
        if (same_pol) d->vehicle_class[v] = d->vehicle_class[w];
      }
    }
    if (d->vehicle_class[v] < 0) d->vehicle_class[v] = num_classes++;
    if (base_of[v] < 0) base_of[v] = v;
  }
  // [patch lifo] class_base[k]: a vehicle identical to those of class k
  // except for the pair order policy (same value for such classes).
  d->class_base.assign(num_classes, 0);
  for (int v = 0; v < d->num_vehicles; ++v) {
    d->class_base[d->vehicle_class[v]] = base_of[v];
  }
  // [patch] Optional visits, allowed vehicles, number of routes.
  // [patch pd] Pairs.
  if (!d->has_pd) {
    d->sibling.clear();
    d->pd_role.clear();
    d->run_dim = -1;
  } else {
    d->sibling.resize(n, 0);
    d->pd_role.resize(n, 0);
    d->sibling[0] = 0;
    d->pd_role[0] = 0;
  }
  if (!d->has_optional) d->penalty.assign(n, -1);
  d->penalty.resize(n, -1);
  d->penalty[0] = -1;
  // [patch pdo] Optional pairs: a mandatory index makes its pair mandatory.
  d->has_pdo = false;
  if (d->has_pd && d->has_optional) {
    for (int c = 1; c < n; ++c) {
      if (d->pd_role[c] != 1) continue;
      const int q = d->sibling[c];
      if (d->penalty[c] < 0 || d->penalty[q] < 0) {
        d->penalty[c] = -1;
        d->penalty[q] = -1;
      } else {
        d->has_pdo = true;
      }
    }
  }
  if (d->max_routes <= 0 || d->max_routes > d->num_vehicles) {
    d->max_routes = d->num_vehicles;
  }
  d->class_mask.assign(n, ~uint64_t{0});
  if (d->has_allowed) {
    if (num_classes > 64) {
      d->valid = false;
    } else {
      const int nv = d->num_vehicles;
      for (int c = 1; c < n; ++c) {
        uint64_t mask = 0;
        for (int v = 0; v < nv; ++v) {
          if (d->allowed[static_cast<size_t>(c) * nv + v]) {
            mask |= uint64_t{1} << d->vehicle_class[v];
          }
        }
        d->class_mask[c] = mask;
      }
    }
  }
  // Neighbors by symmetric cost (cost class 0).
  const int num_neighbors = std::min(d->m - 1, kFastIlsMaxNeighbors);
  d->neighbors.assign(n, {});
  std::vector<std::pair<int64_t, int>> buf;
  for (int a = 1; a < n; ++a) {
    buf.clear();
    for (int b = 1; b < n; ++b) {
      if (b == a) continue;
      buf.push_back({CapAdd(d->D(a, b), d->D(b, a)), b});
    }
    if (num_neighbors > 0) {
      std::partial_sort(buf.begin(), buf.begin() + num_neighbors, buf.end());
    }
    for (int i = 0; i < num_neighbors; ++i) {
      d->neighbors[a].push_back(buf[i].second);
    }
  }
}

}  // namespace
