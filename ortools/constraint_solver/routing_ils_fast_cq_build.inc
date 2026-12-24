// Fragment of routing_ils.cc (textual include): [d25d] builds FastIlsData::cq
// from FastIlsData::rg (routing_ils_fast_rg_build.inc) and the linked start
// cumuls of the model. Called right after FastIlsBuildRg.
namespace {

// Groups of linked dimensions of vehicle v; false if the links contradict.
bool FastIlsCqGroups(const std::vector<FastIlsCumulLink>& links,
                     const std::vector<int>& pos, int64_t start, int v, int nv,
                     FastIlsCq* q) {
  for (int e = 0; e < q->k; ++e) q->grp[e * nv + v] = e;
  for (const FastIlsCumulLink& l : links) {
    if (l.ia != start) continue;
    const int a = pos[l.da] * nv + v, b = pos[l.db] * nv + v;
    // x_a = x_b + offset, x_a = x_ga + off_a, x_b = x_gb + off_b.
    const int ga = q->grp[a], gb = q->grp[b];
    const int64_t shift = q->off[b] + l.offset - q->off[a];  // x_ga - x_gb
    if (ga == gb) {
      if (shift != 0) return false;
      continue;
    }
    const int to = std::min(ga, gb), from = std::max(ga, gb);
    for (int o = v; o < q->k * nv; o += nv) {
      if (q->grp[o] != from) continue;
      q->grp[o] = to;
      q->off[o] += from == ga ? shift : -shift;
    }
    q->linked = true;
  }
  return true;
}

// The empty route of vehicle v is feasible with its links.
bool FastIlsCqEmptyOk(const FastIlsRg& r, const FastIlsCq& q, int nv, int v) {
  std::vector<int64_t> lo(q.k, -kFastIlsCqFar), hi(q.k, kFastIlsCqFar);
  for (int e = 0; e < q.k; ++e) {
    const int o = e * nv + v, g = q.grp[o];
    lo[g] = std::max({lo[g], r.slo[o] - q.off[o], r.elo[o] - q.d1[o] - q.off[o]});
    hi[g] = std::min({hi[g], r.shi[o] - q.off[o], r.ehi[o] - q.d0[o] - q.off[o]});
    if (lo[g] > hi[g]) return false;
  }
  return true;
}

bool FastIlsBuildCq(const RoutingModel& model, const FastIlsDimensions& dims,
                    FastIlsData* d) {
  FastIlsCq& q = d->cq;
  q = FastIlsCq();
  FastIlsRg& r = d->rg;
  if (!d->valid || !r.on) return d->valid;
  const int n = d->m + 1, nv = d->num_vehicles;
  const size_t nn = static_cast<size_t>(n) * n;
  const std::vector<FastIlsCumulLink> links = FastIlsCqLinks(model);
  // Transits that depend on the origin only (diagonal unused).
  bool unary = true;
  for (int e = 0; e < r.k && unary; ++e) {
    for (size_t o = 0; o < r.m[e].size() && unary; o += nn) {
      for (int a = 0; a < n && unary; ++a) {
        const int64_t* row = r.m[e].data() + o + static_cast<size_t>(a) * n;
        for (int b = 1; b < n && unary; ++b) unary = b == a || row[b] == row[0];
      }
    }
  }
  if (!unary) {
    return links.empty() || FastIlsTdimFail(d, "linked start cumuls with transits "
                                               "that depend on the arc");
  }
  q.k = r.k;
  q.node.resize(q.k);
  for (int e = 0; e < q.k; ++e) {
    const size_t nc = r.m[e].size() / nn;
    q.node[e].assign(4 * nc * n, 0);
    for (size_t t = 0; t < nc; ++t) {
      for (int a = 1; a < n; ++a) {
        int64_t* x = &q.node[e][4 * (t * n + a)];
        const size_t o = static_cast<size_t>(e) * n + a;
        const int64_t step = r.m[e][nn * t + static_cast<size_t>(a) * n];
        x[0] = r.lo[o];
        x[1] = r.hi[o];
        x[2] = r.s0[o] + step;
        x[3] = r.s1[o] + step;
      }
    }
  }
  for (auto* x : {&q.d0, &q.d1, &q.off}) x->assign(static_cast<size_t>(q.k) * nv, 0);
  q.grp.assign(static_cast<size_t>(q.k) * nv, 0);
  std::vector<int> pos(model.GetDimensions().size(), -1);
  for (size_t g = 0; g < pos.size(); ++g) {
    for (int e = 0; e < q.k; ++e) {
      if (model.GetDimensions()[g] == dims.rg[e]) pos[g] = e;
    }
  }
  r.any_must = false;
  for (int v = 0; v < nv; ++v) {
    for (int o = v, e = 0; e < q.k; o += nv, ++e) {
      const int64_t step = r.m[e][nn * r.cls[o]];
      q.d0[o] = r.ss0[o] + step;
      q.d1[o] = r.ss1[o] + step;
    }
    if (!FastIlsCqGroups(links, pos, model.Start(v), v, nv, &q)) {
      return FastIlsTdimFail(d, "contradictory linked start cumuls");
    }
    r.must[v] = !FastIlsCqEmptyOk(r, q, nv, v);
    r.any_must |= r.must[v] != 0;
  }
  // Mandatory unloads first; loads count as demands in the insertion orders.
  q.first.assign(n, 0);
  for (int a = 1; a < n; ++a) {
    for (int e = 0; e < q.k; ++e) {
      const int64_t* x = &q.node[e][4 * a];
      int64_t cap = 1;
      for (int v = 0; v < nv; ++v) cap = std::max(cap, r.cap[e * nv + v]);
      d->demand_key[a] += std::abs(static_cast<double>(x[2])) / cap;
      if (d->penalty[a] < 0 && x[3] > x[2] && x[2] < 0) q.first[a] = 1;
    }
    q.any_first |= q.first[a] != 0;
  }
  q.on = true;
  return true;
}

}  // namespace
