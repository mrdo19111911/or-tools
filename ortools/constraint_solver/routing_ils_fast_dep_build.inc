// Fragment of routing_ils.cc (textual include), [d23d]: fills
// FastIlsData::dep (routing_ils_fast_dep_data.inc) from the dimension-
// dependent transits of the time dimension. Included before
// routing_ils_fast_build.inc (BuildFastIlsData calls FastIlsBuildDep after the
// time matrices). The model was accepted by FastIlsDepDimOk
// (routing_ils_fast_dep_model.inc).
//
// One table of arc functions per time class (row 0 = start, column 0 = end
// of the class's first vehicle). Vehicles merged into one time class (same
// fixed matrix) but with another evaluator or start demand get a copy of the
// matrix as a time class of their own. The lower bound of each function on
// the loads it can see (0 at the start, [sd, lmax] elsewhere) is added to the
// matrix: the fast path's fixed-time checks stay necessary conditions.
namespace {

void FastIlsBuildDep(const RoutingModel& model, const FastIlsDimensions& dims,
                     FastIlsData* d) {
  FastIlsDepData& t = d->dep;
  t = FastIlsDepData();
  const RoutingDimension* dim = dims.time;
  if (dim == nullptr || !FastIlsDepIs(dim) || !d->valid) return;
  if (std::getenv("ORT_ILS_DEP_SELFTEST") != nullptr) {
    fprintf(stderr, "fastils dep: self-test %d mismatches\n",
            FastIlsDepSelfTest());
  }
  const RoutingDimension* a = dim->base_dimension();
  int k = -1;
  for (int i = 0; i < static_cast<int>(dims.capacity.size()); ++i) {
    if (dims.capacity[i] == a) k = i;
  }
  if (k < 0 || !d->has_tw || d->has_mtw) {
    FastIlsWhy("dimension-dependent transit on a base dimension that is not "
               "a fast-path capacity");
    d->valid = false;
    return;
  }
  const int nv = d->num_vehicles;
  const int n = d->m + 1;
  const size_t nn = static_cast<size_t>(n) * n;
  int ntc = std::max<int>(1, d->tt.size() / nn);
  if (d->time_class.empty()) d->time_class.assign(nv, 0);
  t.on = true;
  t.n = n;
  t.nd = d->num_dims;
  t.k = k;
  t.lmax = FastIlsDepLmax(a);
  t.sd.assign(nv, 0);
  for (int v = 0; v < nv; ++v) {
    t.sd[v] = a->GetUnaryTransitEvaluator(v)(model.Start(v));
  }
  t.arc.assign(ntc * nn, FastIlsDepArc());
  const std::vector<int64_t>& l2i = d->local_to_index;
  const std::vector<int64_t> orig = d->tt;  // matrices before the folding
  std::vector<int> rep(ntc, -1);
  std::vector<std::vector<int>> derived(ntc);
  absl::flat_hash_map<std::pair<const RangeIntToIntFunction*, int64_t>,
                      std::pair<int32_t, int32_t>>
      pieces;
  const absl::Time budget = absl::Now() + absl::Milliseconds(300);
  int64_t tried = 0;
  bool out = false;
  for (int v = 0; v < nv; ++v) {
    const int tc0 = d->time_class[v];
    const int ev = FastIlsDepEval(dim, v);
    int c = -1;
    for (const int x : derived[tc0]) {
      if (FastIlsDepEval(dim, rep[x]) == ev && t.sd[rep[x]] == t.sd[v]) c = x;
    }
    if (c >= 0) {
      d->time_class[v] = c;
      continue;
    }
    if (derived[tc0].empty()) {
      c = tc0;
    } else {
      if (ntc >= kFastIlsMaxArcClasses) {
        FastIlsWhy("dimension-dependent transit with too many time classes");
        d->valid = false;
        t.on = false;
        return;
      }
      c = ntc++;
      d->tt.insert(d->tt.end(), orig.begin() + tc0 * nn,
                   orig.begin() + (tc0 + 1) * nn);
      t.arc.resize(ntc * nn, FastIlsDepArc());
      rep.push_back(-1);
    }
    derived[tc0].push_back(c);
    rep[c] = v;
    d->time_class[v] = c;
    if (ev < 0) continue;
    const int64_t s = model.Start(v), e = model.End(v);
    int64_t* tt = d->tt.data() + c * nn;
    FastIlsDepArc* f = t.arc.data() + c * nn;
    // Start arcs: load 0, folded whole.
    tt[0] = CapAdd(tt[0], FastIlsDepFn(model, ev, s, e)->Query(0));
    for (int b = 1; b < n; ++b) {
      tt[b] = CapAdd(tt[b], FastIlsDepFn(model, ev, s, l2i[b])->Query(0));
    }
    const int64_t lo = std::min(t.sd[v], t.lmax);
    for (int x = 1; x < n; ++x) {
      const size_t r = static_cast<size_t>(x) * n;
      for (int b = 0; b < n; ++b) {
        if (b == x) continue;
        const RangeIntToIntFunction* g =
            FastIlsDepFn(model, ev, l2i[x], b == 0 ? e : l2i[b]);
        const int64_t mn = g->RangeMin(lo, t.lmax + 1);
        const int64_t mx = g->RangeMax(lo, t.lmax + 1);
        tt[r + b] = CapAdd(tt[r + b], mn);
        if (mx <= mn) continue;
        f[r + b] = {g, mn, mx - mn};
        // Piece table, shared by the arcs with the same function and range
        // (extraction stops after a time budget: virtual calls after).
        auto [it, fresh] = pieces.try_emplace(std::make_pair(g, lo), 0, 0);
        if (fresh) {
          if ((++tried & 1023) == 0 && absl::Now() > budget) out = true;
          if (!out) {
            t.Pieces(c * nn + r + b, lo);
            it->second = {f[r + b].off, f[r + b].np};
          }
        }
        f[r + b].off = it->second.first;
        f[r + b].np = it->second.second;
      }
    }
  }
  t.Compact();  // [fix4]
  if (std::getenv("ORT_ILS_DEP_SELFTEST") != nullptr) {
    fprintf(stderr, "fastils dep: compact %d steps %d classes %d budget_out %d\n",
            static_cast<int>(t.cs), t.ns, ntc, static_cast<int>(out));
  }
}

}  // namespace
