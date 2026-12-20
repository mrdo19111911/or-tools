// Fragment of routing_ils.cc (textual include), [d22a]: fills
// FastIlsData::tdt (routing_ils_fast_tdt_data.inc) from the cumul-dependent
// transits of the time dimension. Included before routing_ils_fast_build.inc
// (BuildFastIlsData calls FastIlsBuildTdt after the time matrices). The
// model was accepted by FastIlsTdtDimOk (routing_ils_fast_tdt_model.inc).
//
// One table of arc functions per time class (d->time_class, the fixed time
// matrices: row 0 = start, column 0 = end of the class's first vehicle).
// Vehicles merged into one time class (same fixed matrix) but with other
// functions (evaluator or start / end functions) get a copy of the matrix as
// a time class of their own.
namespace {

bool FastIlsTdtSame(const FloatSlopePiecewiseLinearFunction* a,
                    const FloatSlopePiecewiseLinearFunction* b) {
  if (a == b) return true;
  if (a == nullptr || b == nullptr) return false;
  return a->x_anchors() == b->x_anchors() && a->y_anchors() == b->y_anchors();
}

// Same time-dependent data for vehicles v and r (same evaluator, same
// start / end functions).
bool FastIlsTdtSameVehicle(const RoutingModel& model, const RoutingDimension* dim,
                           const std::vector<int64_t>& l2i, int v, int r) {
  if (FastIlsTdtEvaluator(dim, v) != FastIlsTdtEvaluator(dim, r)) return false;
  const auto* cb = FastIlsTdtCb(model, dim, v);
  if (cb == nullptr) return true;
  const auto* cr = FastIlsTdtCb(model, dim, r);
  const int64_t s = model.Start(v), e = model.End(v);
  const int64_t rs = model.Start(r), re = model.End(r);
  if (!FastIlsTdtSame((*cb)(s, e), (*cr)(rs, re))) return false;
  for (size_t a = 1; a < l2i.size(); ++a) {
    if (!FastIlsTdtSame((*cb)(s, l2i[a]), (*cr)(rs, l2i[a])) ||
        !FastIlsTdtSame((*cb)(l2i[a], e), (*cr)(l2i[a], re))) {
      return false;
    }
  }
  return true;
}

void FastIlsBuildTdt(const RoutingModel& model, const RoutingDimension* dim,
                     FastIlsData* d) {
  FastIlsTdtData& t = d->tdt;
  t = FastIlsTdtData();
  if (dim == nullptr || !d->has_tw || !d->valid) return;
  const int nv = d->num_vehicles;
  bool any = false;
  for (int v = 0; v < nv; ++v) any |= FastIlsTdtCb(model, dim, v) != nullptr;
  if (!any) return;
  const int n = d->m + 1;
  const size_t nn = static_cast<size_t>(n) * n;
  // (FinalizeFastIlsData sets num_time_classes later, from tt.)
  int ntc = std::max<int>(1, d->tt.size() / nn);
  if (d->time_class.empty()) d->time_class.assign(nv, 0);
  t.on = true;
  t.n = n;
  t.arc.assign(ntc * nn, FastIlsTdtArc());
  t.fmax.assign(ntc * nn, 0);
  FastIlsTdtPool pool(&t);
  const std::vector<int64_t>& l2i = d->local_to_index;
  // A fixed time class whose vehicles differ in their time-dependent data
  // is split: a copy of its matrix per variant (derived[tc0]).
  std::vector<int> rep(ntc, -1);
  std::vector<std::vector<int>> derived(ntc);
  for (int v = 0; v < nv; ++v) {
    const int tc0 = d->time_class[v];
    int k = -1;
    for (const int c : derived[tc0]) {
      if (FastIlsTdtSameVehicle(model, dim, l2i, v, rep[c])) k = c;
    }
    if (k >= 0) {
      d->time_class[v] = k;
      continue;
    }
    if (derived[tc0].empty()) {
      k = tc0;
    } else {
      if (ntc >= kFastIlsMaxArcClasses) {
        FastIlsWhy("cumul-dependent transit with too many time classes");
        d->valid = false;
        return;
      }
      k = ntc++;
      const std::vector<int64_t> mat(d->tt.begin() + tc0 * nn,
                                     d->tt.begin() + (tc0 + 1) * nn);
      d->tt.insert(d->tt.end(), mat.begin(), mat.end());
      t.arc.resize(ntc * nn, FastIlsTdtArc());
      t.fmax.resize(ntc * nn, 0);
      rep.push_back(-1);
    }
    derived[tc0].push_back(k);
    rep[k] = v;
    d->time_class[v] = k;
    const auto* cb = FastIlsTdtCb(model, dim, v);
    if (cb == nullptr) continue;
    const int64_t s = model.Start(v), e = model.End(v);
    FastIlsTdtArc* f = t.arc.data() + k * nn;
    int64_t* fm = t.fmax.data() + k * nn;
    f[0] = pool.Add((*cb)(s, e), &fm[0]);
    for (int a = 1; a < n; ++a) {
      f[a] = pool.Add((*cb)(s, l2i[a]), &fm[a]);
      const size_t r = static_cast<size_t>(a) * n;
      f[r] = pool.Add((*cb)(l2i[a], e), &fm[r]);
      for (int b = 1; b < n; ++b) {
        if (a != b) f[r + b] = pool.Add((*cb)(l2i[a], l2i[b]), &fm[r + b]);
      }
    }
  }
}

}  // namespace
