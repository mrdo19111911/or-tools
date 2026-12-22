// Fragment of routing_ils.cc (textual include): [d23e] dock limit, build
// part: FastIlsBuildDock (FastIlsData::dk), and the model-side schedule of a
// set of routes (own callbacks: transits, cumul ranges, span bounds) used by
// the restore hints (FastIlsDockHints, called by FastIlsBreakHints: the dock
// intervals are fixed at the schedule found, so that the solution finalizer
// only completes the cumuls) and by the ORT_ILS_FAST_CHECK diagnostic.
namespace {

// Fills dk from an accepted scan (vehicles nv). Returns false if the dock
// cannot bind (capacity >= number of intervals): dk.on stays false.
bool FastIlsDockFill(const FastIlsDockScan& s, int nv, FastIlsDock* dk) {
  dk->on = false;
  if (!s.any || s.cap >= static_cast<int64_t>(s.dock.size())) return false;
  dk->cap = s.cap;
  dk->has_s.assign(nv, 0);
  dk->has_e.assign(nv, 0);
  dk->off_s.assign(nv, 0);
  dk->dur_s.assign(nv, 0);
  dk->off_e.assign(nv, 0);
  dk->dur_e.assign(nv, 0);
  dk->emin.assign(nv, 0);
  for (const FastIlsDockIv& x : s.dock) {
    if (x.end) {
      dk->has_e[x.v] = 1;
      dk->off_e[x.v] = x.off;
      dk->dur_e[x.v] = x.dur;
    } else {
      dk->has_s[x.v] = 1;
      dk->off_s[x.v] = x.off;
      dk->dur_s[x.v] = x.dur;
    }
  }
  dk->on = true;
  return true;
}

void FastIlsBuildDock(const RoutingModel& model, const FastIlsDimensions& dims,
                      FastIlsData* d) {
  FastIlsDockScan s;
  if (!FastIlsDockScanModel(model, &s)) {
    d->valid = false;
    FastIlsWhy(s.why);
    return;
  }
  if (!s.any) return;
  // Features whose schedule is not the plain chain STN of dock_data.inc
  // (time costs, breaks, gaps, extra waiting rules, time-dependent or
  // load-dependent transits, pair time bounds, reloads, shared resources,
  // global span on time): not certain yet, refused.
  const char* why = nullptr;
  if (!d->has_tw || dims.time == nullptr) {
    why = "dock: no time windows data";
  } else if (d->has_tcost || d->has_x19) {
    why = "dock: with time costs (span cost, soft bounds, waiting rules)";
  } else if (d->has_brk) {
    why = "dock: with breaks";
  } else if (d->has_mtw) {
    why = "dock: with multi-interval windows";
  } else if (d->tdt.on || d->dep.on) {
    why = "dock: with time- or load-dependent transits";
  } else if (d->stn.has || d->stn.narrow) {
    why = "dock: with pair time bounds / precedences";
  } else if (d->rl.on || d->res.on) {
    why = "dock: with reloads or shared resources";
  } else if (dims.gspan == dims.time) {
    why = "dock: with a global span cost on time";
  }
  if (why != nullptr) {
    d->valid = false;
    FastIlsWhy(why);
    return;
  }
  const int nv = model.vehicles();
  if (!FastIlsDockFill(s, nv, &d->dk)) return;
  for (int v = 0; v < nv; ++v) {
    d->dk.emin[v] = dims.time->CumulVar(model.End(v))->Min();
  }
}

// Route view on model indices (Start, visits..., End) of vehicle v.
struct FastIlsDockModelRoute {
  const RoutingDimension* td;
  int v;
  const std::vector<int64_t>* path;  // with start and end
  int64_t cap;
  int k() const { return static_cast<int>(path->size()) - 2; }
  int64_t arc(int i) const {
    return td->GetTransitValue((*path)[i], (*path)[i + 1], v);
  }
  int64_t open(int i) const {
    return std::max<int64_t>(0, td->CumulVar((*path)[i])->Min());
  }
  int64_t close(int i) const {
    return std::min(cap, td->CumulVar((*path)[i])->Max());
  }
};

// Model-side schedule of `routes` (visits only, per vehicle). Returns 0 if
// there is no binding dock, 1 if scheduled (sc->start), -1 if not.
int FastIlsDockModelSchedule(const RoutingModel& model,
                             const std::vector<std::vector<int64_t>>& routes,
                             FastIlsDockScan* s, FastIlsDockSched* sc) {
  if (!FastIlsDockScanModel(model, s) || !s->any) return 0;
  const int nv = model.vehicles();
  FastIlsDock dk;
  if (!FastIlsDockFill(*s, nv, &dk)) return 0;
  FastIlsDimensions dims;
  GetFastIlsDimensions(model, &dims);
  const RoutingDimension* td = dims.time;
  std::vector<FastIlsDockDom> dom(nv);
  std::vector<int64_t> path;
  for (int v = 0; v < nv; ++v) {
    path.assign(1, model.Start(v));
    if (v < static_cast<int>(routes.size())) {
      path.insert(path.end(), routes[v].begin(), routes[v].end());
    }
    path.push_back(model.End(v));
    const int64_t cap = td->vehicle_capacities()[v];
    const IntVar* sv = td->CumulVar(model.Start(v));
    const IntVar* ev = td->CumulVar(model.End(v));
    int64_t dmax = td->GetSpanUpperBoundForVehicle(v);
    if (dmax >= cap) dmax = kFastIlsDockInf;
    const FastIlsDockModelRoute r{td, v, &path, cap};
    if (!FastIlsDockDomOf(r, std::max<int64_t>(0, sv->Min()),
                          std::min(cap, sv->Max()), ev->Min(),
                          std::min(cap, ev->Max()), dmax, &dom[v])) {
      return -1;
    }
  }
  sc->Size(nv);
  return sc->Run(dk, dom.data(), nv) ? 1 : -1;
}

// Restore hints: (dock interval, start) of the schedule of `routes`.
void FastIlsDockHints(const RoutingModel& model,
                      const std::vector<std::vector<int64_t>>& routes,
                      std::vector<std::pair<IntervalVar*, int64_t>>* hints) {
  FastIlsDockScan s;
  FastIlsDockSched sc;
  if (FastIlsDockModelSchedule(model, routes, &s, &sc) != 1) return;
  for (const FastIlsDockIv& x : s.dock) {
    hints->push_back({x.iv, sc.start[2 * x.v + (x.end ? 1 : 0)]});
  }
}

// ORT_ILS_FAST_CHECK: the dock schedule of the result (model side).
void FastIlsCheckDock(const RoutingModel& model, const FastIlsResult& result,
                      int& problems) {
  FastIlsDockScan s;
  FastIlsDockSched sc;
  if (FastIlsDockModelSchedule(model, result.routes, &s, &sc) < 0) {
    fprintf(stderr, "fastils check: dock: no dock schedule found\n");
    ++problems;
  }
}

}  // namespace
