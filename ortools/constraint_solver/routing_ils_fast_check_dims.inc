// Fragment of routing_ils.cc (textual include): ORT_ILS_FAST_CHECK diagnostic
// of RunFastIls: totals, dimensions of one route.
namespace {

// [ORT_ILS_FAST_CHECK] Running totals of the diagnostic (FastIlsCheck).
struct FastIlsCheckTotals {
  int problems = 0;
  int64_t cost = 0;
  int used = 0;
  // [patch soft] Time costs (independent recomputation, see
  // FastIlsCheckTimeCost).
  int64_t tc_total = 0;
  int tc_breakpoint_misses = 0;
  int64_t tc_breakpoint_gap = 0;
  int64_t gs_max = 0;  // [patch bal] longest route (global span dimension)
};

// [dot17] Smallest value >= t of the domain of var (> Max if none): the
// start at a visit with gaps.
int64_t FastIlsCheckUp(const IntVar* var, int64_t t) {
  if (t <= var->Min()) return var->Min();
  if (t > var->Max() || var->Contains(t)) return t;
  std::unique_ptr<IntVarIterator> it(var->MakeDomainIterator(false));
  for (it->Init(); it->Ok(); it->Next()) {
    if (it->Value() >= t) return it->Value();
  }
  return var->Max() + 1;
}
// [dot17] Ends of the runs of consecutive values of the domain of var
// (Min, Max without gaps), minus pre, appended to out.
void FastIlsCheckRunEnds(const IntVar* var, int64_t pre,
                         std::vector<int64_t>* out) {
  out->push_back(var->Min() - pre);
  out->push_back(var->Max() - pre);
  if (var->Size() == static_cast<uint64_t>(var->Max() - var->Min() + 1)) {
    return;
  }
  std::unique_ptr<IntVarIterator> it(var->MakeDomainIterator(false));
  int64_t last = var->Min();
  for (it->Init(); it->Ok(); it->Next()) {
    if (it->Value() > last + 1) {
      out->push_back(last - pre);
      out->push_back(it->Value() - pre);
    }
    last = it->Value();
  }
}

// Dimension totals and schedules of route r of vehicle v (path: r then the
// end of v) with the model's callbacks, cross-checked with the fast path.
void FastIlsCheckDims(const RoutingModel& model, const FastIlsData& data,
                      const FastIlsDimensions& dims, int v,
                      const std::vector<int64_t>& r,
                      const std::vector<int64_t>& path,
                      FastIlsCheckTotals& x) {
  const int n = data.m + 1;
  int& problems = x.problems;
  int64_t& gs_max = x.gs_max;
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (FastIlsRgIs(dims, dim)) continue;  // [d25b] FastIlsCheckRg
    int64_t total = 0;
    int64_t p = model.Start(v);
    for (const int64_t i : path) {
      total = CapAdd(total, dim->GetTransitValue(p, i, v));
      p = i;
    }
    const int64_t cap = std::min(dim->vehicle_capacities()[v],
                                 dim->CumulVar(model.End(v))->Max());
    if (total > cap) {
      ++problems;
      fprintf(stderr, "fastils check: vehicle %d dim %s total %lld > %lld\n",
              v, dim->name().c_str(), static_cast<long long>(total),
              static_cast<long long>(cap));
    }
    if (dim == dims.gspan) {
      // [patch bal] Route length under the global span dimension (model
      // transits: zero slacks, start cumul 0, so the end cumul), and the
      // same from the fast-path matrix of the vehicle's class.
      gs_max = std::max(gs_max, total);
      if (data.has_gs) {
        const int64_t* gm = data.Gs(data.gs_class[v]);
        int64_t l = 0;
        int a = 0;
        for (const int64_t i : r) {
          l += gm[a * n + data.index_to_local[i]];
          a = data.index_to_local[i];
        }
        l += gm[a * n];
        if (l != total) {
          ++problems;
          fprintf(stderr,
                  "fastils check: vehicle %d span length %lld, fast %lld\n",
                  v, static_cast<long long>(total),
                  static_cast<long long>(l));
        }
      }
    }
    if (dim == dims.length && data.has_limit) {
      // Length from the fast-path matrix of the vehicle's class.
      const int64_t* lm = data.Len(data.len_class[v]);
      int64_t l = 0;
      int a = 0;
      for (const int64_t i : r) {
        l += lm[a * n + data.index_to_local[i]];
        a = data.index_to_local[i];
      }
      l += lm[a * n];
      if (l != total) {
        ++problems;
        fprintf(stderr, "fastils check: vehicle %d length %lld, fast %lld\n",
                v, static_cast<long long>(total), static_cast<long long>(l));
      }
    }
    if (dim->SlackVar(model.Start(v))->Max() == 0 &&
        !FastIlsReloadReset(data, dims, dim) &&  // [d22c]
        !(dim == dims.time && data.has_x19)) {  // [dot19] check19
      // [patch pd] Running cumul (no slack) from 0 against the cumul
      // ranges and the vehicle capacity at every visit (negative demands
      // of deliveries).
      int64_t x = FastIlsSlIs(model, dim) ? FastIlsSlStart(model, dim, v) : 0;  // [d25e]
      int64_t q = model.Start(v);
      for (const int64_t i : path) {
        x = CapAdd(x, dim->GetTransitValue(q, i, v));
        q = i;
        if (x < dim->CumulVar(i)->Min() || x > dim->CumulVar(i)->Max() ||
            x > dim->vehicle_capacities()[v] || x < 0) {
          ++problems;
          fprintf(stderr,
                  "fastils check: vehicle %d dim %s index %lld running "
                  "cumul %lld out of range\n",
                  v, dim->name().c_str(), static_cast<long long>(i),
                  static_cast<long long>(x));
          break;
        }
      }
    }
    if (dim->SlackVar(model.Start(v))->Max() > 0) {
      // Earliest schedule with waiting against the cumul ranges.
      int64_t t = std::max<int64_t>(0, dim->CumulVar(model.Start(v))->Min());
      int64_t q = model.Start(v);
      bool late = false;
      for (const int64_t i : path) {
        t = std::max(CapAdd(t, dim->GetTransitValue(q, i, v)),
                     dim->CumulVar(i)->Min());
        // [dot12] Gaps: next value of the domain (from the model).
        while (t < dim->CumulVar(i)->Max() && !dim->CumulVar(i)->Contains(t)) {
          ++t;
        }
        if (t > dim->CumulVar(i)->Max() ||
            t > dim->vehicle_capacities()[v]) {
          ++problems;
          late = true;
          fprintf(stderr,
                  "fastils check: vehicle %d dim %s index %lld at %lld "
                  "> %lld\n",
                  v, dim->name().c_str(), static_cast<long long>(i),
                  static_cast<long long>(t),
                  static_cast<long long>(dim->CumulVar(i)->Max()));
          break;
        }
        q = i;
      }
      if (!late && dim == dims.time && data.has_tw) {
        // Earliest return from the fast-path time matrix of the class.
        const int64_t* tt = data.Tt(data.time_class[v]);
        int64_t u = data.tstart[v];
        int a = 0;
        for (const int64_t i : r) {
          const int c = data.index_to_local[i];
          u = data.UpIf(data.has_mtw, c, std::max(u + tt[a * n + c], data.open[c]));
          a = c;
        }
        u += tt[a * n];
        // [c21] Windows narrowed for precedences across routes: the fast
        // path may only return later (FastIlsCheckStn checks the schedule).
        // [d23d] Load-dependent transits: the matrices hold their lower bounds.
        if (data.stn.narrow || data.dep.on ? u < t : u != t) {  // [d23d]
          ++problems;
          fprintf(stderr, "fastils check: vehicle %d return %lld, fast %lld\n",
                  v, static_cast<long long>(t), static_cast<long long>(u));
        }
      }
    }
  }
}

}  // namespace
