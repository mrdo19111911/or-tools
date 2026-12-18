// Fragment of routing_ils.cc (textual include): ORT_ILS_FAST_CHECK diagnostic
// of RunFastIls: [dot12] shortest route duration with driver breaks (for the
// span cost x waiting), from the model only (not FastIlsBrkSpan).
namespace {

// Breaks of vehicle v, sorted by start min: start in [a, b], duration d.
struct FastIlsCheckBrkRoute {
  std::vector<int64_t> a, b, d;
  std::vector<int64_t> path, tr, sv, lo, hi;  // per node / per leg
  static constexpr int64_t kInf = std::numeric_limits<int64_t>::max() / 4;
  // End of the chain of breaks k..e-1 started no earlier than t (kInf: none).
  int64_t Chain(int k, int e, int64_t t) const {
    for (; k < e; ++k) {
      const int64_t s = std::max(t, a[k]);
      if (s > b[k]) return kInf;
      t = s + d[k];
    }
    return t;
  }
  // Earliest end cumul when the start cumul is x (kInf: no schedule). A
  // break starts after the visit (pre-travel) of the node it follows, the leg
  // needs transit + the durations of its breaks; breaks before the start end
  // by x, breaks left after the end start after it; a break not yet taken
  // starts after the visit of the current node.
  int64_t End(int64_t x) const {
    const int nb = a.size();
    const int np = path.size();
    if (x < lo[0] || x > hi[0]) return kInf;
    std::vector<int64_t> cur(nb + 1, kInf), nxt(nb + 1);
    for (int k = 0; k <= nb; ++k) {
      if (Chain(0, k, std::numeric_limits<int64_t>::min() / 4) <= x &&
          (k == nb || x + sv[0] <= b[k])) {
        cur[k] = x;
      }
    }
    for (int j = 0; j + 1 < np; ++j) {
      std::fill(nxt.begin(), nxt.end(), kInf);
      const bool last = j + 2 == np;
      for (int k = 0; k <= nb; ++k) {
        const int64_t s = cur[k];
        if (s >= kInf) continue;
        int64_t t = s + sv[j], rest = 0;
        for (int m = 0; k + m <= nb; ++m) {
          if (m > 0) {
            const int bi = k + m - 1;
            const int64_t sb = std::max(t, a[bi]);
            if (sb > b[bi]) break;
            t = sb + d[bi];
            rest += d[bi];
          }
          const int kk = k + m;
          const int64_t c = std::max({s + tr[j] + rest, t, lo[j + 1]});
          if (c > hi[j + 1]) continue;
          if (last ? Chain(kk, nb, c) >= kInf
                   : kk < nb && c + sv[j + 1] > b[kk]) {
            continue;
          }
          nxt[kk] = std::min(nxt[kk], c);
        }
      }
      cur.swap(nxt);
    }
    return *std::min_element(cur.begin(), cur.end());
  }
};

// Shortest end - start of the route path (start, visits..., end) of vehicle
// v with its breaks, -1 if none. The minimum is at a start x = C - O: C a
// cumul bound or break bound, O the transit (+ visit) up to a node plus the
// durations of consecutive breaks; also x +- 1. Random starts cross-check.
// [dot18] Split in FastIlsCheckBrkBuild (route data from the model) and
// FastIlsCheckBrkXs (candidate starts; extra: more bounds C, e.g. soft).
void FastIlsCheckBrkBuild(const RoutingModel& model,
                          const RoutingDimension* td, int v,
                          const std::vector<int64_t>& path,
                          FastIlsCheckBrkRoute& r) {
  const auto& ivs = td->GetBreakIntervalsOfVehicle(v);
  std::vector<std::pair<int64_t, int>> order;
  for (int k = 0; k < static_cast<int>(ivs.size()); ++k) {
    order.push_back({ivs[k]->StartMin(), k});
  }
  std::sort(order.begin(), order.end());
  for (const auto& [s, k] : order) {
    r.a.push_back(ivs[k]->StartMin());
    r.b.push_back(ivs[k]->StartMax());
    r.d.push_back(ivs[k]->DurationMin());
  }
  const int64_t cap = td->vehicle_capacities()[v];
  const int ev = td->GetPreTravelEvaluatorOfVehicle(v);
  r.path = path;
  for (size_t j = 0; j < path.size(); ++j) {
    const IntVar* c = td->CumulVar(path[j]);
    r.lo.push_back(std::max<int64_t>(0, c->Min()));
    r.hi.push_back(std::min(cap, c->Max()));
    if (j + 1 == path.size()) break;
    r.tr.push_back(td->GetTransitValue(path[j], path[j + 1], v));
    r.sv.push_back(ev >= 0 ? model.TransitCallback(ev)(path[j], path[j + 1])
                           : 0);
  }
}

std::vector<int64_t> FastIlsCheckBrkXs(const FastIlsCheckBrkRoute& r,
                                       const std::vector<int64_t>& extra) {
  const int nb = r.a.size();
  const std::vector<int64_t>& path = r.path;
  std::vector<int64_t> dsum(nb + 1, 0), xs;
  for (int k = 0; k < nb; ++k) dsum[k + 1] = dsum[k] + r.d[k];
  std::vector<int64_t> cs = r.a;
  cs.insert(cs.end(), r.b.begin(), r.b.end());
  for (int k = 0; k < nb; ++k) cs.push_back(r.a[k] + r.d[k]);
  cs.insert(cs.end(), extra.begin(), extra.end());
  int64_t p = 0;
  for (size_t j = 0; j < path.size(); ++j) {
    std::vector<int64_t> cj = cs;
    cj.push_back(r.lo[j]);
    cj.push_back(r.hi[j]);
    for (int with_sv = 0; with_sv < 2; ++with_sv) {
      const int64_t o = p + (with_sv && j < r.sv.size() ? r.sv[j] : 0);
      for (const int64_t c : cj) {
        for (int k0 = 0; k0 <= nb; ++k0) {
          for (int k1 = k0; k1 <= nb; ++k1) {
            const int64_t x = c - o - (dsum[k1] - dsum[k0]);
            for (int64_t dx = -1; dx <= 1; ++dx) xs.push_back(x + dx);
          }
        }
      }
    }
    if (j < r.tr.size()) p += r.tr[j];
  }
  std::sort(xs.begin(), xs.end());
  xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
  return xs;
}

int64_t FastIlsCheckBrkSpan(const RoutingModel& model,
                            const RoutingDimension* td, int v,
                            const std::vector<int64_t>& path, int& problems) {
  FastIlsCheckBrkRoute r;
  FastIlsCheckBrkBuild(model, td, v, path, r);
  const std::vector<int64_t> xs = FastIlsCheckBrkXs(r, {});
  int64_t best = -1;
  for (const int64_t x : xs) {
    const int64_t e = r.End(x);
    if (e < r.kInf && (best < 0 || e - x < best)) best = e - x;
  }
  std::mt19937 g(v);
  for (int it = 0; it < 64 && r.lo[0] <= r.hi[0]; ++it) {
    const int64_t x = r.lo[0] + g() % (r.hi[0] - r.lo[0] + 1);
    const int64_t e = r.End(x);
    if (e < r.kInf && (best < 0 || e - x < best)) {
      ++problems;
      fprintf(stderr, "fastils check: vehicle %d break span %lld at %lld\n",
              v, static_cast<long long>(e - x), static_cast<long long>(x));
      best = e - x;
    }
  }
  return best;
}

}  // namespace
