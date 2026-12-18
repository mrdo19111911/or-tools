// Fragment of routing_ils.cc (textual include): ORT_ILS_FAST_CHECK diagnostic
// of RunFastIls: [dot18] route time cost with driver breaks and soft upper
// bounds (wage x duration + lateness), from the model only (not
// FastIlsBrkLate).
namespace {

// Lowest wage x (end - x) + lateness with the start cumul x (kInf: none),
// same schedule rules as FastIlsCheckBrkRoute::End. For each node and number
// of breaks taken, the Pareto set of (cumul, lateness so far): the rest of
// the route only gets worse with a later cumul. ub: span upper bound;
// ends (if given) gets the end cumuls found, whatever ub.
int64_t FastIlsCheckBrkLateAt(const FastIlsCheckBrkRoute& r,
                              const std::vector<int64_t>& soft,
                              const std::vector<int64_t>& coef, int64_t wage,
                              int64_t ub, int64_t x,
                              std::vector<int64_t>* ends = nullptr) {
  using Front = std::vector<std::pair<int64_t, int64_t>>;
  const int64_t kInf = r.kInf;
  const int nb = r.a.size();
  const int np = r.path.size();
  if (x < r.lo[0] || x > r.hi[0]) return kInf;
  auto late = [&](int j, int64_t c) {
    return coef[j] * std::max<int64_t>(0, c - soft[j]);
  };
  auto add = [](Front& f, int64_t c, int64_t z) {
    for (const auto& [c2, z2] : f) {
      if (c2 <= c && z2 <= z) return;
    }
    f.erase(std::remove_if(f.begin(), f.end(),
                           [&](const std::pair<int64_t, int64_t>& e) {
                             return c <= e.first && z <= e.second;
                           }),
            f.end());
    f.push_back({c, z});
  };
  std::vector<Front> cur(nb + 1), nxt(nb + 1);
  for (int k = 0; k <= nb; ++k) {
    if (r.Chain(0, k, std::numeric_limits<int64_t>::min() / 4) <= x &&
        (k == nb || x + r.sv[0] <= r.b[k])) {
      cur[k].push_back({x, late(0, x)});
    }
  }
  for (int j = 0; j + 1 < np; ++j) {
    for (Front& f : nxt) f.clear();
    const bool last = j + 2 == np;
    for (int k = 0; k <= nb; ++k) {
      for (const auto& [s, z] : cur[k]) {
        int64_t t = s + r.sv[j], rest = 0;
        for (int m = 0; k + m <= nb; ++m) {
          if (m > 0) {
            const int bi = k + m - 1;
            const int64_t sb = std::max(t, r.a[bi]);
            if (sb > r.b[bi]) break;
            t = sb + r.d[bi];
            rest += r.d[bi];
          }
          const int kk = k + m;
          const int64_t c = std::max({s + r.tr[j] + rest, t, r.lo[j + 1]});
          if (c > r.hi[j + 1]) continue;
          if (last ? r.Chain(kk, nb, c) >= kInf
                   : kk < nb && c + r.sv[j + 1] > r.b[kk]) {
            continue;
          }
          if (last && ends != nullptr) ends->push_back(c);
          if (last && c - x > ub) continue;
          add(nxt[kk], c, z + late(j + 1, c));
        }
      }
    }
    cur.swap(nxt);
  }
  int64_t best = kInf;
  for (const Front& f : cur) {
    for (const auto& [c, z] : f) best = std::min(best, wage * (c - x) + z);
  }
  return best;
}

// Lowest wage x duration + lateness of the route path (start, visits...,
// end) of vehicle v with its breaks, -1 if none: over the starts of
// FastIlsCheckBrkXs with the soft bounds as more bounds, and end - ub for
// the ends found there (span limit); random starts cross-check.
int64_t FastIlsCheckBrkCost(const RoutingModel& model,
                            const RoutingDimension* td, int v,
                            const std::vector<int64_t>& path, int64_t wage,
                            int& problems) {
  FastIlsCheckBrkRoute r;
  FastIlsCheckBrkBuild(model, td, v, path, r);
  const int np = path.size();
  std::vector<int64_t> soft(np, r.kInf), coef(np, 0), extra;
  for (int j = 0; j < np; ++j) {
    if (!td->HasCumulVarSoftUpperBound(path[j])) continue;
    soft[j] = td->GetCumulVarSoftUpperBound(path[j]);
    coef[j] = td->GetCumulVarSoftUpperBoundCoefficient(path[j]);
    extra.push_back(soft[j]);
  }
  const int64_t ub = td->GetSpanUpperBoundForVehicle(v);
  int64_t best = r.kInf;
  std::vector<int64_t> ends;
  for (const int64_t x : FastIlsCheckBrkXs(r, extra)) {
    best = std::min(best,
                    FastIlsCheckBrkLateAt(r, soft, coef, wage, ub, x, &ends));
  }
  std::sort(ends.begin(), ends.end());
  ends.erase(std::unique(ends.begin(), ends.end()), ends.end());
  for (const int64_t e : ends) {
    for (int64_t dx = -1; dx <= 1 && ub < r.kInf; ++dx) {
      best = std::min(
          best, FastIlsCheckBrkLateAt(r, soft, coef, wage, ub, e - ub + dx));
    }
  }
  std::mt19937 g(v);
  for (int it = 0; it < 64 && r.lo[0] <= r.hi[0]; ++it) {
    const int64_t x = r.lo[0] + g() % (r.hi[0] - r.lo[0] + 1);
    const int64_t c = FastIlsCheckBrkLateAt(r, soft, coef, wage, ub, x);
    if (c < best) {
      ++problems;
      fprintf(stderr, "fastils check: vehicle %d break late cost %lld at %lld\n",
              v, static_cast<long long>(c), static_cast<long long>(x));
      best = c;
    }
  }
  return best < r.kInf ? best : -1;
}

}  // namespace
