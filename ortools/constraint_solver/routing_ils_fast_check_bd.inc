// Fragment of routing_ils.cc (textual include): ORT_ILS_FAST_CHECK diagnostic
// of RunFastIls, [dot15] interbreak limits (SetBreakDistanceDurationOfVehicle)
// from the model only: an enumeration unlike the fast path's label program.
namespace {

// Places the breaks of a route (index order: skipped if optional, before the
// start, in leg p, after the end; positions non decreasing, several breaks
// per leg allowed) and solves each choice (and each prefix, to prune) as a
// difference system (Bellman-Ford; a negative cycle: no solution):
//   cumul x_p in [lo_p, hi_p]; leg p: x_{p+1} - x_p >= transit_p + the
//   durations of its breaks; break j in leg p: s_j >= x_p + visit_p, s_j +
//   d_j <= x_{p+1}; before the start: s_j + d_j <= x_0; after the end: s_j >=
//   x_end; s_j in [a_j, b_j]; performed breaks in index order: s_j2 >= s_j1
//   + d_j1; cover: the first counted break (d >= the minimum) in the route
//   starts by x_0 + L, each next one by the end of the previous one + L,
//   x_end <= the end of the last one + L (x_0 + L if none).
struct FastIlsCheckBdRoute {
  std::vector<int64_t> lo, hi, tr, sv, a, b, d;
  std::vector<char> opt, el;
  int64_t L = 0;
  int64_t budget = 50000;
  bool exhausted = false;
  std::vector<int> pos;  // -1 skipped, 0 before, p in 1..np-1 leg p-1, np after
  struct E {
    int u, v;
    int64_t w;
  };
  std::vector<E> es;
  std::vector<int64_t> dist;

  bool Solve(int upto, bool full) {
    --budget;
    const int np = lo.size();
    auto X = [](int p) { return 1 + p; };
    auto S = [np](int j) { return 1 + np + j; };
    es.clear();
    auto add = [&](int u, int v, int64_t w) { es.push_back({u, v, w}); };
    std::vector<int64_t> legd(np, 0);
    for (int j = 0; j < upto; ++j) {
      if (pos[j] >= 1 && pos[j] < np) legd[pos[j] - 1] += d[j];
    }
    for (int p = 0; p < np; ++p) {
      add(0, X(p), hi[p]);
      add(X(p), 0, -lo[p]);
      if (p + 1 < np) add(X(p + 1), X(p), -(tr[p] + legd[p]));
    }
    int prev = -1, prevel = -1;
    for (int j = 0; j < upto; ++j) {
      const int q = pos[j];
      if (q < 0) continue;
      add(0, S(j), b[j]);
      add(S(j), 0, -a[j]);
      if (q == 0) {
        add(X(0), S(j), -d[j]);
      } else if (q == np) {
        add(S(j), X(np - 1), 0);
      } else {
        add(S(j), X(q - 1), -sv[q - 1]);
        add(X(q), S(j), -d[j]);
        if (el[j]) {
          if (prevel < 0) {
            add(X(0), S(j), L);
          } else {
            add(S(prevel), S(j), d[prevel] + L);
          }
          prevel = j;
        }
      }
      if (prev >= 0) add(S(j), S(prev), -d[prev]);
      prev = j;
    }
    if (full) {
      if (prevel < 0) {
        add(X(0), X(np - 1), L);
      } else {
        add(S(prevel), X(np - 1), d[prevel] + L);
      }
    }
    const int n = 1 + np + upto;
    dist.assign(n, 0);
    for (int it = 0; it <= n; ++it) {
      bool ch = false;
      for (const E& e : es) {
        if (dist[e.u] + e.w < dist[e.v]) {
          dist[e.v] = dist[e.u] + e.w;
          ch = true;
        }
      }
      if (!ch) return true;
    }
    return false;
  }
  bool Dfs(int j, int minpos) {
    if (budget <= 0) {
      exhausted = true;
      return false;
    }
    const int J = a.size();
    const int np = lo.size();
    if (j == J) return Solve(J, true);
    if (opt[j]) {
      pos[j] = -1;
      if (Dfs(j + 1, minpos)) return true;
    }
    for (int q = minpos; q <= np; ++q) {
      pos[j] = q;
      if (Solve(j + 1, false) && Dfs(j + 1, q)) return true;
      if (exhausted) return false;
    }
    return false;
  }
};

// Fills `c` with the route `route` (indices, start and end excluded) of
// vehicle v and its breaks that may be performed (`ivs`, same order).
void FastIlsCheckBdFill(const RoutingModel& model, const RoutingDimension& td,
                        int v, const std::vector<int64_t>& route,
                        FastIlsCheckBdRoute* c, std::vector<IntervalVar*>* ivs) {
  const auto& rules = td.GetBreakDistanceDurationOfVehicle(v);
  c->L = rules[0].first;
  for (IntervalVar* const iv : td.GetBreakIntervalsOfVehicle(v)) {
    if (!iv->MayBePerformed()) continue;
    ivs->push_back(iv);
    c->a.push_back(iv->StartMin());
    c->b.push_back(iv->StartMax());
    c->d.push_back(iv->DurationMin());
    c->opt.push_back(!iv->MustBePerformed());
    c->el.push_back(iv->DurationMin() >= rules[0].second);
  }
  std::vector<int64_t> path = {model.Start(v)};
  path.insert(path.end(), route.begin(), route.end());
  path.push_back(model.End(v));
  const int64_t cap = td.vehicle_capacities()[v];
  const int ev = td.GetPreTravelEvaluatorOfVehicle(v);
  for (size_t j = 0; j < path.size(); ++j) {
    const IntVar* x = td.CumulVar(path[j]);
    c->lo.push_back(std::max<int64_t>(0, x->Min()));
    c->hi.push_back(std::min(cap, x->Max()));
    if (j + 1 == path.size()) break;
    c->tr.push_back(td.GetTransitValue(path[j], path[j + 1], v));
    c->sv.push_back(ev >= 0 ? model.TransitCallback(ev)(path[j], path[j + 1])
                            : 0);
  }
  c->pos.assign(c->a.size(), -1);
}

// Checks the routes of the vehicles with an interbreak rule; returns their
// number (routes left unchecked by the budget are reported, not counted as
// problems).
int FastIlsCheckBd(const RoutingModel& model, const FastIlsDimensions& dims,
                   const FastIlsResult& result, int& problems) {
  const RoutingDimension* td = dims.time;
  if (td == nullptr || !td->HasBreakConstraints()) return 0;
  int routes = 0;
  for (int v = 0; v < model.vehicles(); ++v) {
    const auto& rules = td->GetBreakDistanceDurationOfVehicle(v);
    if (rules.empty() || result.routes[v].empty()) continue;
    ++routes;
    FastIlsCheckBdRoute c;
    std::vector<IntervalVar*> ivs;
    FastIlsCheckBdFill(model, *td, v, result.routes[v], &c, &ivs);
    const bool ok = c.Dfs(0, 0);
    if (!ok && c.exhausted) {
      fprintf(stderr, "fastils check: vehicle %d break distance unchecked\n",
              v);
    } else if (!ok) {
      ++problems;
      fprintf(stderr, "fastils check: vehicle %d no break distance schedule\n",
              v);
    }
  }
  return routes;
}

}  // namespace

// [dot15] See routing_ils.h. The schedule of the last (successful) solve of
// the enumeration: break j starts at dist[S(j)] - dist[0].
std::vector<std::pair<IntervalVar*, int64_t>> FastIlsBreakHints(
    const RoutingModel& model,
    const std::vector<std::vector<int64_t>>& routes) {
  std::vector<std::pair<IntervalVar*, int64_t>> hints;
  for (const RoutingDimension* td : model.GetDimensions()) {
    if (!td->HasBreakConstraints()) continue;
    const int nv = std::min<int>(model.vehicles(), routes.size());
    for (int v = 0; v < nv; ++v) {
      if (td->GetBreakDistanceDurationOfVehicle(v).empty()) continue;
      FastIlsCheckBdRoute c;
      std::vector<IntervalVar*> ivs;
      FastIlsCheckBdFill(model, *td, v, routes[v], &c, &ivs);
      if (ivs.empty() || !c.Dfs(0, 0)) continue;
      const int np = c.lo.size();
      for (size_t j = 0; j < ivs.size(); ++j) {
        if (c.pos[j] < 0) continue;
        hints.push_back({ivs[j], c.dist[1 + np + j] - c.dist[0]});
      }
    }
  }
  return hints;
}
