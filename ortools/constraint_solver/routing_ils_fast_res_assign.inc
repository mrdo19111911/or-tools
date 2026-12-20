// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [merge22]
// repair search of the shared resources (routing_ils_fast_res_search.inc).
// Cost of the routes that need a resource = min-cost assignment of the
// routes to the resource classes (each class holds n[c] routes; a "none"
// class holds any number at kFastIlsResMaxViol each), where a route costs,
// in a class, the time by which it misses the class (lateness at the visits
// included, capped). It is 0 iff every route gets a distinct resource, and
// unlike a penalty on the routes of a Hall witness only, it points each
// route at the class it should move to (a full class pushes its worst
// route out), so the search does not stall on a plateau.
 private:
  // Time by which the route of v (ResScan values) misses class c.
  int64_t ResViolC(int v, int64_t e_end, int64_t total, int64_t latest,
                   int c) const {
    const FastIlsRes& r = d_.res;
    if (!(r.vmask[v] >> c & 1)) return kFastIlsResMaxViol;
    const int64_t d = std::max(r.t0[v], r.s_lo[c]);
    const int64_t end =
        std::max(std::max(e_end, d + total), std::max(r.emin[v], r.e_lo[c]));
    const int64_t x =
        std::max<int64_t>(0, d - std::min(std::min(r.smax[v], r.s_hi[c]), latest)) +
        std::max<int64_t>(0, end - std::min(r.t1[v], r.e_hi[c]));
    return std::min(x, kFastIlsResMaxViol);
  }

  // Min-cost assignment (successive shortest paths on the classes: k real
  // classes + "none" = k, unbounded). Routes: vehicles that need a resource
  // and have a route in the candidate state.
  int64_t ResAssignCost() {
    const int k = d_.res.k;
    const int nc = k + 1;
    std::vector<int64_t>& cost = ra_cost_;  // route x class
    std::vector<int>& cls = ra_cls_;        // route -> class
    cost.clear();
    int nr = 0;
    for (int v = 0; v < d_.num_vehicles; ++v) {
      if (!d_.res.need[v] || seq_[v].empty()) continue;
      int64_t e, total, latest;
      const int64_t late = ResScan(v, true, &e, &total, &latest);
      for (int c = 0; c < k; ++c) {
        cost.push_back(std::min(kFastIlsResMaxViol,
                                late + ResViolC(v, e, total, latest, c)));
      }
      cost.push_back(kFastIlsResMaxViol);  // "none"
      ++nr;
    }
    cls.assign(nr, -1);
    ra_left_.assign(d_.res.n.begin(), d_.res.n.end());
    ra_left_.push_back(nr);  // "none" never fills
    int64_t sum = 0;
    std::vector<int64_t>& dist = ra_dist_;
    std::vector<int>& via = ra_via_;  // route moved into the class
    std::vector<int>& from = ra_from_;
    for (int r = 0; r < nr; ++r) {
      // Bellman-Ford on the classes from the new route r.
      dist.assign(nc, kFastIlsResInf);
      via.assign(nc, -1);
      from.assign(nc, -1);
      for (int c = 0; c < nc; ++c) {
        dist[c] = cost[r * nc + c];
        via[c] = r;
      }
      for (int it = 0; it < nc; ++it) {
        bool changed = false;
        for (int q = 0; q < r; ++q) {  // route q leaves cls[q] for c
          const int a = cls[q];
          if (dist[a] >= kFastIlsResInf) continue;
          for (int c = 0; c < nc; ++c) {
            if (c == a) continue;
            const int64_t nd = dist[a] + cost[q * nc + c] - cost[q * nc + a];
            if (nd < dist[c]) {
              dist[c] = nd;
              via[c] = q;
              from[c] = a;
              changed = true;
            }
          }
        }
        if (!changed) break;
      }
      int best = k;  // "none" always has room
      for (int c = 0; c < k; ++c) {
        if (ra_left_[c] > 0 && dist[c] < dist[best]) best = c;
      }
      sum += dist[best];
      --ra_left_[best];
      // Moves along the path, back from `best` (each class at most once).
      for (int c = best, guard = 0; c >= 0 && guard <= nc; ++guard) {
        const int q = via[c];
        const int prev = q == r ? -1 : from[c];
        cls[q] = c;
        c = prev;
      }
    }
    return sum;
  }

  std::vector<int64_t> ra_cost_, ra_dist_;
  std::vector<int> ra_cls_, ra_left_, ra_via_, ra_from_;
