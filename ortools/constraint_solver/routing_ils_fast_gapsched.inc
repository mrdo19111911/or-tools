// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot17]
// time costs and route durations with multi-interval windows (gaps).
  //
  // Cheapest departure x in [lo, hi] of a route seen as single windows
  // (TimeCostOf): mk = max_k (open_k - P_k), p the route transit, the
  // visits late before mk in bc / bs / bl (nb of them). With a duration
  // limit, x >= mk + p - sub[w] (span p + max(x, mk) - x <= sub[w]); f being
  // convex the best feasible x is the clamped one. Returns the time cost.
  ORT_FAST_INLINE int64_t DepartureCost(int64_t mk, int64_t p, int64_t lo,
                                        int64_t hi, int64_t* bc, int64_t* bs,
                                        int64_t* bl, int nb, int w) const {
    const int64_t wage = d_.wage[w];
    int64_t x = lo;
    if (wage > 0) {
      // q: smallest c_k (< mk) with cumulated late >= wage.
      int64_t q = mk;
      int64_t total = 0;
      int nq = 0;
      for (int k = 0; k < nb; ++k) {
        if (bc[k] < mk) {
          total += bl[k];
          // Compact the candidates at the front (bs is not needed for them).
          std::swap(bc[nq], bc[k]);
          std::swap(bs[nq], bs[k]);
          std::swap(bl[nq], bl[k]);
          ++nq;
        }
      }
      if (total >= wage) {
        // Insertion sort by c of the (few) candidates, then accumulate.
        for (int a = 1; a < nq; ++a) {
          const int64_t kc = bc[a], ks = bs[a], kl = bl[a];
          int b = a - 1;
          while (b >= 0 && bc[b] > kc) {
            bc[b + 1] = bc[b];
            bs[b + 1] = bs[b];
            bl[b + 1] = bl[b];
            --b;
          }
          bc[b + 1] = kc;
          bs[b + 1] = ks;
          bl[b + 1] = kl;
        }
        int64_t acc = 0;
        for (int a = 0; a < nq; ++a) {
          acc += bl[a];
          if (acc >= wage) {
            q = bc[a];
            break;
          }
        }
      }
      x = std::min(mk, q);
    }
    x = std::min(x, std::max(lo, hi));
    x = std::max(x, lo);
    // [dot17] Duration limit: the span p + max(x, mk) - x <= sub[w] needs x
    // >= mk + p - sub[w]; f being convex, the best feasible x is the clamp.
    if (SubOn(w)) {
      const int64_t lo2 = mk + p - d_.sub[w];
      if (lo2 > x && lo2 <= hi) x = lo2;
    }
    int64_t cost = wage * std::max<int64_t>(0, mk - x);
    for (int k = 0; k < nb; ++k) cost += bl[k] * (std::max(x, bc[k]) - bs[k]);
    return cost;
  }
  bool RouteHasGap(const int* s, int len) const {
    for (int k = 0; k < len; ++k) {
      if (d_.Gaps(s[k])) return true;
    }
    return false;
  }
  // Window [first, second] of c holding t (a start time of c: Up(c, .)).
  std::pair<int64_t, int64_t> GapRun(int c, int64_t t) const {
    for (int i = d_.ivb[c]; i < d_.ivb[c + 1]; ++i) {
      if (t <= d_.iv[i].second) return d_.iv[i];
    }
    return {d_.open[c], d_.close[c]};
  }
  // Departure regions of the visits s served by w. From x, the earliest
  // schedule (Up at every visit) puts visit k in window [a_k, b_k]; while x
  // <= xb = min_k (b_k - P_k) (and the end, latest departure bounds) every
  // visit stays in its window, so on [x, xb] the route is a route of single
  // windows [a_k, b_k] (DepartureCost; shortest duration at xb: p +
  // max(0, mk - xb)). The next region starts at xb + 1; the schedule only
  // grows with x, so the first infeasible departure ends the scan. Each
  // region moves a visit to a later window: O(len x windows). cost: the
  // cheapest region cost (bc != nullptr; with a duration limit, regions
  // meeting it only), or the cost of the earliest schedule if none; span:
  // the shortest duration (kFastIlsInfinity: no feasible departure).
  struct GapRes {
    int64_t cost = kFastIlsInfinity;
    int64_t span = kFastIlsInfinity;
  };
  ORT_FAST_COLD GapRes GapScan(const int* s, int len, int w, int64_t* bc,
                               int64_t* bs, int64_t* bl) const {
    GapRes r;
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    const bool tc = bc != nullptr;
    const bool sub = SubOn(w);
    int64_t hd = tc ? d_.tsmax[w] : kFastIlsInfinity;
    if (sub) hd = std::min(hd, d_.sdep[w]);
    int64_t fallback = 0;
    for (int64_t x = d_.tstart[w]; x <= hd;) {
      int64_t t = x, p = 0, late = 0, hr = hd;
      int64_t mk = std::numeric_limits<int64_t>::min() / 2;
      int nb = 0, prev = 0;
      bool bad = false;
      for (int k = 0; k < len && !bad; ++k) {
        const int c = s[k];
        p += tt[prev * n + c];
        t = d_.Up(c, std::max(t + tt[prev * n + c], d_.open[c]));
        bad = t > d_.close[c];
        const std::pair<int64_t, int64_t> ab = GapRun(c, t);
        mk = std::max(mk, ab.first - p);
        hr = std::min(hr, ab.second - p);
        if (tc && d_.late[c] > 0) {
          const int64_t sig = d_.soft[c] - p;
          bc[nb] = std::max(sig, mk);
          bs[nb] = sig;
          bl[nb] = d_.late[c];
          ++nb;
          late += d_.late[c] * std::max<int64_t>(0, t - d_.soft[c]);
        }
        prev = c;
      }
      if (!bad) {
        p += tt[prev * n];
        t += tt[prev * n];
        bad = t > d_.tend[w];
        hr = std::min(hr, d_.tend[w] - p);
      }
      if (tc && x == d_.tstart[w]) fallback = d_.wage[w] * (t - x - p) + late;
      if (bad || hr < x) break;
      const int64_t span = p + std::max<int64_t>(0, mk - hr);
      r.span = std::min(r.span, span);
      if (tc && (!sub || span <= d_.sub[w])) {
        r.cost = std::min(r.cost, DepartureCost(mk, p, x, hr, bc, bs, bl, nb, w));
      }
      x = hr + 1;
    }
    if (tc && r.cost >= kFastIlsInfinity) r.cost = fallback;
    return r;
  }
  // Time cost of a route with gaps (TimeCostOf): the waiting is not
  // monotone in the departure, so no bound from it (wlo infinite).
  TimeCost GapTimeCost(const int* s, int len, int w) {
    TimeCost r;
    r.cost = GapScan(s, len, w, tc_c_.data(), tc_s_.data(), tc_l_.data()).cost;
    r.wlo = kFastIlsInfinity;
    return r;
  }
  // Shortest duration of the visits s served by w (has gaps).
  int64_t GapSpan(const int* s, int len, int w) const {
    return GapScan(s, len, w, nullptr, nullptr, nullptr).span;
  }
