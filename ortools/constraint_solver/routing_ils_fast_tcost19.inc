// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot19]
// time costs with early arrival, start / end soft bounds, overtime, waiting
// limits and waiting cost (FastIlsData::has_x19). Cost of a unit of waiting:
// a = wage[w] (span + slack cost coefficients; the span coefficient x
// transit part is in the arc costs). Infeasible routes: bad, cost kTcBad.
  static constexpr int64_t kTcBad = int64_t{1} << 50;
  // Without costs decreasing in a visit / end time (!has_early): the start
  // cumul x parametrizes the schedules (as TimeCostOf). lo_k, the earliest
  // feasible start of position k, folds the waiting limits and the end min
  // into the windows (lo_k = max(open_k, lo_{k+1} - transit_k - wmax_k)), so
  // the earliest schedule from x starts k at P_k + max(x, M_k), M_k = max_{j
  // <= k} (lo_j - P_j) (feasible iff M_k <= close_k - P_k), and its cost
  //   f(x) = a max(0, M - x) + o max(0, P + max(0, M - x) - B)
  //          + sum_k late_k (max(x, c_k) - sigma_k) + start soft bounds of x
  // (the end soft upper bound is one more late term) is convex piecewise
  // linear: its minimum is the first kink where the slope gets >= 0, among
  // the decreasing kinks (M, a), (min(M, M + P - B), o), (s_lo, s_loc) and
  // the increasing ones left of the last decreasing kink; then clamped to
  // the feasible departures [lo_0 (and M + P - sub), hi]. O(len) plus a
  // sort of the few kinks. With has_early: TimeCostDp.
  TimeCost TimeCost19(const int* s, int len, int w) const {
    TimeCost r;
    if (len == 0) return r;
    if (d_.has_early) return TimeCostDp(s, len, w);
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    const int64_t* open = d_.open.data();
    const int64_t* close = d_.close.data();
    const bool wm = d_.has_wmax;
    int64_t* lo = t19_lo_.data();
    if (wm) {  // backward earliest feasible starts
      lo[len + 1] = d_.emin[w];
      int next = 0;
      for (int k = len; k >= 1; --k) {
        const int c = s[k - 1];
        const int64_t wx = d_.wmax[c];
        lo[k] = wx >= kFastIlsInfinity
                    ? open[c]
                    : std::max(open[c], lo[k + 1] - tt[c * n + next] - wx);
        next = c;
      }
      const int64_t w0 = d_.wmax0[w];
      lo[0] = w0 >= kFastIlsInfinity
                  ? d_.tstart[w]
                  : std::max(d_.tstart[w], lo[1] - tt[next] - w0);
    }
    int64_t* bc = t19_c_.data();
    int64_t* bs = t19_s_.data();
    int64_t* bl = t19_l_.data();
    int nb = 0;
    int64_t p = 0;
    int64_t mk = std::numeric_limits<int64_t>::min() / 2;
    int64_t hi = d_.tsmax[w];
    bool bad = false;
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      const int c = s[k];
      p += tt[prev * n + c];
      mk = std::max(mk, (wm ? lo[k + 1] : open[c]) - p);
      bad |= mk > close[c] - p;
      hi = std::min(hi, close[c] - p);
      if (d_.late[c] > 0) {
        bs[nb] = d_.soft[c] - p;
        bc[nb] = std::max(bs[nb], mk);
        bl[nb++] = d_.late[c];
      }
      prev = c;
    }
    p += tt[prev * n];
    mk = std::max(mk, (wm ? lo[len + 1] : d_.emin[w]) - p);
    bad |= mk > d_.tend[w] - p;
    hi = std::min(hi, d_.tend[w] - p);
    if (d_.e_upc[w] > 0) {
      bs[nb] = d_.e_up[w] - p;
      bc[nb] = std::max(bs[nb], mk);
      bl[nb++] = d_.e_upc[w];
    }
    int64_t xlo = wm ? lo[0] : d_.tstart[w];
    if (SubOn(w)) xlo = std::max(xlo, mk + p - d_.sub[w]);
    bad |= xlo > hi;
    r.wlo = wm ? kFastIlsInfinity : std::max<int64_t>(0, mk - d_.tstart[w]);
    if (bad) {
      r.bad = true;
      r.cost = kTcBad;
      return r;
    }
    const int64_t a = d_.wage[w], o = d_.ot_c[w], B = d_.ot_b[w];
    // Kinks: decreasing ones first (dmax: the last of them).
    int64_t* kp = t19_kp_.data();
    int64_t* kw = t19_kw_.data();
    int nk = 0;
    int64_t slope = 0, dmax = std::numeric_limits<int64_t>::min();
    auto dec = [&](int64_t pos, int64_t wt) {
      if (wt <= 0) return;
      kp[nk] = pos;
      kw[nk++] = wt;
      slope -= wt;
      dmax = std::max(dmax, pos);
    };
    dec(mk, a);
    dec(std::min(mk, mk + p - B), o);
    dec(d_.s_lo[w], d_.s_loc[w]);
    int64_t x = xlo;
    if (nk > 0) {
      for (int k = 0; k < nb; ++k) {
        if (bc[k] < dmax) {
          kp[nk] = bc[k];
          kw[nk++] = bl[k];
        }
      }
      if (d_.s_upc[w] > 0 && d_.s_up[w] < dmax) {
        kp[nk] = d_.s_up[w];
        kw[nk++] = d_.s_upc[w];
      }
      for (int i = 1; i < nk; ++i) {  // insertion sort by position
        const int64_t pi = kp[i], wi = kw[i];
        int j = i - 1;
        for (; j >= 0 && kp[j] > pi; --j) {
          kp[j + 1] = kp[j];
          kw[j + 1] = kw[j];
        }
        kp[j + 1] = pi;
        kw[j + 1] = wi;
      }
      for (int i = 0; i < nk; ++i) {
        slope += kw[i];
        if (slope >= 0) {
          x = kp[i];
          break;
        }
      }
      x = std::min(std::max(x, xlo), hi);
    }
    const int64_t wait = std::max<int64_t>(0, mk - x);
    int64_t cost = a * wait + o * std::max<int64_t>(0, p + wait - B) +
                   d_.s_upc[w] * std::max<int64_t>(0, x - d_.s_up[w]) +
                   d_.s_loc[w] * std::max<int64_t>(0, d_.s_lo[w] - x);
    for (int k = 0; k < nb; ++k) cost += bl[k] * (std::max(x, bc[k]) - bs[k]);
    r.cost = cost;
    return r;
  }
  // With costs decreasing in a visit / end time (soft lower bounds; then no
  // overtime nor duration limit): exact dynamic program over the positions,
  // F_k(t) the cheapest cost of the route up to position k started at t,
  // kept as a convex piecewise linear function (FastIlsSlope):
  //   F_0(t) = start soft bounds - a t on [tstart, tsmax],
  //   F_k(t) = min over the waiting in [0, wmax] of F_{k-1}(t - transit -
  //            waiting) + early / late costs of k on [open_k, close_k],
  //   cost = min_E F_end(E) + a E - a P.
  // O(len log len); no bound from the waiting (wlo infinite).
  TimeCost TimeCostDp(const int* s, int len, int w) const {
    TimeCost r;
    r.wlo = kFastIlsInfinity;
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    const int64_t a = d_.wage[w];
    const bool wm = d_.has_wmax;
    FastIlsSlope& f = slope_;
    f.Reset();
    f.ClampLo(d_.tstart[w]);
    f.ClampHi(std::min(d_.tsmax[w], d_.tend[w]));
    if (d_.s_loc[w] > 0) f.AddEarly(d_.s_lo[w], d_.s_loc[w]);
    if (d_.s_upc[w] > 0) f.AddLate(d_.s_up[w], d_.s_upc[w]);
    if (a > 0) f.AddLinear(-a);
    int64_t wx = wm ? d_.wmax0[w] : kFastIlsInfinity;
    int64_t p = 0;
    int prev = 0;
    for (int k = 0; k < len && !f.Bad(); ++k) {
      const int c = s[k];
      const int64_t d = tt[prev * n + c];
      p += d;
      f.Shift(d, wx, kFastIlsInfinity);
      f.ClampLo(d_.open[c]);
      f.ClampHi(d_.close[c]);
      if (d_.early[c] > 0) f.AddEarly(d_.elo[c], d_.early[c]);
      if (d_.late[c] > 0) f.AddLate(d_.soft[c], d_.late[c]);
      wx = wm ? d_.wmax[c] : kFastIlsInfinity;
      prev = c;
    }
    const int64_t d = tt[prev * n];
    p += d;
    f.Shift(d, wx, kFastIlsInfinity);
    f.ClampLo(d_.emin[w]);
    f.ClampHi(d_.tend[w]);
    if (d_.e_loc[w] > 0) f.AddEarly(d_.e_lo[w], d_.e_loc[w]);
    if (d_.e_upc[w] > 0) f.AddLate(d_.e_up[w], d_.e_upc[w]);
    if (a > 0) f.AddLinear(a);
    if (f.Bad()) {
      r.bad = true;
      r.cost = kTcBad;
      return r;
    }
    r.cost = f.Min() - a * p;
    return r;
  }
