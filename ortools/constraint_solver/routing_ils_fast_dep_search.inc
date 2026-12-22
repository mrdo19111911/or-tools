// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d23d]:
// load-dependent transits (FastIlsData::dep, routing_ils_fast_dep_data.inc)
// in the search. Included after routing_ils_fast_members.inc (dep_on_ reads
// d_). Every entry point is guarded by dep_on_ at its call site.
//
// When dep_on_, ComputeTimes (-> DepTimes) gives for route s on vehicle w,
// P = len + 2 positions (0: start, len + 1: end):
//   es[0, P): exact earliest start times under the current loads;
//   ls[0, P): latest start times with each later arc at its smallest extra
//             time over the loads it may get from an insertion (current load
//             + [0, room], room from DepRmax): exact for non-decreasing f;
//   ls[P, 2P): load at each position (0 at the start);
//   ls[2P, 3P): latest start times with each later arc at its largest extra
//             time over the loads it may get (current + [0, room]), or
//             kDepNone where that is below open (sufficient bound).
// The fixed-time O(1) checks against es / ls stay necessary conditions (the
// matrices hold the smallest extra times); DepInsAt adds the exact check of
// one insertion: O(1) when the bounds decide, a forward pass otherwise. Moves
// the O(1) checks miss are caught by tbad_ after the recreate.
  const bool dep_on_ = d_.dep.on;
  std::vector<char> dep_one_;  // per (vehicle class, visit): 0 unknown
  static constexpr int64_t kDepNone = std::numeric_limits<int64_t>::min() / 4;
  // Largest capacity of the base dimension per time class: the room of the
  // bounds, the same for every vehicle of the class (SameTimes shares es /
  // ls between such vehicles; their own capacity checks stay elsewhere).
  mutable std::vector<int64_t> dep_rmax_;
  int64_t DepRmax(int tc) const {
    if (dep_rmax_.empty()) {
      const FastIlsDepData& D = d_.dep;
      for (size_t v = 0; v < d_.time_class.size(); ++v) {
        const size_t c = d_.time_class[v];
        if (dep_rmax_.size() <= c) dep_rmax_.resize(c + 1, 0);
        dep_rmax_[c] = std::max(dep_rmax_[c], d_.capacity[v * D.nd + D.k]);
      }
    }
    return dep_rmax_[tc];
  }

  // ComputeTimes: see above (es / ls already sized len + 2); returns true if
  // a window is violated.
  bool DepTimes(const std::vector<int>& s, int w, std::vector<int64_t>* es_out,
                std::vector<int64_t>* ls_out) const {
    if (DepCsOn()) {  // [fix4]
      const bool r = DepTimesCs(s, w, es_out, ls_out);
      if (dep_cs_chk_) [[unlikely]] DepCsCheck(s, w, *es_out, *ls_out, r);
      return r;
    }
    const FastIlsDepData& D = d_.dep;
    const int len = s.size();
    const int P = len + 2;
    const int n = d_.m + 1;
    const int tc = d_.time_class[w];
    const int64_t* tt = d_.Tt(tc);
    ls_out->resize(3 * P);
    int64_t* es = es_out->data();
    int64_t* ls = ls_out->data();
    int64_t* lp = ls + P;
    int64_t* hi = ls + 2 * P;
    bool bad = false;
    int64_t t = d_.tstart[w];
    es[0] = t;
    lp[0] = 0;
    int64_t load = D.sd[w];
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      const int c = s[k];
      t = std::max(t + tt[prev * n + c] + D.G(D.Id(tc, prev, c), lp[k]),
                   d_.open[c]);
      bad |= t > d_.close[c];
      es[k + 1] = t;
      lp[k + 1] = load;
      load += d_.demand[static_cast<size_t>(c) * D.nd + D.k];
      prev = c;
    }
    t += tt[prev * n] + D.G(D.Id(tc, prev, 0), lp[len]);
    es[len + 1] = t;
    lp[len + 1] = load;
    bad |= t > d_.tend[w];
    const int64_t room = std::max<int64_t>(0, DepRmax(tc) - (load - D.sd[w]));
    int64_t tl = d_.tend[w], th = tl;
    ls[len + 1] = tl;
    hi[len + 1] = th;
    int next = 0;
    for (int k = len - 1; k >= 0; --k) {
      const int c = s[k];
      const size_t id = D.Id(tc, c, next);
      const int64_t base = tt[c * n + next];
      tl = std::min(tl - base - D.GLo(id, lp[k + 1], room), d_.close[c]);
      th = std::min(th - base - D.GHi(id, lp[k + 1], room), d_.close[c]);
      // A start cannot be earlier than open: hi below it admits none (the
      // bound must stay sufficient for an arrival before open).
      if (th < d_.open[c]) th = kDepNone;
      ls[k + 1] = tl;
      hi[k + 1] = th;
      next = c;
    }
    ls[0] = tl - tt[next];
    hi[0] = th - tt[next];
    return bad;
  }

  // TimeFits: visits s[0..len) feasible on vehicle w.
  bool DepFits(const int* s, int len, int w) const {
    const FastIlsDepData& D = d_.dep;
    const int n = d_.m + 1;
    const int tc = d_.time_class[w];
    const int64_t* tt = d_.Tt(tc);
    int64_t t = d_.tstart[w];
    int64_t at = 0, load = D.sd[w];
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      const int c = s[k];
      t = std::max(t + tt[prev * n + c] + D.G(D.Id(tc, prev, c), at),
                   d_.open[c]);
      if (t > d_.close[c]) return false;
      at = load;
      load += d_.demand[static_cast<size_t>(c) * D.nd + D.k];
      prev = c;
    }
    t += tt[prev * n] + D.G(D.Id(tc, prev, 0), at);
    return t <= d_.tend[w];
  }

  // Route {c} on vehicle v, cached per vehicle class (identical vehicles:
  // same time class, hence same start demand and functions).
  bool DepFits1(int v, int c) {
    const size_t n = d_.m + 1;
    if (dep_one_.empty()) dep_one_.assign(static_cast<size_t>(num_classes_) * n, 0);
    char& x = dep_one_[static_cast<size_t>(d_.vehicle_class[v]) * n + c];
    if (x == 0) x = DepFits(&c, 1, v) ? 1 : 2;
    return x == 1;
  }

  // Single insertion of c before s[i] on route s of vehicle w (es / ls its
  // tables from ComputeTimes), after the fixed-time O(1) check passed.
  bool DepInsAt(const std::vector<int>& s, int w, const int64_t* es,
                const int64_t* ls, int i, int c) const {
    if (dep_cs_st_ == 1) return DepInsAtCs(s, w, es, ls, i, c);  // [fix4]
    const FastIlsDepData& D = d_.dep;
    const int len = s.size();
    const int P = len + 2;
    const int n = d_.m + 1;
    const int tc = d_.time_class[w];
    const int64_t* tt = d_.Tt(tc);
    const int64_t* lp = ls + P;
    const int prev = i > 0 ? s[i - 1] : 0;
    const int next = i < len ? s[i] : 0;
    const size_t a1 = D.Id(tc, prev, c), a2 = D.Id(tc, c, next);
    // The sufficient bound ls[2P, 3P) holds for a demand q within room.
    const int64_t q = d_.demand[static_cast<size_t>(c) * D.nd + D.k];
    const bool in_room = q <= DepRmax(tc) - (lp[len + 1] - D.sd[w]);
    // Sufficient check without function calls: both new arcs at their
    // largest extra time.
    const int64_t eu = std::max(d_.open[c], es[i] + tt[prev * n + c] + D.Mx(a1));
    if (in_room && eu <= d_.close[c] &&
        eu + tt[c * n + next] + D.Mx(a2) <= ls[2 * P + i + 1]) {
      return true;
    }
    const int64_t ec =
        std::max(d_.open[c], es[i] + tt[prev * n + c] +
                                 D.G(a1, lp[i]));
    if (ec > d_.close[c]) return false;
    int64_t t = ec + tt[c * n + next] + D.G(a2, lp[i + 1]);
    if (t > ls[i + 1]) return false;
    // Undecided: exact pass from next with the loads raised by q, stopped
    // once the sufficient bound decides.
    for (int k = i; k < len; ++k) {
      const int a = s[k];
      if (in_room && t <= ls[2 * P + k + 1]) return true;
      t = std::max(t, d_.open[a]);
      if (t > d_.close[a]) return false;
      const int b = k + 1 < len ? s[k + 1] : 0;
      t += tt[a * n + b] + D.G(D.Id(tc, a, b), lp[k + 1] + q);
    }
    return t <= d_.tend[w];
  }

#include "ortools/constraint_solver/routing_ils_fast_dep_fleet.inc"  // [d23d]
#include "ortools/constraint_solver/routing_ils_fast_dep_cs.inc"  // [fix4]
