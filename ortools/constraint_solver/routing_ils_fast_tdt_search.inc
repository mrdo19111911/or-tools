// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d22a]:
// time-dependent transits (FastIlsData::tdt, routing_ils_fast_tdt_data.inc)
// in the search. Must be included after routing_ils_fast_members.inc
// (tdt_on_ reads d_). Every entry point is guarded by tdt_on_ at its call
// site (one branch when the model has none).
//
// Invariant when tdt_on_: es_[v] / ls_[v] are the exact earliest / latest
// start times of route v under the time-dependent transits (ComputeTimes ->
// TdtTimes). The arrival A(t) = t + fixed + f(t) never decreases (FIFO), so
// earliest times propagate forward and latest ones backward (LatestDep), and
// one insertion is checked in O(log K) (TdtInsAt) once the fixed-time O(1)
// check passed (f >= 0: that check is necessary, not sufficient). Moves the
// O(1) checks miss are caught by tbad_ after the recreate (ComputeTimes).
  const bool tdt_on_ = d_.tdt.on;
  std::vector<char> tdt_one_;  // per (vehicle class, visit): 0 unknown

  // ComputeTimes: exact earliest / latest times of route s on vehicle w
  // (es / ls already sized len + 2); returns true if a window is violated.
  bool TdtTimes(const std::vector<int>& s, int w, std::vector<int64_t>* es_out,
                std::vector<int64_t>* ls_out) const {
    const FastIlsTdtData& T = d_.tdt;
    const int len = s.size();
    const int n = d_.m + 1;
    const int tc = d_.time_class[w];
    const int64_t* tt = d_.Tt(tc);
    int64_t* es = es_out->data();
    int64_t* ls = ls_out->data();
    bool bad = false;
    int64_t t = d_.tstart[w];
    es[0] = t;
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      const int c = s[k];
      t = std::max(T.Arr(T.Id(tc, prev, c), tt[prev * n + c], t), d_.open[c]);
      bad |= t > d_.close[c];
      es[k + 1] = t;
      prev = c;
    }
    t = T.Arr(T.Id(tc, prev, 0), tt[prev * n], t);
    es[len + 1] = t;
    bad |= t > d_.tend[w];
    t = d_.tend[w];
    ls[len + 1] = t;
    int next = 0;
    for (int k = len - 1; k >= 0; --k) {
      const int c = s[k];
      t = std::min(T.LatestDep(T.Id(tc, c, next), tt[c * n + next], t),
                   d_.close[c]);
      ls[k + 1] = t;
      next = c;
    }
    ls[0] = T.LatestDep(T.Id(tc, 0, next), tt[next], t);
    return bad;
  }

  // TimeFits: visits s[0..len) feasible on vehicle w.
  bool TdtFits(const int* s, int len, int w) const {
    const FastIlsTdtData& T = d_.tdt;
    const int n = d_.m + 1;
    const int tc = d_.time_class[w];
    const int64_t* tt = d_.Tt(tc);
    int64_t t = d_.tstart[w];
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      const int c = s[k];
      t = std::max(T.Arr(T.Id(tc, prev, c), tt[prev * n + c], t), d_.open[c]);
      if (t > d_.close[c]) return false;
      prev = c;
    }
    return T.Arr(T.Id(tc, prev, 0), tt[prev * n], t) <= d_.tend[w];
  }

  // Route {c} on vehicle v, cached per vehicle class (identical vehicles).
  bool TdtFits1(int v, int c) {
    const size_t n = d_.m + 1;
    if (tdt_one_.empty()) tdt_one_.assign(static_cast<size_t>(num_classes_) * n, 0);
    char& x = tdt_one_[static_cast<size_t>(d_.vehicle_class[v]) * n + c];
    if (x == 0) x = TdtFits(&c, 1, v) ? 1 : 2;
    return x == 1;
  }

  // Single insertion of c before s[i] on route s of vehicle w (es / ls its
  // times from ComputeTimes), after the fixed-time O(1) check passed.
  bool TdtInsAt(const std::vector<int>& s, int w, const int64_t* es,
                const int64_t* ls, int i, int c) const {
    const FastIlsTdtData& T = d_.tdt;
    const int len = s.size();
    const int n = d_.m + 1;
    const int tc = d_.time_class[w];
    const int64_t* tt = d_.Tt(tc);
    const int prev = i > 0 ? s[i - 1] : 0;
    const int next = i < len ? s[i] : 0;
    const int64_t ec =
        std::max(d_.open[c], T.Arr(T.Id(tc, prev, c), tt[prev * n + c], es[i]));
    if (ec > d_.close[c]) return false;
    return T.Arr(T.Id(tc, c, next), tt[c * n + next], ec) <= ls[i + 1];
  }
