// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [c21]:
// pair time bounds (routing_ils_fast_pdlimit_core.inc) in the search. Must
// be included after routing_ils_fast_members.inc (stn_on_ reads d_). Every
// entry point is guarded by stn_on_ at its call site (one branch when the
// model has no bound).
//
// Invariant when stn_on_: es_[v] / ls_[v] are the exact earliest / latest
// times of route v under the bounds, and ls_[v] holds after its len + 2
// entries the insertion table of FastIlsStnTable (ComputeTimes). The O(1)
// window check of a single insertion is then exact for a visit outside the
// bounded pairs in a gap no upper bound spans: the visits before the gap keep
// their earliest times, those after it their latest ones, and a lower bound
// across the gap only gains. Other insertions get the exact check, run only
// for a candidate that already beats the best one (last test of the chain).
  const bool stn_on_ = d_.stn.has;
  const bool stn_load_ = d_.stn.has || d_.stn.narrow;  // LoadRoutes hook
  mutable FastIlsStnWork stn_w_;
  std::vector<char> stn_keep_;

  // ComputeTimes: exact times and table of route s on vehicle w.
  bool StnTimes(const std::vector<int>& s, int w, bool bad,
                std::vector<int64_t>* es, std::vector<int64_t>* ls) const {
    return FastIlsStnTimes(d_, s.data(), s.size(), w, bad, stn_w_, es, ls);
  }

  // TimeFits: route s feasible on vehicle w under the bounds.
  bool StnFits(const std::vector<int>& s, int w) const {
    const int len = s.size();
    if (FastIlsStnEdges(d_, s.data(), len, stn_w_) == 0) return true;
    stn_w_.es.resize(len + 2);
    return FastIlsStnEarliest(d_, s.data(), len, w, stn_w_, stn_w_.es.data());
  }

  // Single insertion of c before s[i] (route s on vehicle w, ls its times
  // and table from ComputeTimes), after the O(1) window check passed.
  bool StnInsAt(const std::vector<int>& s, int w, const int64_t* ls, int i,
                int c) const {
    const int len = s.size();
    const int64_t* T = ls + len + 2;
    if (!d_.stn.on[c]) {
      if (T[i] >= kFastIlsStnInf) return true;  // exact (see above)
      if (!FastIlsStnInsFilter(d_, s.data(), len, w, T, i, c)) return false;
    }
    return FastIlsStnInsertOk(d_, s.data(), len, w, stn_w_, i, c, -1, 0);
  }

  // PairRouteOk: c before s[i] and c2 before s[j] on route v.
  bool StnPairOk(int v, int i, int c, int j, int c2) const {
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    const std::vector<int64_t>& ls = ls_[v];
    if (ls.size() == static_cast<size_t>(3 * len + 4)) {
      const int64_t* T = ls.data() + len + 2;
      if (!d_.stn.on[c] && !d_.stn.on[c2] && T[len + 1] == 0) return true;
      if (!FastIlsStnPairFilter(d_, s.data(), len, v, T, i, c, j, c2)) {
        return false;
      }
    }
    return FastIlsStnInsertOk(d_, s.data(), len, v, stn_w_, i, c, j, c2);
  }

  // LoadRoutes: if route s (vehicle v) breaks a bound or a narrowed window
  // (TimeFits), keeps its locked visits, then each other visit / pair in
  // route order if the route stays feasible; the others are left out
  // (inserted again by the recreate). A route infeasible with its locked
  // visits alone is left as is.
  void StnFilterLoad(std::vector<int>& s, int v) {
    if (TimeFits(s, v)) return;
    const bool pd = d_.has_pd;
    stn_keep_.assign(d_.m + 1, 0);
    if (static_cast<size_t>(v) < d_.lock.size()) {
      for (const int c : d_.lock[v]) {
        if (c <= 0 || c > d_.m) continue;
        stn_keep_[c] = 1;
        if (pd && d_.sibling[c] > 0) stn_keep_[d_.sibling[c]] = 1;
      }
    }
    std::vector<int> t;
    auto kept = [&]() {
      t.clear();
      for (const int c : s) {
        if (stn_keep_[c]) t.push_back(c);
      }
    };
    kept();
    if (!TimeFits(t, v)) return;
    for (const int c : s) {
      if (stn_keep_[c] || (pd && d_.pd_role[c] == 2)) continue;
      const int q = pd && d_.pd_role[c] == 1 ? d_.sibling[c] : 0;
      stn_keep_[c] = 1;
      if (q > 0) stn_keep_[q] = 1;
      kept();
      if (!TimeFits(t, v)) {
        stn_keep_[c] = 0;
        if (q > 0) stn_keep_[q] = 0;
      }
    }
    kept();
    s.swap(t);
  }
