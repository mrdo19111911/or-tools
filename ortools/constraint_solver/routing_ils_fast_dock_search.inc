// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d23e]
// dock limit (FastIlsData::dk, routing_ils_fast_dock_data.inc). DkOk is
// called by Init and by Run once a move is accepted (the costs do not depend
// on the times, so checking last is equivalent): the (s, e) domains of the
// touched routes are recomputed (O(route)), the others are cached; then the
// dock jobs of all vehicles are scheduled (O(J log J)). A move without a
// dock schedule found is rejected. No allocation once sized.
 public:
  bool DkOk() {
    const int nv = d_.num_vehicles;
    if (dk_dom_.empty()) {  // first call (Init): every route
      dk_dom_.resize(nv);
      dk_bak_.resize(nv);
      dk_sched_.Size(nv);
      for (int v = 0; v < nv; ++v) {
        if (!DkDom(v, &dk_dom_[v])) {
          dk_dom_.clear();
          return false;
        }
      }
      if (dk_sched_.Run(d_.dk, dk_dom_.data(), nv)) return true;
      dk_dom_.clear();
      return false;
    }
    bool ok = true;
    for (const int v : touched_) {  // touched_ has no duplicate (Touch)
      dk_bak_[v] = dk_dom_[v];
      ok = ok && DkDom(v, &dk_dom_[v]);
    }
    ok = ok && dk_sched_.Run(d_.dk, dk_dom_.data(), nv);
    if (!ok) {
      for (const int v : touched_) dk_dom_[v] = dk_bak_[v];
    }
    return ok;
  }

  // Init: if the loaded routes (the greedy completion ignores the dock) have
  // no dock schedule found, (1) keeps of each route only the visits of the
  // initial routes and the mandatory ones, (2) then drops optional visits of
  // the route whose dock job failed (the visit bounding its latest
  // departure), until a schedule is found. Removals keep every window
  // (checked by DkDom); only for models without pairs, groups, alternatives,
  // locks, reloads, resources, running dims, visit-type rules.
  bool DkInit(const std::vector<std::vector<int>>& initial) {
    if (DkOk()) return true;
    if (pd_ || dj_any_ || pa_any_ || !d_.grp.empty() || rl_on_ || res_on_ ||
        locks_ || md_on_ || rt_on_ || run_) {
      return false;
    }
    std::vector<char> keep(d_.m + 1, 0);
    for (const std::vector<int>& r : initial) {
      for (const int c : r) keep[c] = 1;
    }
    for (int v = 0; v < d_.num_vehicles; ++v) DkStrip(v, keep);
    for (int guard = 0; guard <= d_.m; ++guard) {
      if (DkOk()) return true;
      const int v = dk_sched_.fail >> 1;
      if (v < 0 || seq_[v].empty()) return false;
      // Visit bounding the latest departure (min close - prefix), else the
      // last optional one.
      const std::vector<int>& s = seq_[v];
      const int64_t* tt = d_.Tt(d_.time_class.empty() ? 0 : d_.time_class[v]);
      const int m1 = d_.m + 1;
      int64_t pre = 0, best = kFastIlsDockInf;
      int at = -1;
      for (int i = 0, a = 0; i < static_cast<int>(s.size()); a = s[i++]) {
        pre += tt[static_cast<size_t>(a) * m1 + s[i]];
        if (d_.penalty[s[i]] >= 0 && d_.close[s[i]] - pre < best) {
          best = d_.close[s[i]] - pre;
          at = i;
        }
      }
      if (at < 0) return false;
      std::fill(keep.begin(), keep.end(), 1);
      keep[s[at]] = 0;
      DkStrip(v, keep);
    }
    return false;
  }

 private:
  // Removes from route v the optional visits c with !keep[c] (Init).
  void DkStrip(int v, const std::vector<char>& keep) {
    std::vector<int>& s = seq_[v];
    const bool had = !s.empty();
    int out = 0;
    for (const int c : s) {
      if (keep[c] || d_.penalty[c] < 0) {
        s[out++] = c;
        continue;
      }
      route_of_[c] = -1;
      for (int k = 0; k < d_.num_dims; ++k) {
        load_[v * d_.num_dims + k] -= d_.demand[c * d_.num_dims + k];
      }
    }
    s.resize(out);
    if (had && s.empty()) --used_;
    RebuildArcs(v);
    UpdatePositions(v);
  }
  // Route v as seen by FastIlsDockDomOf (local ids, time class matrix).
  struct DkRoute {
    const int64_t* tt;
    const int* seq;
    int n, m1;
    const int64_t* op;
    const int64_t* cl;
    int k() const { return n; }
    int64_t arc(int i) const {
      const int a = i == 0 ? 0 : seq[i - 1];
      const int b = i == n ? 0 : seq[i];
      return tt[static_cast<size_t>(a) * m1 + b];
    }
    int64_t open(int i) const { return op[seq[i - 1]]; }
    int64_t close(int i) const { return cl[seq[i - 1]]; }
  };
  bool DkDom(int v, FastIlsDockDom* out) const {
    const std::vector<int>& r = seq_[v];
    const int tc = d_.time_class.empty() ? 0 : d_.time_class[v];
    const DkRoute view{d_.Tt(tc), r.data(), static_cast<int>(r.size()),
                       d_.m + 1, d_.open.data(), d_.close.data()};
    const int64_t dmax = d_.has_sub ? d_.sub[v] : kFastIlsDockInf;
    return FastIlsDockDomOf(view, d_.tstart[v], d_.tsmax[v], d_.dk.emin[v],
                            d_.tend[v], dmax, out);
  }
  std::vector<FastIlsDockDom> dk_dom_, dk_bak_;
  FastIlsDockSched dk_sched_;
