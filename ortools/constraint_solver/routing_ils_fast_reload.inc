// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d22c]
// reloads (several trips per route, d_.rl): trip loads of every route, fits,
// clean-up of the reload nodes after a ruin / at the start, undo. The
// insertion of a visit with a new reload is in routing_ils_fast_reload_ins.inc.
// A reload node has demand 0 and empties every capacity dimension: the trips
// of a route (between reloads) are independent, each one <= capacity. load_
// of a route is the load of its lightest trip, per dimension (Fits/FitsFlag
// are then necessary conditions); the slot check is RlSel (run_ok).
  void RlSetup() {
    rl_on_ = d_.rl.on;
    if (!rl_on_) return;
    const int nv = d_.num_vehicles;
    rl_tr_.assign(nv, {});
    rl_pre_.assign(nv, {});
    rl_tl_.assign(nv, {});
  }
  // Trips of route v: rl_tr_ (trip of each slot), rl_pre_ (load of that trip
  // before the slot), rl_tl_ (trip loads), and load_ (lightest trip).
  void RlRebuild(int v) {
    if (!rl_lbok_.empty()) {  // bounds of RlTryRoute (reload_ins)
      std::fill_n(&rl_lbok_[static_cast<size_t>(v) * d_.rl.num_sites], d_.rl.num_sites, 0);
    }
    const int nd = d_.num_dims;
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    std::vector<int>& tr = rl_tr_[v];
    std::vector<int64_t>& pre = rl_pre_[v];
    std::vector<int64_t>& tl = rl_tl_[v];
    tr.resize(len + 1);
    pre.resize(static_cast<size_t>(len + 1) * nd);
    tl.assign(nd, 0);
    int t = 0;
    for (int i = 0;; ++i) {
      tr[i] = t;
      for (int k = 0; k < nd; ++k) pre[i * nd + k] = tl[t * nd + k];
      if (i == len) break;
      const int x = s[i];
      if (d_.rl.site[x] >= 0) {
        ++t;
        tl.resize(static_cast<size_t>(t + 1) * nd, 0);
      } else {
        for (int k = 0; k < nd; ++k) tl[t * nd + k] += d_.demand[x * nd + k];
      }
    }
    for (int k = 0; k < nd; ++k) {
      int64_t m = tl[k];
      for (int u = 1; u <= t; ++u) m = std::min(m, tl[u * nd + k]);
      load_[v * nd + k] = m;
    }
  }
  // run_ok of RecreateScan for c on route v: rtok[rtr[i]] tells whether c
  // fits the trip of slot i.
  void RlSel(int v, int c, const int*& rtr, const char*& rtok) {
    const int nd = d_.num_dims;
    const std::vector<int64_t>& tl = rl_tl_[v];
    const int nt = tl.size() / nd;
    if (static_cast<int>(rl_tok_.size()) < nt) rl_tok_.resize(nt);
    const int64_t* cap = &d_.capacity[v * nd];
    const int64_t* dem = &d_.demand[c * nd];
    for (int t = 0; t < nt; ++t) {
      bool ok = true;
      for (int k = 0; k < nd; ++k) ok &= tl[t * nd + k] + dem[k] <= cap[k];
      rl_tok_[t] = ok;
    }
    rtr = rl_tr_[v].data();
    rtok = rl_tok_.data();
  }
  // Every trip of route v fits vehicle w (RouteFits); with c added to the
  // heaviest one (FindUpgradeInsertion, conservative).
  bool RlRouteFits(int v, int w) const { return RlUpFits(v, w, -1); }
  bool RlUpFits(int v, int w, int c) const {
    const int nd = d_.num_dims;
    const std::vector<int64_t>& tl = rl_tl_[v];
    const int nt = tl.size() / nd;
    for (int k = 0; k < nd; ++k) {
      const int64_t q = c >= 0 ? d_.demand[c * nd + k] : 0;
      for (int t = 0; t < nt; ++t) {
        if (tl[t * nd + k] + q > d_.capacity[w * nd + k]) return false;
      }
    }
    return true;
  }
  // Rebuilds seq_[v] from rl_buf_: no reload first, last or twice in a row,
  // visits that do not fit their trip left out (removed_), then two trips
  // merged (reload left out) whenever they fit together. Reloads left out
  // get route_of_ -1, the kept ones v.
  void RlClean(int v) {
    const int nd = d_.num_dims;
    const int64_t* cap = &d_.capacity[v * nd];
    const int* site = d_.rl.site.data();
    std::vector<int>& out = rl_out_;
    out.clear();
    rl_cur_.assign(nd, 0);
    for (const int x : rl_buf_) {
      if (site[x] >= 0) {
        if (out.empty() || site[out.back()] >= 0) {
          route_of_[x] = -1;
        } else {
          out.push_back(x);
          std::fill(rl_cur_.begin(), rl_cur_.end(), 0);
        }
        continue;
      }
      bool ok = true;
      for (int k = 0; k < nd; ++k) {
        ok &= rl_cur_[k] + d_.demand[x * nd + k] <= cap[k];
      }
      if (!ok) {
        route_of_[x] = -1;
        removed_.push_back(x);
        continue;
      }
      for (int k = 0; k < nd; ++k) rl_cur_[k] += d_.demand[x * nd + k];
      out.push_back(x);
    }
    while (!out.empty() && site[out.back()] >= 0) {
      route_of_[out.back()] = -1;
      out.pop_back();
    }
    // Merge pass: rl_cur_ = load of the open (merged) trip, rl_nxt_ = load of
    // the trip after the pending reload out[pend].
    std::vector<int>& s = seq_[v];
    s.clear();
    std::fill(rl_cur_.begin(), rl_cur_.end(), 0);
    rl_nxt_.assign(nd, 0);
    int pend = -1;
    auto close_trip = [&]() {
      if (pend < 0) return;
      bool fit = true;
      for (int k = 0; k < nd; ++k) fit &= rl_cur_[k] + rl_nxt_[k] <= cap[k];
      if (fit) {
        route_of_[out[pend]] = -1;
        for (int k = 0; k < nd; ++k) rl_cur_[k] += rl_nxt_[k];
      } else {
        rl_cur_.swap(rl_nxt_);
      }
      std::fill(rl_nxt_.begin(), rl_nxt_.end(), 0);
    };
    for (int j = 0; j < static_cast<int>(out.size()); ++j) {
      const int x = out[j];
      if (site[x] >= 0) {
        close_trip();
        pend = j;
        continue;
      }
      int64_t* acc = pend < 0 ? rl_cur_.data() : rl_nxt_.data();
      for (int k = 0; k < nd; ++k) acc[k] += d_.demand[x * nd + k];
    }
    close_trip();
    for (const int x : out) {
      if (site[x] >= 0 && route_of_[x] < 0) continue;  // merged away
      if (site[x] >= 0) route_of_[x] = v;
      s.push_back(x);
    }
  }
  // Ruin (before RebuildArcs(v)): route v keeps its visits left by the ruin
  // and all its former reloads, cleaned up (RlClean); reloads never stay in
  // removed_ (they are only inserted with a visit, RlTryInsert).
  void RlFixRuin(int v) {
    rl_buf_.clear();
    for (const int x : bak_seq_[v]) {
      if (d_.rl.site[x] >= 0 || route_of_[x] == v) rl_buf_.push_back(x);
    }
    for (const int x : rl_buf_) {
      if (d_.rl.site[x] >= 0) route_of_[x] = v;
    }
    RlClean(v);
    std::erase_if(removed_, [this](int x) { return d_.rl.site[x] >= 0; });
  }
  // LoadRoutes (after removed_ is filled): initial routes cleaned up.
  void RlLoad() {
    std::erase_if(removed_, [this](int x) { return d_.rl.site[x] >= 0; });
    for (int v = 0; v < d_.num_vehicles; ++v) {
      rl_buf_ = seq_[v];
      RlClean(v);
      if (seq_[v] == rl_buf_) continue;
      RebuildArcs(v);
      UpdatePositions(v);
    }
  }
  // End of Revert: reloads taken by this recreate and not back on their old
  // route are free again; trips of the restored routes.
  void RlRevert() {
    for (const int r : rl_taken_) {
      const int v = route_of_[r];
      if (v < 0) continue;
      const std::vector<int>& s = seq_[v];
      if (pos_[r] >= static_cast<int>(s.size()) || s[pos_[r]] != r) {
        route_of_[r] = -1;
      }
    }
    rl_taken_.clear();
    for (const int v : touched_) RlRebuild(v);
  }
  // [d22c] Data members.
  bool rl_on_ = false;
  std::vector<std::vector<int>> rl_tr_;
  std::vector<std::vector<int64_t>> rl_pre_, rl_tl_;
  std::vector<char> rl_tok_;
  std::vector<int> rl_buf_, rl_out_, rl_taken_, rl_cand_, rl_tmp_;
  std::vector<int64_t> rl_cur_, rl_nxt_, rl_es_, rl_ls_;
  int rl_pick_ = -1;   // reload of the best insertion (RlTryInsert)
  int rl_order_ = 0;   // 0: reload then visit, 1: visit then reload
