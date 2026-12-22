// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d23d]:
// route removal for load-dependent transits. Included at the end of
// routing_ils_fast_dep_search.inc; called right after Ruin() when dep_on_.
//
// With load-dependent travel times the search tends to stay on solutions
// with many short routes (a visit moved to a fuller route slows every later
// arc of it, so single moves rarely pay). Now and then the ruin also empties
// a whole short route (tournament on the number of visits); the recreate
// puts its visits back elsewhere and the acceptance decides as usual.
// Measured on the vn400_s44 bench (60 s, 4 seeds per value): p = 0.2..1.0
// costs 17-35% of the iterations and gives no better cost (p = 0.3: mean
// +0.25%), so it is OFF by default; ORT_DEP_FLEET_P / _K turn it on to try.
  int64_t dep_fleet_calls_ = 0;
  double dep_fleet_p_ = -1.0;  // probability per iteration (lazy, env knob)
  int dep_fleet_k_ = 3;        // tournament size

  void DepFleetInit() {
    dep_fleet_p_ = 0.0;
    if (const char* e = std::getenv("ORT_DEP_FLEET_P")) dep_fleet_p_ = atof(e);
    if (const char* e = std::getenv("ORT_DEP_FLEET_K")) {
      dep_fleet_k_ = std::max(1, atoi(e));
    }
    // Features whose ruin keeps extra invariants: no route removal.
    if (!d_.grp.empty() || rl_on_ || pa_any_ || dj_any_ || pd_) {
      dep_fleet_p_ = 0.0;
    }
  }

  void DepFleetRuin() {
    if (dep_fleet_p_ < 0.0) DepFleetInit();
    if (dep_fleet_p_ <= 0.0 || Uniform() >= dep_fleet_p_) return;
    const int na = active_.size();
    if (na < 2) return;
    int best_v = -1;
    size_t best_len = 0;
    for (int t = 0; t < dep_fleet_k_; ++t) {
      const int v = active_[RandInt(na)];
      const size_t len = seq_[v].size();
      if (len == 0 || is_touched_[v] || lk_[v] > 0) continue;
      if (best_v < 0 || len < best_len) {
        best_v = v;
        best_len = len;
      }
    }
    if (best_v < 0) return;
    ++dep_fleet_calls_;
    const int v = best_v;
    Touch(v);
    std::vector<int>& s = seq_[v];
    for (const int c : s) RemoveCustomer(v, c);
    s.clear();
    RebuildArcs(v);
    emptied_.push_back(v);
    --used_;
  }
