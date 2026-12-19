// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot20]
// same-activity groups (data: FastIlsData::dj.sa / sa_first / sa_mem; model:
// RoutingModel::AddSameActivityGroup, read by FastIlsBuildDisj). All members
// served (on any routes) or all left out. Called from the hooks of
// routing_ils_fast_disj.inc only. Like the optional same-vehicle groups
// (routing_ils_fast_group_search.inc): in the recreate, a member whose group
// still has a routed member must be inserted (SaPc: -1, failure rejects the
// move); otherwise the first member of the group decides for the whole group
// (price: the sum of the member penalties), the others follow (sa_drop_).
// The ruin pulls a left-out group back whole, and when it removes a routed
// member it also removes the other members (other routes) half of the time,
// so a group can be left out or moved. Cost: the members' own penalties
// (dropped_now_ / pulled_), nothing else. Every step is O(group size).
  std::vector<int64_t> sa_drop_;  // rc_stamp_ of the groups left out
  std::vector<int> sa_touch_;     // groups of the visits of this recreate
  std::vector<int64_t> sa_seen_;  // rc_stamp_ of the groups in sa_touch_
  bool sa_force_ = false;         // SaPre: the visit at hand must be inserted
  bool sa_init_drop_ = false;     // Init attempt: optional groups out first
  int64_t dj_loads_ = 0;          // LoadRoutes calls

  void SaSetup() {
    const int ng = static_cast<int>(d_.dj.sa_first.size()) - 1;
    if (ng <= 0) return;
    sa_drop_.assign(ng, -1);
    sa_seen_.assign(ng, -1);
  }
  int SaRoutedMate(int g) const {
    const FastIlsDisj& x = d_.dj;
    for (int k = x.sa_first[g]; k < x.sa_first[g + 1]; ++k) {
      if (route_of_[x.sa_mem[k]] >= 0) return x.sa_mem[k];
    }
    return -1;
  }
  // True if c must be left out now (its group is left out).
  bool SaPre(int c) {
    const int g = d_.dj.sa[c] - 1;
    if (sa_seen_[g] != rc_stamp_) {
      sa_seen_[g] = rc_stamp_;
      sa_touch_.push_back(g);
    }
    sa_force_ = SaRoutedMate(g) >= 0;
    return !sa_force_ && sa_drop_[g] == rc_stamp_;
  }
  // Price of leaving c out (after SaPre(c)).
  int64_t SaPc(int c, int64_t pc) const {
    if (sa_force_ || pc < 0) return -1;
    if (sa_init_drop_) return 0;
    const FastIlsDisj& x = d_.dj;
    const int g = x.sa[c] - 1;
    int64_t p = 0;
    for (int k = x.sa_first[g]; k < x.sa_first[g + 1]; ++k) {
      const int64_t q = d_.penalty[x.sa_mem[k]];
      if (q < 0) return -1;
      p += q;
    }
    return p;
  }
  void SaDropped(int c) { sa_drop_[d_.dj.sa[c] - 1] = rc_stamp_; }
  // Recreate end: every group of this recreate all served or all out.
  bool SaEnd() {
    const FastIlsDisj& x = d_.dj;
    bool ok = true;
    for (const int g : sa_touch_) {
      const bool in = route_of_[x.sa_mem[x.sa_first[g]]] >= 0;
      for (int k = x.sa_first[g] + 1; k < x.sa_first[g + 1] && ok; ++k) {
        ok = (route_of_[x.sa_mem[k]] >= 0) == in;
      }
    }
    sa_touch_.clear();
    return ok;
  }
  // Init: the starting solution keeps every group whole.
  bool SaInitOk() {
    const FastIlsDisj& x = d_.dj;
    const int ng = static_cast<int>(x.sa_first.size()) - 1;
    for (int g = 0; g < ng; ++g) {
      const bool in = route_of_[x.sa_mem[x.sa_first[g]]] >= 0;
      for (int k = x.sa_first[g] + 1; k < x.sa_first[g + 1]; ++k) {
        if ((route_of_[x.sa_mem[k]] >= 0) != in) return false;
      }
    }
    sa_touch_.clear();
    return true;
  }
  // Removes the routed visit e from its route (ruin step).
  void SaCut(int e) {
    const int w = route_of_[e];
    Touch(w);
    std::vector<int>& s = seq_[w];
    s.erase(std::find(s.begin(), s.end(), e));
    RemoveCustomer(w, e);
    RebuildArcs(w);
    if (s.empty()) {
      emptied_.push_back(w);
      --used_;
    }
  }
  // Ruin hook: pulled groups come back whole; a routed member removed takes
  // the other members with it half of the time.
  void SaAfterRuin() {
    const FastIlsDisj& x = d_.dj;
    if (x.sa_first.empty()) return;
    const size_t n0 = removed_.size();
    for (size_t i = 0; i < n0; ++i) {
      const int c = removed_[i];
      if (x.sa[c] == 0) continue;
      const int g = x.sa[c] - 1;
      const bool pulled = pull_stamp_[c] == ruin_stamp_ && !djr_[c];
      if (!pulled && (rng_() & 1)) continue;
      for (int k = x.sa_first[g]; k < x.sa_first[g + 1]; ++k) {
        const int e = x.sa_mem[k];
        if (e == c) continue;
        if (pulled) {
          if (unserved_flag_[e] == 1 && pull_stamp_[e] != ruin_stamp_) {
            pull_stamp_[e] = ruin_stamp_;
            pulled_.push_back(e);
            removed_.push_back(e);
          }
        } else if (route_of_[e] >= 0) {
          SaCut(e);
        }
      }
    }
  }
