// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot14]
// locks (data: FastIlsData::lock / closed, routing_ils_fast_locks.inc).
// Route v always starts with its lk_[v] locked visits: the ruin removes
// only visits after them (Ruin, StringRemoval), the insertions start at
// position lk_[v] (ScanRoutes, EvalPair), a route with locked visits never
// changes vehicle (ChangeVehicleTypes, FindUpgradeInsertion), a closed
// route is out of active_ / empties_ (RebuildActive: nothing inserted).
// Without locks lk_ is all 0 and locks_ false (same code paths as before).
  void InitLocks() {
    lk_.assign(d_.num_vehicles, 0);
    locks_ = !d_.lock.empty();
    if (!locks_) return;
    lkc_.assign(d_.m + 1, 0);
    for (int v = 0; v < d_.num_vehicles; ++v) {
      lk_[v] = d_.lock[v].size();
      for (const int c : d_.lock[v]) lkc_[c] = 1;
    }
  }
  // Route v may not change vehicle (locked visits or closed).
  bool Pinned(int v) const { return locks_ && (lk_[v] > 0 || d_.closed[v]); }
  bool Closed(int v) const { return locks_ && d_.closed[v]; }
  // Initial routes: the locked visits of v first, then the other visits of
  // the route (none if closed; locked visits found elsewhere dropped).
  void PinRoutes(std::vector<std::vector<int>>* routes) const {
    for (int v = 0; v < d_.num_vehicles; ++v) {
      std::vector<int> r = d_.lock[v];
      if (!d_.closed[v]) {
        for (const int c : (*routes)[v]) {
          if (!lkc_[c]) r.push_back(c);
        }
      }
      (*routes)[v].swap(r);
    }
  }
  // True if every route starts with its locked visits (closed: is them).
  bool LocksKept() const {
    for (int v = 0; v < d_.num_vehicles; ++v) {
      const std::vector<int>& s = seq_[v];
      const std::vector<int>& l = d_.lock[v];
      if (s.size() < l.size() || !std::equal(l.begin(), l.end(), s.begin()) ||
          (d_.closed[v] && s.size() != l.size())) {
        return false;
      }
    }
    return true;
  }
