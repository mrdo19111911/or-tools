// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25e]
// deliveries of a load on board (FastIlsData::stock, demand < 0 outside
// pairs). Removing one raises the running load of the visits after it, so a
// ruined route may hold more than its capacity: pairs open at the overloaded
// visit are removed too (without pairs the load never exceeds the capacity).
// Recreate checks the touched routes at its end (as for has_half).
  std::vector<int> sl_open_;

  // SortRemoved hook: mostly the deliveries of loads on board first, they make
  // the room that the pairs removed with them need.
  void SlSort() {
    if (!run_ || !pd_ || RandInt(8) == 0) return;
    std::stable_partition(removed_.begin(), removed_.end(),
                          [this](int c) { return d_.pd_role[c] == 0; });
  }

  // Ruin hook (route v, after its removals, before RebuildArcs).
  void SlFixRuin(int v) {
    if (!run_) return;
    std::vector<int>& s = seq_[v];
    const int nd = d_.num_dims;
    const int64_t cap = d_.capacity[static_cast<size_t>(v) * nd + d_.run_dim];
    for (bool again = true; again;) {
      again = false;
      sl_open_.clear();
      int64_t load = 0;
      for (const int c : s) {
        load += d_.demand[static_cast<size_t>(c) * nd + d_.run_dim];
        if (d_.pd_role[c] == 1) sl_open_.push_back(c);
        if (d_.pd_role[c] == 2) {
          sl_open_.erase(std::find(sl_open_.begin(), sl_open_.end(), d_.sibling[c]));
        }
        if (load <= cap) continue;
        if (sl_open_.empty()) return;  // rejected at the end of Recreate
        const int p = sl_open_[RandInt(sl_open_.size())];
        const int q = d_.sibling[p];
        RemoveCustomer(v, p);
        RemoveCustomer(v, q);
        s.erase(std::remove_if(s.begin(), s.end(),
                               [p, q](int x) { return x == p || x == q; }),
                s.end());
        again = true;
        break;
      }
    }
  }
