// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot13]
// same-vehicle groups (data: grp, grp_first, grp_mem). A group is always on
// one route: the ruin removes it whole (RemoveGroupMates), the recreate puts
// a visit whose group is partly routed on that route only (GroupRoute,
// KeepForced in RecreateScan; a failure rejects the move). Whole-route moves
// (vehicle type changes, upgrades) keep groups together.
  // Route of the routed members of the group of c (-1 if none).
  int GroupRoute(int c) const {
    const int g = d_.grp[c] - 1;
    for (int k = d_.grp_first[g]; k < d_.grp_first[g + 1]; ++k) {
      const int r = route_of_[d_.grp_mem[k]];
      if (r >= 0) return r;
    }
    return -1;
  }
  // Among the nfit routes of fit_, keeps route v only (v >= 0: the route of
  // the group of c), or (v == -2: c first of its group) the routes with room
  // for the whole group.
  int KeepForced(int c, int v, int nfit) {
    if (v >= 0) {
      for (int f = 0; f < nfit; ++f) {
        if (fit_[f] == v) {
          fit_[0] = v;
          return 1;
        }
      }
      return 0;
    }
    const int g = d_.grp[c] - 1;
    const int nd = d_.num_dims;
    int out = 0;
    for (int f = 0; f < nfit; ++f) {
      const int w = fit_[f];
      bool room = true;
      for (int k = 0; k < nd && room; ++k) {
        int64_t load = load_[w * nd + k];
        for (int j = d_.grp_first[g]; j < d_.grp_first[g + 1]; ++j) {
          load += d_.demand[static_cast<size_t>(d_.grp_mem[j]) * nd + k];
        }
        room = load <= d_.capacity[w * nd + k];
      }
      for (int j = d_.grp_first[g]; j < d_.grp_first[g + 1] && room && inc_;
           ++j) {
        room = (d_.ibad[d_.grp_mem[j]] & imask_[w]) == 0;  // [patch inc]
      }
      fit_[out] = w;
      out += room;
    }
    return out;
  }
  // Classes allowed for every member of the group of c, whose vehicles
  // (same capacities in a class) have room for the whole group.
  uint64_t GroupClassMask(int c) const {
    const int g = d_.grp[c] - 1;
    const int nd = d_.num_dims;
    uint64_t mask = 0;
    for (int cls = 0; cls < num_classes_; ++cls) {
      if (empties_[cls].empty()) {
        mask |= uint64_t{1} << cls;  // routes checked by KeepForced
        continue;
      }
      const int w = empties_[cls][0];
      bool room = true;
      for (int k = 0; k < nd && room; ++k) {
        int64_t load = 0;
        for (int j = d_.grp_first[g]; j < d_.grp_first[g + 1]; ++j) {
          load += d_.demand[static_cast<size_t>(d_.grp_mem[j]) * nd + k];
        }
        room = load <= d_.capacity[w * nd + k];
      }
      mask |= static_cast<uint64_t>(room) << cls;
    }
    for (int j = d_.grp_first[g]; j < d_.grp_first[g + 1]; ++j) {
      mask &= d_.class_mask[d_.grp_mem[j]];
    }
    return mask;
  }
  // Puts the removed members of a group right after its first one in
  // removed_ (the others of the group are then inserted next to it).
  void GroupsTogether() {
    grp_seen_.resize(d_.m + 1, 0);
    grp_buf_.clear();
    for (const int c : removed_) {
      if (grp_seen_[c]) continue;
      if (d_.grp[c] == 0) {
        grp_buf_.push_back(c);
        continue;
      }
      const int g = d_.grp[c] - 1;
      grp_buf_.push_back(c);
      grp_seen_[c] = 1;
      for (int j = d_.grp_first[g]; j < d_.grp_first[g + 1]; ++j) {
        const int e = d_.grp_mem[j];
        if (!grp_seen_[e] && route_of_[e] < 0) {
          grp_seen_[e] = 1;
          grp_buf_.push_back(e);
        }
      }
    }
    for (const int c : grp_buf_) grp_seen_[c] = 0;
    removed_.swap(grp_buf_);
  }
  std::vector<int> grp_buf_;
  std::vector<char> grp_seen_;
  // Removes from route v the visits whose group lost a member.
  void RemoveGroupMates(int v) {
    std::vector<int>& s = seq_[v];
    int out = 0;
    for (const int c : s) {
      bool cut = false;
      if (d_.grp[c] != 0) {
        const int g = d_.grp[c] - 1;
        for (int k = d_.grp_first[g]; k < d_.grp_first[g + 1] && !cut; ++k) {
          cut = route_of_[d_.grp_mem[k]] < 0;
        }
      }
      if (cut) {
        RemoveCustomer(v, c);
      } else {
        s[out++] = c;
      }
    }
    s.resize(out);
  }
