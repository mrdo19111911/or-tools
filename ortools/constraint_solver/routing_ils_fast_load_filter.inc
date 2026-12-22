// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [merge23]
// order and type filters of LoadRoutes (moved out of routing_ils_fast_init.inc
// to keep it under 300 lines).
  void PolFilterLoad(int v) {
    // [patch lifo] A pair whose delivery is not on top of the stack (LIFO)
    // / at the front of the queue (FIFO) of the open pickups kept so far
    // is left out (inserted again by the recreate); dropping it keeps
    // the earlier decisions valid.
    std::vector<int>& s = seq_[v];
    const bool lifo = d_.policy[v] == 1;
    std::vector<int>& open = pol_stk_;
    open.clear();
    size_t head = 0;
    for (const int c : s) {
      if (d_.pd_role[c] == 1) {
        open.push_back(c);
      } else if (d_.pd_role[c] == 2) {
        const int p = d_.sibling[c];
        bool ok;
        if (lifo) {
          while (!open.empty() && pol_drop_[open.back()]) open.pop_back();
          ok = !open.empty() && open.back() == p;
          if (ok) open.pop_back();
        } else {
          while (head < open.size() && pol_drop_[open[head]]) ++head;
          ok = head < open.size() && open[head] == p;
          if (ok) ++head;
        }
        if (!ok) {
          pol_drop_[p] = 1;
          pol_drop_[c] = 1;
        }
      }
    }
    int out = 0;
    for (const int c : s) {
      if (pol_drop_[c]) {
        pol_drop_[c] = 0;
      } else {
        s[out++] = c;
      }
    }
    s.resize(out);
  }

  void IncFilterLoad(int v) {
    // [patch inc] A visit incompatible with an earlier one of the route
    // is left out (with its pair sibling), inserted again by the
    // recreate.
    std::vector<int>& s = seq_[v];
    uint64_t mask = 0;
    int out = 0;
    for (const int c : s) {
      const int sib = pd_ ? d_.sibling[c] : 0;
      bool keep;
      if (sib != 0 && d_.pd_role[c] == 2) {
        keep = route_of_[sib] == v;  // its pickup was kept
      } else {
        const uint64_t bits = d_.ibit[c] | (sib != 0 ? d_.ibit[sib] : 0);
        const uint64_t bad = d_.ibad[c] | (sib != 0 ? d_.ibad[sib] : 0);
        keep = (bad & mask) == 0;
        if (keep) mask |= bits;
      }
      if (keep) {
        route_of_[c] = v;
        s[out++] = c;
      }
    }
    s.resize(out);
  }
