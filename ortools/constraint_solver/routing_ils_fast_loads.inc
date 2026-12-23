// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): running
// loads, pair policies, arcs and route costs.
  // [patch pd] Running load of the run_dim dimension along route v: rl_[v][k]
  // is the load after the first k visits (rl_[v][0] = 0), smax_[v][k] the
  // largest of rl_[v][k..len]. Inserting a visit of demand q >= 0 at position
  // i is feasible iff smax_[v][i] + q <= capacity.
  void RebuildLoads(int v) {
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    const int nd = d_.num_dims;
    const int k = d_.run_dim;
    std::vector<int64_t>& l = rl_[v];
    std::vector<int64_t>& m = smax_[v];
    l.resize(len + 1);
    m.resize(len + 1);
    int64_t x = 0;
    l[0] = 0;
    for (int i = 0; i < len; ++i) {
      x += d_.demand[static_cast<size_t>(s[i]) * nd + k];
      l[i + 1] = x;
    }
    m[len] = x;
    for (int i = len - 1; i >= 0; --i) m[i] = std::max(l[i], m[i + 1]);
    if (md_on_) [[unlikely]] MdRebuild(v);  // [d23c]
  }
  // [patch pd] Largest running load of route v (0 if no run_dim).
  int64_t MaxRunLoad(int v) const { return run_ ? smax_[v][0] : 0; }

  // [patch lifo] Pair order labels of route v (pol_): lab_[v][g].pk / .dl
  // are the numbers of pickups / deliveries among the first g visits (g =
  // 0..len, gap g is before the g-th visit). The route being valid for its
  // policy, inserting a pair with the pickup at gap i and the delivery at gap
  // j >= i keeps it valid iff (InsertPair):
  // - LIFO: the visits between the gaps hold whole pairs only, i.e. the
  //   depth pk - dl is the same at i and j and never lower in between;
  // - FIFO: no pair is nested with the new one: the pairs open at i (the
  //   pickups numbered dl[i]+1..pk[i]) are delivered before j (dl[j] >=
  //   pk[i]), the pickups between the gaps after j (dl[j] <= pk[i]), i.e.
  //   dl[j] == pk[i].
  // Removing a whole pair or inserting a visit outside pairs never breaks a
  // policy. okl_ / okf_ (mixed_pol only): route v valid under LIFO / FIFO
  // (0: not known yet, 1: no, 2: yes; computed by PolicyFits when a route
  // may move to a vehicle with another policy).
  void RebuildPolicy(int v) {
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    std::vector<PolLab>& lab = lab_[v];
    lab.resize(len + 1);
    PolLab* lp = lab.data();
    int a = 0, b = 0;
    lp[0] = PolLab{};
    for (int i = 0; i < len; ++i) {
      const char role = d_.pd_role[s[i]];
      a += role == 1;
      b += role == 2;
      lp[i + 1] = PolLab{a, b};
    }
    if (d_.mixed_pol) {
      okl_[v] = 0;
      okf_[v] = 0;
    }
  }
  // [patch lifo] True if the pairs of s (whole, pickups first) are nested
  // (lifo) / never nested (!lifo).
  bool OrderValid(const std::vector<int>& s, bool lifo) const {
    std::vector<int>& open = pol_stk_;
    open.clear();
    size_t head = 0;
    for (const int c : s) {
      const char role = d_.pd_role[c];
      if (role == 1) {
        open.push_back(c);
      } else if (role == 2) {
        const int p = d_.sibling[c];
        if (lifo) {
          if (open.empty() || open.back() != p) return false;
          open.pop_back();
        } else {
          if (head >= open.size() || open[head] != p) return false;
          ++head;
        }
      }
    }
    return true;
  }
  // [patch lifo] True if route v may be served by vehicle w as far as the
  // pair order is concerned.
  bool PolicyFits(int v, int w) const {
    if (!pol_ || !d_.mixed_pol) return true;
    const char pw = d_.policy[w];
    if (pw == 0 || pw == d_.policy[v]) return true;
    char& ok = pw == 1 ? okl_[v] : okf_[v];
    if (ok == 0) ok = OrderValid(seq_[v], pw == 1) ? 2 : 1;
    return ok == 2;
  }

  void RebuildArcs(int v, bool brk_full = true) {
    if (xl_on_) [[unlikely]] XlDirty(v);  // [d24a]
    if (tw_) RebuildTimes(v, brk_full);
    if (run_) RebuildLoads(v);
    if (pol_) RebuildPolicy(v);  // [patch lifo]
    if (rl_on_) [[unlikely]] RlRebuild(v);  // [d22c]
    const std::vector<int>& s = seq_[v];
    if (d_.has_allowed) {
      uint64_t mask = ~uint64_t{0};
      for (const int c : s) mask &= d_.class_mask[c];
      rmask_[v] = mask;
    }
    if (inc_) {  // [patch inc]
      uint64_t mask = 0;
      for (const int c : s) mask |= d_.ibit[c];
      imask_[v] = mask;
    }
    std::vector<int64_t>& a = arc_[v];
    if (s.empty()) {
      a.clear();
      rlen_[v] = 0;
      if (gs_) glen_[v] = 0;  // [patch bal]
      if (hetero_) {
        std::fill_n(&csum_[static_cast<size_t>(v) * ncs_], ncs_, 0);
      }
      return;
    }
    a.resize(s.size() + 1);
    const int n = d_.m + 1;
    const int64_t* dm = d_.Dist(d_.cost_class[v]);
    int prev = 0;
    for (size_t i = 0; i < s.size(); ++i) {
      a[i] = dm[prev * n + s[i]];
      prev = s[i];
    }
    a[s.size()] = dm[prev * n];
    if (d_.has_limit) rlen_[v] = RouteLen(v);
    if (gs_) {  // [patch bal]
      glen_[v] = d_.gs_is_len ? rlen_[v] : GsLenUnder(s, d_.gs_class[v]);
    }
    if (hetero_ && fam_mode_) {
      // [patch md] Arcs between customers per family.
      const int len = s.size();
      for (int f = 0; f < ncs_; ++f) {
        const int64_t* dc = d_.Dist(d_.family_rep[f]);
        int64_t sum = 0;
        for (int i = 1; i < len; ++i) sum += dc[s[i - 1] * n + s[i]];
        csum_[static_cast<size_t>(v) * ncs_ + f] = sum;
      }
    } else if (hetero_) {
      for (int cc = 0; cc < d_.num_cost_classes; ++cc) {
        const int64_t* dc = d_.Dist(cc);
        int64_t sum = 0;
        int p = 0;
        for (const int c : s) {
          sum += dc[p * n + c];
          p = c;
        }
        csum_[static_cast<size_t>(v) * d_.num_cost_classes + cc] =
            sum + dc[p * n];
      }
    }
  }
  // Arc cost of route v under the cost matrix of class cc (hetero_ only).
  int64_t CostUnder(int v, int cc) const {
    if (!fam_mode_) {
      return csum_[static_cast<size_t>(v) * d_.num_cost_classes + cc];
    }
    // [patch md] Family sum plus the start/end arcs of class cc.
    const std::vector<int>& s = seq_[v];
    if (s.empty()) return 0;
    const size_t k = d_.num_cost_classes;  // [d24d] [a * classes + cc]
    return csum_[static_cast<size_t>(v) * ncs_ + d_.cost_family[cc]] +
           dep_out_[s[0] * k + cc] + dep_in_[s.back() * k + cc];  // [d24d]
  }
  // Total route length of route v (only meaningful with limits).
  int64_t RouteLen(int v) const { return LenUnder(seq_[v], d_.len_class[v]); }
  int64_t ArcRouteCost(int v) const {
    const std::vector<int64_t>& a = arc_[v];
    if (a.empty()) return 0;
    int64_t c = d_.fixed[v];
    for (const int64_t x : a) c += x;
    return c;
  }
  int64_t RouteCost(int v) const {
    const std::vector<int>& s = seq_[v];
    if (s.empty()) return 0;
    const int n = d_.m + 1;
    const int64_t* dm = d_.Dist(d_.cost_class[v]);
    int64_t c = d_.fixed[v] + dm[s[0]];
    for (size_t i = 1; i < s.size(); ++i) c += dm[s[i - 1] * n + s[i]];
    return c + dm[s.back() * n];
  }
  int64_t FullCost() {
    int64_t c = pen_;
    if (gs_) {  // [patch bal] from scratch
      int64_t mx = 0;
      for (int v = 0; v < d_.num_vehicles; ++v) {
        mx = std::max(mx, GsLenUnder(seq_[v], d_.gs_class[v]));
      }
      c += d_.gs_coef * mx;
    }
    for (int v = 0; v < d_.num_vehicles; ++v) {
      c += RouteCost(v);
      if (tc_) c += ExactTimeCost(v);  // [dot12] (tcost_ is up to date)
      if (xc_on_) [[unlikely]] c += XcRoute(v);  // [d23b]
    }
    return c;
  }
  void UpdatePositions(int v) {
    const std::vector<int>& s = seq_[v];
    for (size_t i = 0; i < s.size(); ++i) {
      pos_[s[i]] = i;
      route_of_[s[i]] = v;
    }
    if (knn_ > 0) {
      const std::vector<int64_t>& a = arc_[v];
      const int len = s.size();
      int prev = 0;
      for (int i = 0; i < len; ++i) {
        const int u = s[i];
        pred_[u] = prev;
        arcin_[u] = a[i];
        succ_[u] = i + 1 < len ? s[i + 1] : 0;
        arcout_[u] = a[i + 1];
        prev = u;
      }
      first_[v] = len > 0 ? s[0] : 0;
      last_[v] = prev;
    }
  }
  // Rebuilds the vectors of route v from the linked list.
  void Materialize(int v) {
    if (xl_on_) [[unlikely]] XlDirty(v);  // [d24a]
    std::vector<int>& s = seq_[v];
    std::vector<int64_t>& a = arc_[v];
    s.clear();
    a.clear();
    for (int u = first_[v]; u != 0; u = succ_[u]) {
      s.push_back(u);
      a.push_back(arcin_[u]);
    }
    if (!s.empty()) a.push_back(arcout_[s.back()]);
  }
