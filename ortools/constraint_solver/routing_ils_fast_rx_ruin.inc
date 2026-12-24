// Fragment of class FastIlsRxSearch (routing_ils_fast_rx_search.inc): [d25g]
// ruin (strings of near visits) and repair of the routes it breaks.
 private:
  // Removes near strings of visits; what is left is feasible again (waiting is
  // bounded and stations refuel: a shorter route may be infeasible).
  bool Ruin() {
    open_.clear();
    const int m = d_.visits.size();
    const int seed = seed_ >= 0 ? seed_ : d_.visits[Below(m)];
    double avg = 0;
    int used = 0;
    for (const FastIlsRxRoute& r : work_) {
      used += r.Used();
      avg += r.seq.size() - 2;
    }
    if (used == 0) return true;
    avg /= used;
    const double mean = std::min(10.0, 1 + 0.3 * m);
    const double lmax = std::min(10.0, avg);
    const int strings = 1 + static_cast<int>(Real() * std::max(1.0, 4 * mean / (1 + lmax) - 1));
    std::vector<char> hit(d_.nv, 0);
    int count = 0;
    const bool scattered = Below(8) == 0;  // single visits of any route
    int left = 1 + Below(static_cast<int>(std::ceil(mean)));
    for (const int c : near_[seed]) {
      const int v = veh_[c];
      if (v < 0) continue;
      if (scattered) {
        if (Below(2) == 0) continue;
        Take(c);
        hit[v] = 1;
        open_.push_back(c);
        if (--left <= 0) break;
        continue;
      }
      if (hit[v]) continue;
      hit[v] = 1;
      std::vector<int>& q = work_[v].seq;
      const int len = q.size() - 2;
      const int l = 1 + static_cast<int>(Real() * std::min<double>(len, std::max(1.0, lmax)));
      const int at = std::find(q.begin(), q.end(), c) - q.begin();
      const int first = std::max(1, at - l + 1), last = std::min(at, len - l + 1);
      const int from = first + Below(std::max(1, last - first + 1));
      const int skip = l < len && l > 1 && Below(2) == 0 ? 1 + Below(l - 1) : -1;
      for (int i = from, k = 0; k < l && i <= len; ++i, ++k) {
        if (k != skip) open_.push_back(q[i]);
      }
      for (const int i : open_) {
        if (veh_[i] == v) Take(i);
      }
      if (++count >= strings) break;
    }
    // Some empty their route: fewer vehicles, or none too few.
    if (Below(10) == 0) {
      const int v = Below(d_.nv);
      const std::vector<int> all(work_[v].seq.begin() + 1, work_[v].seq.end() - 1);
      if (all.size() <= 15) {
        for (const int i : all) Take(i), open_.push_back(i);
        hit[v] = 1;
      }
    }
    return Repair();
  }

  bool Repair() {
    for (int round = 0; round < 5; ++round) {
      bool ok = true;
      for (int v = 0; v < d_.nv; ++v) {
        if (touched_[v]) ok &= Mend(v, round);
      }
      if (!ok) return false;
      if (Refresh(false)) return true;
      if (!d_.Ruled()) return true;
    }
    return false;
  }
  // Route v feasible again: more visits out, or removed ones back in place.
  bool Mend(int v, int round) {
    FastIlsRxRoute& r = work_[v];
    if (ev_.Fill(v, &r)) return true;
    if (round == 0 && Below(2) == 0) {
      const std::vector<int> keep = r.seq;
      while (r.Used()) {
        const int c = r.seq[1 + Below(static_cast<int>(r.seq.size()) - 2)];
        Take(c);
        if (ev_.Fill(v, &r)) {
          for (const int i : keep) {
            if (i < d_.size && i != d_.start[v] && veh_[i] < 0) open_.push_back(i);
          }
          return true;
        }
      }
      r.seq = keep;
      for (size_t i = 1; i + 1 < keep.size(); ++i) veh_[keep[i]] = v;
    }
    const std::vector<int>& was = cur_[v].seq;
    std::vector<int> back;
    for (const int i : was) {
      if (i < d_.size && i != d_.start[v] && veh_[i] < 0) back.push_back(i);
    }
    while (!back.empty()) {
      const int k = Below(back.size());
      veh_[back[k]] = v;
      open_.erase(std::find(open_.begin(), open_.end(), back[k]));
      back[k] = back.back();
      back.pop_back();
      r.seq.clear();
      for (const int i : was) {
        if (i >= d_.size || i == d_.start[v] || veh_[i] == v) r.seq.push_back(i);
      }
      if (ev_.Fill(v, &r)) return true;
    }
    return false;
  }

  // A route may need its visits (an empty one is refused when waiting is bounded
  // and its end opens late): then visits change routes only if both routes may
  // be infeasible in between. Such iterations empty parts of up to 3 routes and
  // RecreateJoint fills them together, paying for the violations.
  void PrepareJoint() {
    broken_.assign(d_.nv, 0);
    bool stuck = false, bounded = false;
    for (int v = 0; v < d_.nv; ++v) {
      trial_.seq = {d_.start[v], d_.end[v]};
      stuck |= !ev_.Fill(v, &trial_);
    }
    double cost = 0, transit = 0;
    for (const FastIlsRxChain& x : d_.chains) {
      const int64_t cap = *std::max_element(x.t.cap.begin(), x.t.cap.end());
      bool late = false, tight = false;
      for (const int i : d_.visits) {
        late |= x.t.lo[i] > 0;
        tight |= x.t.s1[i] < std::min(cap, x.t.hi[d_.end[0]]);
        transit += std::abs(static_cast<double>(x.t.Transit(d_.n, 0, d_.start[0], i)));
      }
      bounded |= late && tight;
    }
    for (const int i : d_.visits) cost += std::abs(static_cast<double>(d_.Cost(0, d_.start[0], i)));
    const int m = d_.visits.size();
    joint_unit_ = 1 + static_cast<int64_t>(transit / m / std::max<size_t>(1, d_.chains.size()));
    joint_weight_ = std::max(1e-3, (1 + cost) / (1 + transit));
    joint_share_ = stuck ? (m <= 60 ? 50 : 15) : bounded && m <= 12 ? 15 : 0;
  }
  bool RuinJoint() {
    open_.clear();
    const int want = std::min(d_.nv, 2 + (Below(3) == 0));
    std::vector<int> routes;
    const auto add = [&](int v) {
      if (v >= 0 && std::find(routes.begin(), routes.end(), v) == routes.end()) routes.push_back(v);
    };
    if (Below(3) == 0) add(Below(d_.nv));
    for (const int c : near_[d_.visits[Below(d_.visits.size())]]) {
      if (static_cast<int>(routes.size()) >= want) break;
      add(veh_[c]);
    }
    if (static_cast<int>(routes.size()) < want) add(Below(d_.nv));
    for (const int v : routes) {
      const std::vector<int>& q = work_[v].seq;
      const int len = q.size() - 2;
      if (len > 0) {
        const int l = len <= 10 && Below(2) == 0 ? len : 1 + Below(std::min(len, 10));
        const int from = 1 + Below(len - l + 1);
        const std::vector<int> out(q.begin() + from, q.begin() + from + l);
        for (const int c : out) Take(c), open_.push_back(c);
      }
      touched_[v] = 1;
      ev_.Fill(v, &work_[v]);  // may fail
    }
    if (d_.Ruled()) Refresh(false);
    return true;
  }
  int seed_ = -1;  // first visit of the ruin, -1: any
