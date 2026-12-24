// Fragment of class FastIlsRxSearch (routing_ils_fast_rx_search.inc): [d25g]
// recreate: insertion of the open visits, blocks of two, useless visits out.
 private:
  bool Recreate() {
    const size_t removed = open_.size();
    for (const int i : d_.visits) {
      if (veh_[i] >= 0 || std::find(open_.begin(), open_.end(), i) != open_.end()) continue;
      if (d_.penalty[i] != 0 || Below(10) == 0) open_.push_back(i);
    }
    // Orders: random, long arcs from the start, late or tight windows.
    const int kind = Below(6);
    std::vector<std::pair<int64_t, int>> order;
    forced_.clear();
    for (size_t k = 0; k < open_.size(); ++k) {
      const int i = open_[k];
      int64_t key = rnd_();
      if (kind == 1) key = -d_.Cost(0, d_.start[0], i);
      if (kind == 2) key = d_.Cost(0, d_.start[0], i);
      if (kind == 3 && !d_.chains.empty()) key = ev_.windows()[0].lo[i];
      if (kind == 4 && !d_.chains.empty()) key = ev_.windows()[0].hi[i] - ev_.windows()[0].lo[i];
      order.push_back({key, i});
      // Kept whatever its price: another visit or a constraint may need it.
      if (d_.penalty[i] >= 0 && Below(k < removed ? 4 : 16) == 0) forced_.push_back(i);
    }
    std::sort(order.begin(), order.end());
    for (const auto& [key, c] : order) {
      if (veh_[c] >= 0) continue;  // served as a helper
      const Spot s = Best(c, true);
      if (d_.penalty[c] < 0) {
        if (s.v >= 0) {
          if (!Put(c, s)) return false;
        } else if (!WithHelper(c) && (veh_[c] >= 0 || !Block(c, kFastIlsRxNone))) {
          return false;  // veh_[c] >= 0: c was put, but a constraint fails
        }
        continue;
      }
      if (s.v < 0 && d_.penalty[c] >= kFastIlsRxMust && Below(4) == 0) {
        if (!WithHelper(c) && veh_[c] >= 0) return false;
        continue;
      }
      const int64_t limit = d_.penalty[c] + Uses(-1);
      const bool forced = std::find(forced_.begin(), forced_.end(), c) != forced_.end();
      if (s.v >= 0 && (s.score < limit || forced)) {
        if (!Put(c, s)) return false;
      } else if (Below(16) == 0 && !Block(c, limit) && !consistent_) {
        return false;
      }
    }
    return true;
  }

  // c and another open visit side by side, when neither fits alone or pays
  // alone; limit: penalty of c + present cost of the chains.
  bool Block(int c, int64_t limit) {
    consistent_ = true;
    int64_t best = kFastIlsRxNone;
    int at = -1, on = -1, first = -1, second = -1, tries = 0;
    for (const int h : near_[c]) {
      if (h == c || veh_[h] >= 0) continue;
      if (++tries > 8) break;
      const int64_t gain = limit >= kFastIlsRxNone ? limit
                                                   : limit + std::max<int64_t>(0, d_.penalty[h]);
      for (int v = 0; v < d_.nv; ++v) {
        if (!MayUse(v, c) || !d_.allowed[static_cast<size_t>(v) * d_.n + h]) continue;
        const int64_t rest = Uses(v);
        for (size_t i = 1; i < work_[v].seq.size(); ++i) {
          for (const auto& [x, y] : {std::pair{c, h}, std::pair{h, c}}) {
            trial_.seq = work_[v].seq;
            trial_.seq.insert(trial_.seq.begin() + i, {x, y});
            if (!ev_.Fill(v, &trial_)) continue;
            const int64_t arcs = trial_.arc - work_[v].arc;
            if (arcs + rest >= std::min(best, gain)) continue;
            const int64_t score = arcs + WithRoute(v, trial_);
            if (score < std::min(best, gain)) best = score, at = i, on = v, first = x, second = y;
          }
        }
      }
    }
    if (on < 0) return false;
    std::vector<int>& q = work_[on].seq;
    q.insert(q.begin() + at, {first, second});
    veh_[first] = veh_[second] = on;
    touched_[on] = 1;
    consistent_ = ev_.Fill(on, &work_[on]);
    if (d_.Ruled()) consistent_ = Refresh(false);
    return consistent_;
  }

  // Forced visits and stations that are not needed any more leave.
  void Polish() {
    int64_t cost = -1;
    for (const int c : d_.visits) {
      if (veh_[c] < 0 || d_.penalty[c] < 0 || !touched_[veh_[c]]) continue;
      if (d_.penalty[c] > 0 && std::find(forced_.begin(), forced_.end(), c) == forced_.end()) continue;
      if (cost < 0) cost = Refresh(true) ? Total() : kFastIlsRxNone;
      const int v = veh_[c];
      const std::vector<int> keep = work_[v].seq;
      Take(c);
      const bool ok = ev_.Fill(v, &work_[v]) && Refresh(true);
      const int64_t now = ok ? Total() : kFastIlsRxNone;
      if (now < cost) {
        cost = now;
        continue;
      }
      work_[v].seq = keep;
      veh_[c] = v;
      ev_.Fill(v, &work_[v]);
      Refresh(true);
    }
  }

  // How far the times of q are from the windows (0: maybe feasible).
  int64_t Violation(int v, const std::vector<int>& q) {
    int64_t sum = 0;
    for (size_t i = 1; i < q.size() && !d_.ban.empty(); ++i) {
      if (Banned(q[i - 1], q[i])) sum += joint_unit_;
    }
    for (size_t c = 0; c < d_.chains.size(); ++c) {
      const FastIlsRxEval::Window& w = ev_.windows()[c];
      sum += Violation(d_.chains[c].t, w.lo, w.hi, v, q);
      if (d_.chains[c].y.dim >= 0) sum += Violation(d_.chains[c].y, w.lo2, w.hi2, v, q);
    }
    return sum;
  }
  int64_t Violation(const FastIlsRxDim& x, const std::vector<int64_t>& lo,
                    const std::vector<int64_t>& hi, int v, const std::vector<int>& q) const {
    int64_t sum = 0, a = lo[q[0]], b = std::min(hi[q[0]], x.cap[v]);
    if (a > b) sum += a - b, b = a;
    for (size_t i = 1; i < q.size(); ++i) {
      const int u = q[i - 1], w = q[i];
      const int64_t t = x.Transit(d_.n, v, u, w);
      a += t + x.s0[u];
      b += t + x.s1[u];
      const int64_t l = lo[w], h = std::min(hi[w], x.cap[v]);
      if (b < l || h < l) {
        sum += std::max(l - b, l - h);
        a = b = l;
      } else if (a > h) {
        sum += a - h;
        a = b = h;
      } else {
        a = std::max(a, l);
        b = std::min(b, h);
      }
    }
    return sum;
  }
  // Uses(skip) of the feasible routes only.
  int64_t UsesOk(int skip) {
    int64_t sum = 0;
    for (size_t k = 0; k < d_.chains.size(); ++k) {
      if (!d_.chains[k].Costs()) continue;
      uses_[k].clear();
      for (int v = 0; v < d_.nv; ++v) {
        if (v == skip || !work_[v].Used() || !work_[v].ok) continue;
        uses_[k].push_back({v, &work_[v].ch[k].ends, work_[v].ch[k].transit});
      }
      sum += FastIlsRxChainCost(d_.chains[k], uses_[k]);
    }
    return sum;
  }
  // Puts c where cost + weight x violation grows least, if by less than limit.
  bool PutJoint(int c, double weight, double limit) {
    const double now = static_cast<double>(UsesOk(-1));
    double best = limit;
    int on = -1, at = -1;
    for (int v = 0; v < d_.nv; ++v) {
      if (!MayUse(v, c)) continue;
      const int64_t rest = UsesOk(v);
      const std::vector<int>& q = work_[v].seq;
      const int64_t arcs = work_[v].Used() ? 0 : d_.fixed[v] + d_.Cost(v, q[0], q[1]);
      for (size_t i = 1; i < q.size(); ++i) {
        if (Banned(q[i - 1], c) || Banned(c, q[i]) || Below(16) == 0) continue;
        const double base = static_cast<double>(arcs + d_.Cost(v, q[i - 1], c) + d_.Cost(v, c, q[i]) -
                                                d_.Cost(v, q[i - 1], q[i]) + rest) - now;
        trial_.seq.assign(q.begin(), q.begin() + i);
        trial_.seq.push_back(c);
        trial_.seq.insert(trial_.seq.end(), q.begin() + i, q.end());
        int64_t bad = Violation(v, trial_.seq);
        double score = base + weight * static_cast<double>(bad - broken_[v]);
        if (score >= best) continue;
        if (bad == 0) {
          score = base + (ev_.Fill(v, &trial_)
                              ? static_cast<double>(WithRoute(v, trial_) - rest) -
                                    weight * static_cast<double>(broken_[v])
                              : weight * static_cast<double>(joint_unit_ - broken_[v]));
        }
        if (score < best) best = score, on = v, at = i;
      }
    }
    if (on < 0) return false;
    work_[on].seq.insert(work_[on].seq.begin() + at, c);
    veh_[c] = on;
    touched_[on] = 1;
    ev_.Fill(on, &work_[on]);
    if (d_.Ruled()) Refresh(false);
    Broken();
    return true;
  }
  bool Broken() {
    bool any = false;
    for (int v = 0; v < d_.nv; ++v) {
      broken_[v] = 0;
      if (!touched_[v] || work_[v].ok) continue;
      broken_[v] = std::max<int64_t>(1, Violation(v, work_[v].seq));
      any = true;
    }
    return any;
  }
  // Recreate after RuinJoint; true if every route is feasible at the end.
  bool RecreateJoint() {
    for (const int i : d_.visits) {
      if (veh_[i] >= 0 || std::find(open_.begin(), open_.end(), i) != open_.end()) continue;
      open_.push_back(i);
    }
    for (int k = static_cast<int>(open_.size()) - 1; k > 0; --k) {
      std::swap(open_[k], open_[Below(k + 1)]);
    }
    if (Below(4) == 0 && !d_.chains.empty()) {
      const std::vector<int64_t>& lo = ev_.windows()[0].lo;
      std::stable_sort(open_.begin(), open_.end(), [&](int a, int b) { return lo[a] < lo[b]; });
    }
    forced_.clear();
    const double weight = joint_weight_ * std::exp2(4 * Real() - 2);
    bool broken = Broken();
    for (const int c : open_) {
      const bool must = d_.penalty[c] < 0 || Below(8) == 0;
      if (must && d_.penalty[c] >= 0) forced_.push_back(c);
      const double limit = must ? 1e300 : static_cast<double>(d_.penalty[c]);
      if (!PutJoint(c, weight, limit) && d_.penalty[c] < 0) return false;
    }
    broken = Broken();
    for (size_t k = 0; k < open_.size() && broken; ++k) {  // optional ones that repair
      if (veh_[open_[k]] >= 0) continue;
      if (PutJoint(open_[k], 64 * weight, static_cast<double>(d_.penalty[open_[k]]))) broken = Broken();
    }
    joint_weight_ = std::clamp(joint_weight_ * (broken ? 1.05 : 0.93), 1e-6, 1e12);
    return !broken;
  }
  std::vector<int> forced_;
  bool consistent_ = true;
