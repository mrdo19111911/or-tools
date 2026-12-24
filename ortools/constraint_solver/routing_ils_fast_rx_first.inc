// Fragment of class FastIlsRxSearch (routing_ils_fast_rx_search.inc): [d25g]
// first routes, when those of CP have no schedule: guided ejection. A visit that
// stays out gets heavier at every iteration; it may push out lighter ones. With
// bounded waiting a late visit only fits behind others that use up the time, so
// neither the arc costs nor one insertion at a time tell which one is hard: part
// of the iterations insert at random vehicles instead of the cheapest ones.
 public:
  // Mandatory visits: those of penalty >= kFastIlsRxMust (they may be left out
  // here). True when all are served; then best_routes() has the routes.
  // `go` (may be null) says whether to go on.
  bool First(double seconds, const std::function<bool()>& go) {
    const absl::Time begin = absl::Now();
    weight_.assign(d_.n, 0);
    for (const int i : d_.visits) weight_[i] = d_.penalty[i] >= kFastIlsRxMust;
    std::fill(veh_.begin(), veh_.end(), -1);
    for (int v = 0; v < d_.nv; ++v) {
      work_[v].seq = {d_.start[v], d_.end[v]};
      if (!ev_.Fill(v, &work_[v]) && !d_.Ruled()) return false;
    }
    if (!Refresh(false)) return false;
    Commit();
    int64_t out = Missing();
    for (int64_t it = 0;; ++it) {
      if (it % 8 == 0 && (absl::ToDoubleSeconds(absl::Now() - begin) >= seconds ||
                          (go && !go()))) {
        return false;
      }
      any_ = Below(100) < 60;
      seed_ = out_list_.empty() || Below(2) == 0 ? -1 : out_list_[Below(out_list_.size())];
      bool ok = Ruin() && Refill();
      if (ok && Missing() > 0 && Below(2) == 0) ok = Eject(out_list_[Below(out_list_.size())]);
      for (int v = 0; v < d_.nv; ++v) ok = ok && work_[v].ok;
      const int64_t now = ok ? Missing() : 0;
      if (ok && now == 0) ok = Refresh(true);  // all user constraints
      // Never heavier, except for one light visit now and then.
      if (ok && now <= out + (Below(50) == 0 ? out / 8 : 0)) {
        for (int v = 0; v < d_.nv; ++v) {
          if (touched_[v]) cur_[v] = work_[v];
        }
        cur_veh_ = veh_;
        if (d_.Ruled()) cur_win_ = ev_.windows();
        out = now;
        if (out == 0) {
          Commit();
          return true;
        }
      } else {
        for (int v = 0; v < d_.nv; ++v) {
          if (touched_[v]) work_[v] = cur_[v];
        }
        veh_ = cur_veh_;
        if (d_.Ruled()) ev_.windows() = cur_win_;
      }
      std::fill(touched_.begin(), touched_.end(), 0);
      if (it % 100 == 99) {  // old weights fade: else each exchange takes longer
        for (const int i : d_.visits) weight_[i] = (weight_[i] + 1) / 2;
      }
      out = Missing();
      for (const int c : out_list_) ++weight_[c], ++out;
    }
  }

 private:
  // Weight of the mandatory visits left out, listed in out_list_.
  int64_t Missing() {
    out_list_.clear();
    int64_t sum = 0;
    for (const int i : d_.visits) {
      if (veh_[i] < 0 && weight_[i] > 0) out_list_.push_back(i), sum += weight_[i];
    }
    return sum;
  }

  // The cheapest spot of c on a random vehicle.
  Spot Any(int c) {
    Spot best;
    const int from = Below(d_.nv);
    for (int k = 0; k < d_.nv && best.v < 0; ++k) {
      const int v = (from + k) % d_.nv;
      if (MayUse(v, c)) Scan(c, v, Uses(v), true, &best);
    }
    return best;
  }

  // Puts back what fits: mostly the heavy visits first.
  bool Refill() {
    const int kind = Below(4);
    std::vector<std::pair<int64_t, int>> order;
    for (const int i : d_.visits) {
      if (veh_[i] >= 0 || (weight_[i] == 0 && Below(8) != 0)) continue;
      int64_t key = rnd_() & 0xffff;
      if (kind <= 1) key -= weight_[i] << 16;
      if (kind == 2 && !d_.chains.empty()) key = ev_.windows()[0].lo[i];
      order.push_back({key, i});
    }
    std::sort(order.begin(), order.end());
    for (const auto& [key, c] : order) {
      if (veh_[c] >= 0) continue;
      const Spot s = any_ ? Any(c) : Best(c, true);
      if (s.v >= 0) {
        if (!Put(c, s)) return false;
      } else if (weight_[c] > 0 && Below(8) == 0) {
        if (Below(2) == 0 ? !Block(c, kFastIlsRxNone) && !consistent_
                          : !WithHelper(c) && veh_[c] >= 0) {
          return false;
        }
      }
    }
    return true;
  }

  // Puts c in place of up to 3 visits in a row next to it, the lightest ones,
  // lighter than c. False only if a user constraint fails.
  bool Eject(int c) {
    int64_t least = weight_[c];
    int on = -1, at = -1, num = 0, ties = 0;
    for (int v = 0; v < d_.nv; ++v) {
      if (!MayUse(v, c)) continue;
      const std::vector<int>& q = work_[v].seq;
      const int len = q.size();
      for (int i = 1; i < len; ++i) {  // q[i .. i + k) leave
        int64_t sum = 0;
        for (int k = 0; k <= 3 && i + k < len; ++k) {
          if (k > 0) sum += weight_[q[i + k - 1]];
          if (sum > least) break;
          for (int j = 0; j <= k; ++j) {  // one of them may stay, before or after c
            if (j > 0 && j < k) continue;
            const int stay = k < 2 ? -1 : j == 0 ? q[i] : q[i + k - 1];
            const int64_t w = sum - (stay < 0 ? 0 : weight_[stay]);
            if (w > least || (k < 2 && j > 0)) continue;
            trial_.seq.assign(q.begin(), q.begin() + i);
            if (stay >= 0 && j == 0) trial_.seq.push_back(stay);
            trial_.seq.push_back(c);
            if (stay >= 0 && j == k) trial_.seq.push_back(stay);
            trial_.seq.insert(trial_.seq.end(), q.begin() + i + k, q.end());
            if (!ev_.Fill(v, &trial_)) continue;
            if (w == least && Below(++ties) != 0) continue;
            if (w < least) ties = 1;
            least = w, on = v, at = i, num = k;
            best_seq_ = trial_.seq;
          }
        }
      }
    }
    if (on < 0) return true;
    for (int i = at; i < at + num; ++i) veh_[work_[on].seq[i]] = -1;
    for (const int i : best_seq_) {
      if (i < d_.size && i != d_.start[on]) veh_[i] = on;
    }
    work_[on].seq = best_seq_;
    touched_[on] = 1;
    const bool ok = ev_.Fill(on, &work_[on]);
    return d_.Ruled() ? Refresh(false) : ok;
  }

  bool any_ = false;
  std::vector<int64_t> weight_;
  std::vector<int> out_list_, best_seq_;
