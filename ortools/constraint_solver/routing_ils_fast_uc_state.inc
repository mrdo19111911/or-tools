// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25c] state
// of the user constraints (FastIlsData::uc) and their evaluation.
// Values of the atoms: from route_of_ and, per route, the walk UcWalk (cumuls,
// next, end cumuls; redone when marked stale by XlDirty). During a recreate a
// visit not placed yet ("pending") can still go anywhere, so its atoms are
// ranges: a constraint whose range is {0} can only be repaired by moving other
// visits, the insertion is refused; when nothing is pending the value is exact.
// The final UcNetOk / UcAllOk are the exact checks of the search.

  ORT_FAST_COLD void UcDirty(int v) const {
    ++uver_;
    UcStale(v);
  }
  void UcStale(int v) const {
    if (ud_[v]) return;
    ud_[v] = 1;
    udl_.push_back(v);
  }
  // Cumuls, next and end cumuls of the route s run by vehicle w.
  void UcWalk(int w, const int* s, int len) const {
    const FastIlsUc& u = d_.uc;
    const size_t n = d_.m + 1;
    for (int k = 0; k < u.num_dims; ++k) {
      const int64_t* arc = u.arc[k].data() + n * n * u.cls[k][w];
      int64_t* cum = ucum_.data() + k * n;
      int64_t x = u.first[k][w];
      size_t prev = 0;
      for (int i = 0; i < len; ++i) {
        x += arc[prev * n + s[i]];
        cum[s[i]] = x;
        prev = s[i];
      }
      uend_[static_cast<size_t>(k) * d_.num_vehicles + w] = x + arc[prev * n];
    }
    if (u.next) {
      for (int i = 0; i + 1 < len; ++i) unext_[s[i]] = u.index_of[s[i + 1]];
      if (len > 0) unext_[s[len - 1]] = u.end_of[w];
      ufirst_[w] = len > 0 ? u.index_of[s[0]] : u.end_of[w];
    }
    ulen_[w] = len;
  }
  // Brings the walks and the pending visits up to date.
  void UcSync() const {
    // A trial only borrows the walks (no new version): the values kept in
    // ufalse_ stay right.
    const bool moved = uver_ != usync_;
    for (const int v : udl_) {
      ud_[v] = 0;
      UcWalk(v, seq_[v].data(), seq_[v].size());
      if (!moved) continue;
      UcForget(d_.uc.of_vehicle[v]);
      for (const int c : seq_[v]) {
        UcForget(ulast_[c] == v ? d_.uc.order_of_visit[c] : d_.uc.of_visit[c]);
        ulast_[c] = v;
      }
    }
    udl_.clear();
    for (; udrop_ < dropped_now_.size(); ++udrop_) {
      uwait_[dropped_now_[udrop_]] = 0;
      ++uver_;
    }
    if (uver_ == usync_) return;
    usync_ = uver_;
    upend_ = 0;
    std::fill(uroom_.begin(), uroom_.end(), 0);
    for (const int c : removed_) {
      const int now = UcVehicle(c);
      if (now != ulast_[c]) UcForget(d_.uc.of_visit[c]);
      ulast_[c] = now;
      if (now == -2) UcRoom(c, 1);
    }
    UcForget(d_.uc.end_sums);
  }
  void UcForget(const std::vector<int>& tops) const {
    for (const int t : tops) ufalse_[t] = 2;
  }
  void UcRoom(int c, int sign) const {
    upend_ += sign;
    for (int k = 0; k < d_.uc.num_dims; ++k) {
      if (!d_.uc.load[k].empty()) {
        uroom_[k] += sign * std::max<int64_t>(0, d_.uc.load[k][c]);
      }
    }
  }
  // Start of a recreate: the removed visits are pending.
  ORT_FAST_COLD void UcBegin() const {
    std::fill(uwait_.begin(), uwait_.end(), 0);
    for (const int c : uprev_) {  // may have been left out again (rollback)
      UcForget(d_.uc.of_visit[c]);
      ulast_[c] = -3;
    }
    uprev_ = removed_;
    for (const int c : removed_) uwait_[c] = 1;
    udrop_ = 0;
    ++uver_;
  }

  // Vehicle of visit c (-1: left out, -2: pending), with the trial at hand.
  int UcVehicle(int c) const {
    if (c == uc1_ || c == uc2_) return ucw_;
    const int r = route_of_[c];
    if (r < 0) return uwait_[c] ? -2 : -1;
    return r == usv_ ? usw_ : r == usw_ ? usv_ : r;
  }
  FastIlsUcRange UcAtom(const FastIlsUcNode& x) const {
    const FastIlsUc& u = d_.uc;
    if (x.a < 0) {  // a vehicle
      const int v = -1 - x.a;
      if (x.op == kUcUsed) return {ulen_[v] > 0, ulen_[v] > 0 || upend_ > 0};
      if (x.op == kUcNext) {
        return upend_ > 0 ? FastIlsUcRange{0, kFastIlsUcMax}
                          : FastIlsUcRange{ufirst_[v], ufirst_[v]};
      }
      const int64_t e = uend_[static_cast<size_t>(x.dim) * d_.num_vehicles + v];
      if (upend_ == 0) return {e, e};
      const int64_t hi = u.load[x.dim].empty()
                             ? u.cap[x.dim][v]
                             : std::min(u.cap[x.dim][v], e + uroom_[x.dim]);
      return {e, std::max(e, hi)};
    }
    const int v = UcVehicle(x.a);
    const bool wait = v == -2;
    switch (x.op) {
      case kUcVeh:
        return wait ? FastIlsUcRange{d_.penalty[x.a] >= 0 ? -1 : 0,
                                     d_.num_vehicles - 1}
                    : FastIlsUcRange{v, v};
      case kUcAct:
        return wait ? FastIlsUcRange{d_.penalty[x.a] < 0, 1}
                    : FastIlsUcRange{v >= 0, v >= 0};
      case kUcNext: {
        if (wait) return {0, kFastIlsUcMax};
        const int64_t y = v < 0 ? u.index_of[x.a] : unext_[x.a];
        return {y, y};
      }
      default: {
        if (v < 0) return {kFastIlsUcMin / 4, kFastIlsUcMax / 4};
        const int64_t y = ucum_[static_cast<size_t>(x.dim) * (d_.m + 1) + x.a];
        return {y, y};
      }
    }
  }
  FastIlsUcRange UcValue(int t) const {
    return FastIlsUcEval(
        d_.uc.nodes, d_.uc.tops[t],
        [this](const FastIlsUcNode& x) { return UcAtom(x); },
        [this](const FastIlsUcNode& x) {
          if (d_.uc.load[x.dim].empty()) return kFastIlsUcMax;
          return CapProd(uroom_[x.dim],
                         *std::max_element(x.coef.begin(), x.coef.end()));
        });
  }

  // Members (initialized after d_).
  const bool uc_on_ = d_.uc.on;
  const int uc_nv_ = uc_on_ ? d_.num_vehicles : 0;
  const int uc_n_ = uc_on_ ? d_.m + 1 : 0;
  mutable std::vector<char> ud_ = std::vector<char>(uc_nv_, 0);
  mutable std::vector<int> udl_, uprev_;  // uprev_: last removed_
  mutable std::vector<int64_t> ucum_ =
      std::vector<int64_t>(static_cast<size_t>(uc_n_) * d_.uc.num_dims, 0);
  mutable std::vector<int64_t> uend_ =
      std::vector<int64_t>(static_cast<size_t>(uc_nv_) * d_.uc.num_dims, 0);
  mutable std::vector<int64_t> unext_ = std::vector<int64_t>(uc_n_, 0);
  mutable std::vector<int64_t> ufirst_ = std::vector<int64_t>(uc_nv_, 0);
  mutable std::vector<int> ulen_ = std::vector<int>(uc_nv_, 0);
  mutable std::vector<char> uwait_ = std::vector<char>(uc_n_, 0);
  mutable std::vector<int64_t> uroom_ = std::vector<int64_t>(d_.uc.num_dims, 0);
  mutable std::vector<int> ulast_ = std::vector<int>(uc_n_, -3);  // UcVehicle
  // Per top: certainly false (1) or not (0) in the current state, 2: unknown.
  mutable std::vector<char> ufalse_ = std::vector<char>(d_.uc.tops.size(), 2);
  mutable size_t udrop_ = 0;
  mutable int upend_ = 0;                  // pending visits
  mutable int64_t uver_ = 1, usync_ = 0;   // state / synchronized version
  // Trial: visits uc1_, uc2_ on vehicle ucw_, routes usv_ and usw_ exchanged.
  mutable int uc1_ = 0, uc2_ = 0, ucw_ = -1, usv_ = -3, usw_ = -3;
