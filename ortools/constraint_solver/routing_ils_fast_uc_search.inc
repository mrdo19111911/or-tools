// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25c] user
// constraints: checks of the moves (state: routing_ils_fast_uc_state.inc).
// Called from the Xl* functions (xl_on_ covers uc_on_), so at every place where
// a visit, a pair or a route is given a vehicle or a position:
// - UcSel / UcUpSel + UcGap: one visit into a route (moved to vehicle w);
// - UcPair: a pair; UcUpFits: a whole route on another vehicle;
// - UcPc: a visit left out; UcNetOk, UcAllOk: exact checks.
// A trial never makes a constraint "false for sure" that was not so before.

  // Constraints touched by c1, c2 (0: none) put on route v, moved to vehicle w.
  // Kept until the state or the arguments change.
  void UcList(int v, int w, int c1, int c2) const {
    UcSync();
    if (ukey_[0] == v && ukey_[1] == w && ukey_[2] == c1 && ukey_[3] == c2 &&
        ukey_ver_ == uver_) {
      return;
    }
    ukey_[0] = v, ukey_[1] = w, ukey_[2] = c1, ukey_[3] = c2;
    ukey_ver_ = uver_;
    const FastIlsUc& u = d_.uc;
    ulist_.clear();
    ulist_gap_ = false;
    ++ustamp_;
    const auto add = [&](const std::vector<int>& tops) {
      for (const int t : tops) {
        if (umark_[t] == ustamp_) continue;
        umark_[t] = ustamp_;
        if (UcFalse(t)) continue;  // already false: repaired later or refused
        ulist_.push_back(t);
        ulist_gap_ |= u.by_gap[t] != 0;
      }
    };
    if (c1 > 0) add(u.of_visit[c1]);
    if (c2 > 0) add(u.of_visit[c2]);
    add(u.of_vehicle[v]);
    if (c1 > 0) add(u.end_sums);
    for (const int c : seq_[v]) add(v == w ? u.order_of_visit[c] : u.of_visit[c]);
    if (v != w) {
      add(u.of_vehicle[w]);
      for (const int c : seq_[w]) add(u.of_visit[c]);
    }
  }
  bool UcFalse(int t) const {  // of the state (UcSync), kept until a visit moves
    if (ufalse_[t] == 2) ufalse_[t] = UcValue(t).hi == 0;
    return ufalse_[t] != 0;
  }
  // The constraints of ulist_ with the sequence s on vehicle w (it holds route
  // v and the new visits c1, c2) and, for v != w, the route of w on v.
  bool UcTry(int v, int w, const int* s, int len, int c1, int c2) const {
    if (ulist_.empty()) return true;
    UcWalk(w, s, len);
    if (v != w) {
      UcWalk(v, seq_[w].data(), seq_[w].size());
      usv_ = v;
      usw_ = w;
    }
    for (const int c : {c1, c2}) {
      if (c > 0) UcRoom(c, -1);
    }
    uc1_ = c1;
    uc2_ = c2;
    ucw_ = w;
    bool ok = true;
    for (size_t k = 0; k < ulist_.size() && ok; ++k) {
      ok = UcValue(ulist_[k]).hi != 0;
      if (!ok && k > 0) std::swap(ulist_[k], ulist_[k / 2]);  // likely again
    }
    uc1_ = uc2_ = 0;
    usv_ = usw_ = -3;
    for (const int c : {c1, c2}) {
      if (c > 0) UcRoom(c, 1);
    }
    UcStale(v);
    UcStale(w);
    return ok;
  }

  // Visit c into route v (UcSel); route v moved to vehicle w (UcUpSel, false:
  // no gap fits). Then UcGap(i). Moving a route to a twin vehicle (UcTwins) saves
  // nothing: only tried when the constraints keep c out of route v itself.
  ORT_FAST_COLD void UcSel(int v, int c) const { UcSet(v, v, c); }
  // Vehicles that differ in the user constraints only: same number.
  std::vector<int> UcTwins() const {
    std::vector<int> group(uc_nv_);
    const int nd = d_.num_dims;
    const bool plain = !d_.has_tw && !d_.has_allowed && !d_.td.on() && !d_.rg.on;
    for (int v = 0; v < uc_nv_; ++v) {
      group[v] = v;
      for (int w = 0; w < v && plain && group[v] == v; ++w) {
        if (d_.fixed[v] == d_.fixed[w] && d_.cost_class[v] == d_.cost_class[w] &&
            d_.limit[v] == d_.limit[w] && d_.len_class[v] == d_.len_class[w] &&
            d_.gs_class[v] == d_.gs_class[w] && d_.eb.SameVeh(uc_nv_, v, w) &&
            std::equal(&d_.capacity[v * nd], &d_.capacity[v * nd] + nd,
                       &d_.capacity[w * nd])) {
          group[v] = group[w];
        }
      }
    }
    return group;
  }
  ORT_FAST_COLD bool UcUpSel(int v, int w, int c) const {
    if (utwin_[v] == utwin_[w]) {
      UcSync();
      if (uself_ver_ != uver_ || uself_c_ != c) {
        uself_ver_ = uver_;
        uself_c_ = c;
        std::fill(uself_.begin(), uself_.end(), 0);
      }
      if (uself_[v] == 0) {
        UcSet(v, v, c);
        uself_[v] = ugres_ != 0 ? 1 : 2;
      }
      if (uself_[v] == 1) return false;
    }
    UcSet(v, w, c);
    return ugres_ != 0;
  }
  void UcSet(int v, int w, int c) const {
    UcList(v, w, c, 0);
    ugv_ = v;
    ugw_ = w;
    ugc_ = c;
    ugres_ = 1;
    if (!ulist_.empty()) ugres_ = ulist_gap_ ? 2 : UcAt(0);
  }
  bool UcAt(int i) const {
    const std::vector<int>& s = seq_[ugv_];
    utmp_.assign(s.begin(), s.begin() + i);
    utmp_.push_back(ugc_);
    utmp_.insert(utmp_.end(), s.begin() + i, s.end());
    return UcTry(ugv_, ugw_, utmp_.data(), utmp_.size(), ugc_, 0);
  }
  ORT_FAST_COLD bool UcGap(int i) const {
    return ugres_ == 2 ? UcAt(i) : ugres_ != 0;
  }

  // Pickup c at gap i, delivery c2 at gap j >= i of route v.
  ORT_FAST_COLD bool UcPair(int v, int i, int c, int j, int c2) const {
    UcList(v, v, c, c2);
    if (ulist_.empty()) return true;
    const std::vector<int>& s = seq_[v];
    utmp_.assign(s.begin(), s.begin() + i);
    utmp_.push_back(c);
    utmp_.insert(utmp_.end(), s.begin() + i, s.begin() + j);
    utmp_.push_back(c2);
    utmp_.insert(utmp_.end(), s.begin() + j, s.end());
    return UcTry(v, v, utmp_.data(), utmp_.size(), c, c2);
  }
  // Route v on vehicle w (and the route of w on v).
  ORT_FAST_COLD bool UcUpFits(int v, int w) const {
    UcList(v, w, 0, 0);
    return UcTry(v, w, seq_[v].data(), seq_[v].size(), 0, 0);
  }
  // Penalty of leaving c out (-1: it must be served now).
  ORT_FAST_COLD int64_t UcPc(int c, int64_t pc) const {
    if (pc < 0) return pc;
    UcSync();
    ulist_.clear();
    ukey_ver_ = 0;
    for (const auto* tops : {&d_.uc.of_visit[c], &d_.uc.end_sums}) {
      for (const int t : *tops) {
        if (!UcFalse(t)) ulist_.push_back(t);
      }
    }
    if (ulist_.empty()) return pc;
    UcRoom(c, -1);
    uc1_ = c;
    ucw_ = -1;
    bool ok = true;
    for (size_t k = 0; k < ulist_.size() && ok; ++k) ok = UcValue(ulist_[k]).hi != 0;
    uc1_ = 0;
    UcRoom(c, 1);
    return ok ? pc : -1;
  }

  // Exact checks: the constraints of the touched routes and of the visits
  // removed by the ruin; all of them (Init).
  ORT_FAST_COLD bool UcNetOk() const {
    UcSync();
    ++ustamp_;
    const auto holds = [&](const std::vector<int>& tops) {
      for (const int t : tops) {
        if (umark_[t] == ustamp_) continue;
        umark_[t] = ustamp_;
        if (UcValue(t).lo == 0) return false;
      }
      return true;
    };
    if (!holds(d_.uc.end_sums)) return false;
    for (const int v : touched_) {
      if (!holds(d_.uc.of_vehicle[v])) return false;
      for (const int c : seq_[v]) {
        if (!holds(d_.uc.of_visit[c])) return false;
      }
    }
    for (const int c : removed_) {
      if (!holds(d_.uc.of_visit[c])) return false;
    }
    return true;
  }
  ORT_FAST_COLD bool UcAllOk() const {
    std::fill(uwait_.begin(), uwait_.end(), 0);
    std::fill(ulast_.begin(), ulast_.end(), -3);
    std::fill(ufalse_.begin(), ufalse_.end(), 2);
    ++uver_;
    for (int v = 0; v < d_.num_vehicles; ++v) UcStale(v);
    UcSync();
    for (int t = 0; t < static_cast<int>(d_.uc.tops.size()); ++t) {
      if (UcValue(t).lo == 0) return false;
    }
    return true;
  }

  mutable std::vector<int> ulist_, utmp_;
  mutable bool ulist_gap_ = false;
  mutable int ukey_[4] = {-1, -1, -1, -1};
  mutable int64_t ukey_ver_ = 0, ustamp_ = 0;
  mutable std::vector<int64_t> umark_ = std::vector<int64_t>(d_.uc.tops.size(), 0);
  const std::vector<int> utwin_ = UcTwins();
  mutable std::vector<char> uself_ = std::vector<char>(uc_nv_, 0);
  mutable int64_t uself_ver_ = 0;
  mutable int uself_c_ = 0;
  mutable int ugv_ = 0, ugw_ = 0, ugc_ = 0, ugres_ = 1;
