// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot20]
// multi disjunctions (data: FastIlsData::dj, routing_ils_fast_disj_data.inc)
// and the hooks shared with the same-activity groups
// (routing_ils_fast_sameact.inc). Every hook is behind `if (dj_any_)`.
// Counts: djc_[g] = active members of disjunction g in the current solution
// (djr_[c] = 1 iff c is counted), djw_[g] the same during a move, valid for
// the disjunctions of dj_touch_ (djs_[g] == rc_stamp_). The recreate drops a
// member of a full disjunction at once (DjPre), prices the others by the
// penalty their insertion saves (DjPc), counts the inserted ones (DjTake) and
// rejects the move if a mandatory disjunction is not full (DjEnd). The cost
// change is exact: sum over dj_touch_ of Cost(g, djw_) - Cost(g, djc_)
// (DjDelta), O(touched disjunctions). The ruin pulls a random member of the
// disjunctions of a removed member half of the time (DjAfterRuin), so other
// members get a chance to replace it.
  bool dj_any_ = false;
  bool dj_pc_ = false;  // [d25c] dj_any_ or user constraints: one test in the scan
  std::vector<int64_t> djc_, djw_, djs_;
  std::vector<int64_t> djp_;  // members of g in removed_ not handled yet
  std::vector<int> dj_touch_;
  std::vector<char> djr_;
  // req_[c]: c is in a mandatory disjunction with card == size (always
  // served); hreq_[g]: disjunction g has such a member.
  std::vector<char> req_, hreq_;
  static constexpr int64_t kDjBig = kFastIlsInfinity / 2;

  // Constructor hook (last line of the constructor).
  void DjSetup() {
    dj_any_ = d_.dj.Any();
    dj_pc_ = dj_any_ || d_.uc.on;  // [d25c]
    if (!dj_any_) return;
    const int ng = d_.dj.Num();
    djc_.assign(ng, 0);
    djw_.assign(ng, 0);
    djs_.assign(ng, -1);
    djp_.assign(ng, 0);
    djr_.assign(d_.m + 1, 0);
    req_.assign(d_.m + 1, 0);
    hreq_.assign(ng, 0);
    const FastIlsDisj& x = d_.dj;
    for (int g = 0; g < ng; ++g) {
      if (x.pen[g] >= 0 || x.card[g] != x.first[g + 1] - x.first[g]) continue;
      for (int k = x.first[g]; k < x.first[g + 1]; ++k) req_[x.mem[k]] = 1;
    }
    for (int g = 0; g < ng; ++g) {
      for (int k = x.first[g]; k < x.first[g + 1]; ++k) hreq_[g] |= req_[x.mem[k]];
    }
    SaSetup();
  }
  void DjTouchG(int g) {
    if (djs_[g] == rc_stamp_) return;
    djs_[g] = rc_stamp_;
    djw_[g] = djc_[g];
    djp_[g] = 0;
    dj_touch_.push_back(g);
  }
  // Counts from route_of_ (false: a disjunction above its cardinality).
  bool DjRecount() {
    const FastIlsDisj& x = d_.dj;
    std::fill(djc_.begin(), djc_.end(), 0);
    for (int c = 1; c <= d_.m; ++c) {
      djr_[c] = route_of_[c] >= 0;
      if (!djr_[c] || !x.IsMultiNode(c)) continue;
      for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) ++djc_[x.of[k]];
    }
    std::fill(djs_.begin(), djs_.end(), -1);
    dj_touch_.clear();
    for (int g = 0; g < x.Num(); ++g) {
      if (djc_[g] > x.card[g]) return false;
    }
    return true;
  }
  // LoadRoutes hook (before its recreate). Every other Init attempt leaves
  // the same-activity groups out at first (SaPc), as grp_init_drop_ does.
  bool DjLoadReset() {
    sa_init_drop_ = (++dj_loads_ & 1) == 0;
    return DjRecount();
  }
  // Init hook (after the left-out visits): exact counts and penalties of the
  // initial solution; false if it breaks a disjunction or a group.
  bool DjInitPen() {
    sa_init_drop_ = false;
    if (!DjRecount()) return false;
    const FastIlsDisj& x = d_.dj;
    for (int g = 0; g < x.Num(); ++g) {
      if (x.pen[g] < 0 && djc_[g] != x.card[g]) return false;
      pen_ += x.Cost(g, djc_[g]);
    }
    return SaInitOk();
  }
  // Ruin hook (Run, after Ruin).
  void DjAfterRuin() {
    SaAfterRuin();
    const FastIlsDisj& x = d_.dj;
    if (!x.Multi()) return;
    const size_t n0 = removed_.size();
    for (size_t i = 0; i < n0; ++i) {
      const int c = removed_[i];
      if (!x.IsMultiNode(c) || (rng_() & 1)) continue;
      for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) {
        const int g = x.of[k];
        // PENALIZE_ONCE: up to card - 1 tries (the penalty is only saved
        // with card members served).
        const int64_t tries = x.once[g] ? std::min<int64_t>(x.card[g], 4) - (x.card[g] > 1) : 1;
        for (int64_t t = 0; t < std::max<int64_t>(1, tries); ++t) {
          const int e = x.mem[x.first[g] + RandInt(x.first[g + 1] - x.first[g])];
          if (unserved_flag_[e] == 1 && pull_stamp_[e] != ruin_stamp_) {
            pull_stamp_[e] = ruin_stamp_;
            pulled_.push_back(e);
            removed_.push_back(e);
          }
        }
      }
    }
  }
  // Recreate hook (start, after ++rc_stamp_): counts without the removed
  // members.
  void DjBegin() {
    dj_touch_.clear();
    comp_end_ = comp_redo_ = -1;
    const FastIlsDisj& x = d_.dj;
    if (!x.Multi()) return;
    for (const int c : removed_) {
      if (!x.IsMultiNode(c)) continue;
      for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) {
        DjTouchG(x.of[k]);
        ++djp_[x.of[k]];
        djw_[x.of[k]] -= djr_[c];
      }
    }
  }
  // RecreateScan hook (before the scans of c): 0 scan, 1 leave c out now
  // (full disjunction, group left out), 2 reject the move (c forced active
  // in a full disjunction).
  int DjPre(int c) {
    const FastIlsDisj& x = d_.dj;
    if (!x.sa.empty() && x.sa[c] != 0 && SaPre(c)) return 1;
    if (!x.IsMultiNode(c)) return 0;
    for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) {
      DjTouchG(x.of[k]);
      --djp_[x.of[k]];
    }
    for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) {
      const int g = x.of[k];
      if (djw_[g] >= x.card[g]) return d_.penalty[c] < 0 || req_[c] ? 2 : 1;
    }
    if (req_[c]) return 0;
    // Leave c out if the free places of one of its disjunctions are needed
    // by always-served members not inserted yet.
    for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) {
      const int g = x.of[k];
      if (!hreq_[g]) continue;
      int64_t need = djw_[g];
      for (int j = x.first[g]; j < x.first[g + 1]; ++j) {
        const int e = x.mem[j];
        need += e != c && req_[e] && route_of_[e] < 0;
      }
      if (need >= x.card[g]) return d_.penalty[c] < 0 ? 2 : 1;
    }
    return 0;
  }
  // RecreateScan hook: price of leaving c out (-1: must be inserted).
  // Mandatory disjunction: kDjBig (left out only if it fits nowhere; DjEnd
  // checks the count). PENALIZE_ONCE with card > 1: the penalty is shared
  // by the missing members (a heuristic price; the cost stays exact).
  int64_t DjPc(int c, int64_t pc) {
    const FastIlsDisj& x = d_.dj;
    if (!x.sa.empty() && x.sa[c] != 0) return SaPc(c, pc);
    if (pc < 0 || !x.IsMultiNode(c)) return pc;
    int64_t p = 0;
    for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) {
      const int g = x.of[k];
      if (x.pen[g] < 0) return kDjBig;
      // PENALIZE_ONCE: full penalty if the members at hand can fill g,
      // else a share of it.
      const int64_t miss = std::max<int64_t>(1, x.card[g] - djw_[g]);
      const bool fill = djw_[g] + 1 + djp_[g] >= x.card[g];
      p += x.once[g] && !fill ? x.pen[g] / miss : x.pen[g];
    }
    return std::min(p, kDjBig);
  }
  // RecreateScan hooks: c left out / c inserted.
  void DjDropped(int c) {
    if (!d_.dj.sa.empty() && d_.dj.sa[c] != 0) SaDropped(c);
  }
  void DjTake(int c) {
    const FastIlsDisj& x = d_.dj;
    if (!x.IsMultiNode(c)) return;
    for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) ++djw_[x.of[k]];
  }
  // [dot20b] Cheapest member. A visit of a disjunction with cardinality 1
  // competes with the other members waiting after it in removed_ (moved
  // right behind it): each is scanned in turn (DjCompStep records its best
  // insertion cost instead of inserting it), then the cheapest is scanned
  // again and inserted as usual, the others are left out. Without it the
  // first member in the order took the place whatever it cost.
  int64_t comp_lo_ = 0, comp_end_ = -1, comp_win_ = -1, comp_redo_ = -1;
  int64_t comp_best_ = 0;
  bool DjCompOk(int c) const {
    const FastIlsDisj& x = d_.dj;
    return x.IsMultiNode(c) && x.ofirst[c + 1] - x.ofirst[c] == 1 &&
           x.card[x.of[x.ofirst[c]]] == 1 && (x.sa.empty() || x.sa[c] == 0) &&
           (d_.grp.empty() || d_.grp[c] == 0);
  }
  // RecreateScan hook (c = removed_[ri] passed DjPre).
  void DjCompStart(size_t ri) {
    if (static_cast<int64_t>(ri) == comp_redo_) {
      comp_redo_ = -1;
      return;
    }
    if (comp_end_ >= 0 || pd_ || !DjCompOk(removed_[ri])) return;
    const FastIlsDisj& x = d_.dj;
    const int g = x.of[x.ofirst[removed_[ri]]];
    size_t end = ri;
    for (size_t j = ri + 1; j < removed_.size(); ++j) {
      const int e = removed_[j];
      if (DjCompOk(e) && x.of[x.ofirst[e]] == g) {
        std::swap(removed_[++end], removed_[j]);
      }
    }
    if (end == ri) return;
    comp_lo_ = ri;
    comp_end_ = end;
    comp_win_ = -1;
    comp_best_ = kFastIlsInfinity;
  }
  // RecreateScan hook (after the scans of removed_[ri], in a competition):
  // the next index - 1 to scan, -2 to reject the move.
  int64_t DjCompStep(size_t ri, int64_t cost) {
    const int64_t i = static_cast<int64_t>(ri);
    if (cost < comp_best_) {
      comp_best_ = cost;
      comp_win_ = i;
    }
    if (i < comp_end_) return i;
    comp_end_ = -1;
    const FastIlsDisj& x = d_.dj;
    const int g = x.of[x.ofirst[removed_[ri]]];
    if (comp_win_ < 0) {  // no member fits anywhere
      if (x.pen[g] < 0) return -2;
      for (int64_t j = comp_lo_; j <= i; ++j) dropped_now_.push_back(removed_[j]);
      return i;
    }
    std::swap(removed_[comp_win_], removed_[ri]);
    for (int64_t j = comp_lo_; j < i; ++j) dropped_now_.push_back(removed_[j]);
    ++djp_[g];  // DjPre runs again for the winner
    comp_redo_ = i;
    return i - 1;
  }
  // Recreate hook (end): false if a mandatory disjunction is not full or a
  // group is half served.
  bool DjEnd() {
    const FastIlsDisj& x = d_.dj;
    for (const int g : dj_touch_) {
      if (djw_[g] > x.card[g] || (x.pen[g] < 0 && djw_[g] != x.card[g])) {
        return false;
      }
    }
    return SaEnd();
  }
  // Run hook: change of the disjunction costs if the move is accepted.
  int64_t DjDelta() const {
    const FastIlsDisj& x = d_.dj;
    int64_t delta = 0;
    for (const int g : dj_touch_) {
      delta += x.Cost(g, djw_[g]) - x.Cost(g, djc_[g]);
    }
    return delta;
  }
  // Run hook (accepted move, after CommitUnserved).
  void DjCommit() {
    pen_ += DjDelta();
    for (const int g : dj_touch_) djc_[g] = djw_[g];
    dj_touch_.clear();
    for (const int c : removed_) djr_[c] = route_of_[c] >= 0;
  }
  // Self-check (ORT_ILS_FAST_CHECK / harness): counts and penalty of the
  // best solution recomputed from scratch.
  int64_t DjBestCost(bool* ok) const {
    const FastIlsDisj& x = d_.dj;
    std::vector<int64_t> cnt(x.Num(), 0);
    for (const auto& s : best_seq_) {
      for (const int c : s) {
        if (!x.IsMultiNode(c)) continue;
        for (int k = x.ofirst[c]; k < x.ofirst[c + 1]; ++k) ++cnt[x.of[k]];
      }
    }
    int64_t cost = 0;
    for (int g = 0; g < x.Num(); ++g) {
      if (cnt[g] > x.card[g] || (x.pen[g] < 0 && cnt[g] != x.card[g])) {
        *ok = false;
      }
      cost += x.Cost(g, cnt[g]);
    }
    return cost;
  }
