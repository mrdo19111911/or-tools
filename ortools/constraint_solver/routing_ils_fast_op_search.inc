// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25h]
// vehicles opened by a group of left-out visits.
// An insertion pays the whole price of an empty vehicle (fixed cost, arcs from
// and to the depot), so when every penalty is below that price no left-out
// visit ever opens a vehicle, even if a few of them together would pay for it:
// once the annealing has closed too many vehicles, it cannot come back.
// In 1 iteration of kOpEvery (while something is left out) the ruin also takes
// the left-out visits around one of them, and an optional visit sees an empty
// vehicle at price / op_div_, the share of one of op_div_ visits. The next
// visits of the group then only pay their detour. In 1 other iteration of
// kOpEvery a whole route is removed (OpClose), sometimes together with such a
// group (a swap). With automatic temperatures both run from the start (the fleet
// is settled while it is hot: starting late left too few vehicles). Given
// temperatures may be cold from the start: then groups that pay on the loose
// routes of an early solution would freeze too many vehicles, so both wait for
// the share kOpStart of the time. Only the choices of the
// insertion change: the cost of the move and its acceptance stay exact, so an
// opening that does not pay is refused like any other bad move.
// Off (one test per iteration) for models without optional visits.
  static constexpr int kOpEvery = 32;
  static constexpr int kOpSortEvery = 4;
  static constexpr int kOpMaxGroup = 40;
  static constexpr double kOpStart = 0.3;

  // c is out and has a penalty.
  bool OpOut(int c) const {
    return unserved_flag_[c] == 1 &&
           (d_.penalty[c] > 0 || (pdo_ && d_.penalty[d_.sibling[c]] > 0)) &&
           !(rg_on_ && d_.rg.stn[c]);
  }
  void OpPull(int c) {
    if (pull_stamp_[c] == ruin_stamp_) return;  // already taken by Ruin()
    pull_stamp_[c] = ruin_stamp_;
    pulled_.push_back(c);
    removed_.push_back(c);
    if (pdo_ && d_.sibling[c] != 0) {
      const int s = d_.sibling[c];
      pull_stamp_[s] = ruin_stamp_;
      pulled_.push_back(s);
      removed_.push_back(s);
    }
    if (!d_.grp.empty() && d_.grp[c] != 0) PullGroupMates(c);
  }
  // The opposite move: a whole route (the shorter one of two) goes back to the
  // recreate, or cheap openings would leave too many vehicles (a ruined string
  // rarely empties a long route). Half of the time it may come back as another
  // group (op_try_).
  void OpClose() {
    if (rl_on_ || rt_on_ || pa_any_ || active_.size() < 2) return;
    int v = -1;
    for (int t = 0; t < 2; ++t) {
      const int w = active_[RandInt(active_.size())];
      if (seq_[w].empty() || lk_[w] > 0) continue;
      if (v < 0 || seq_[w].size() < seq_[v].size()) v = w;
    }
    if (v < 0) return;
    Touch(v);
    const int units = seq_[v].size() / (pdo_ ? 2 : 1);
    for (const int c : seq_[v]) RemoveCustomer(v, c);
    seq_[v].clear();
    RebuildArcs(v);
    emptied_.push_back(v);
    --used_;
    op_try_ = units >= 2 && RandInt(2) == 0;
    if (op_try_) op_div_ = 2 + RandInt(units - 1);
  }
  // Penalty per unit of load; mandatory visits first.
  double OpKey(int c) const {
    const int64_t p = d_.penalty[c];
    if (p < 0) return 1e300;
    const int64_t dem = d_.num_dims > 0 ? d_.demand[static_cast<size_t>(c) * d_.num_dims] : 1;
    return static_cast<double>(p) / std::max<double>(1.0, std::abs(dem));
  }
  // End of SortRemoved: in 1 of kOpSortEvery recreates (while something is left
  // out) the visits that are worth the most per unit choose first. The other
  // orders ignore the penalties: cheap visits then took the last room. Not
  // for optional pairs (no gain: the load is not a knapsack there).
  void OpSort() {
    if (pdo_ || unserved_.empty() || removed_.size() < 2 || RandInt(kOpSortEvery) != 0) return;
    std::stable_sort(removed_.begin(), removed_.end(),
                     [this](int a, int b) { return OpKey(a) > OpKey(b); });
  }
  // Run, after Ruin().
  void OpRuin() {
    op_try_ = false;
    if (probe_on_ || !op_late_) return;
    const int r = RandInt(kOpEvery);
    if (r > 1) return;
    if (r == 1 || used_ >= max_routes_) OpClose();
    // Plain opening, or a swap: a route closed and a group taken together.
    if ((r == 1 && !op_try_) || unserved_.size() < 2 || used_ >= max_routes_) return;
    const int seed = unserved_[RandInt(unserved_.size())];
    const int served = d_.m - static_cast<int>(unserved_.size());
    const int unit = pdo_ ? 2 : 1;
    const int avg = used_ > 0 ? served / used_ / unit : 0;
    const int most = avg > 0 ? std::clamp(2 * avg, 12, kOpMaxGroup) : kOpMaxGroup;
    const int want = 2 + RandInt(most - 1);
    int got = 0;
    if (OpOut(seed)) OpPull(seed), ++got;
    for (const int c : d_.neighbors[seed]) {
      if (got >= want) break;
      if (OpOut(c)) OpPull(c), ++got;
    }
    if (got < 2) return;
    op_try_ = true;
    op_div_ = 2 + RandInt(got - 1);
  }
  // Price of an insertion of c that opens a vehicle, as seen by the choices.
  int64_t OpPrice(int64_t price, int c) const {
    return op_try_ && price > 0 && d_.penalty[c] >= 0 ? price / op_div_ : price;
  }
  // InsertPairEval: reduction for the pair (p, q) in the empty vehicle v.
  int64_t OpPairCut(int v, int p, int q) const {
    const size_t n = d_.m + 1;
    const int64_t* dm = d_.Dist(d_.cost_class[v]);
    const int64_t price = d_.fixed[v] + dm[p] + dm[p * n + q] + dm[q * n];
    return price - OpPrice(price, p);
  }

  // Members (initialized after d_).
  const bool op_on_ = d_.has_optional;
  bool op_try_ = false;  // this recreate
  bool op_late_ = false;  // may run now
  int op_div_ = 1;
