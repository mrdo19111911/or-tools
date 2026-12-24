// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25k]
// price of the room taken by a visit.
// The recreate inserts an optional visit as soon as its cheapest insertion
// costs less than its penalty. When the vehicles are full that is not enough:
// a visit worth little may take the room of a better one handled after it.
// So in 1 recreate of kPsEvery the visit must also pay for the room it takes,
// at a random price below what one of the left-out visits would give for it
// (its penalty per unit of load). The visits refused only for that reason are
// tried once more at the end, at price 0, so no room is left on purpose.
// Not in models with pairs (no gain measured).
// Costs and acceptance stay exact; only the choices of the insertion change.
  static constexpr int kPsEvery = 4;
  double ps_price_ = 0;  // > 0 during such a recreate
  uint32_t ps_now_ = 0;
  std::vector<uint32_t> ps_seen_;  // == ps_now_: had its second chance

  // After SortRemoved.
  void PsBegin() {
    ps_price_ = 0;
    if (probe_on_ || pd_ || unserved_.empty()) return;
    // Before the draw: other models keep their random sequence.
    if (!d_.grp.empty() || dj_any_ || pa_any_ || uc_on_ || rl_on_ || rt_on_ || rg_on_) return;
    if (RandInt(kPsEvery) != 0) return;
    const int u = unserved_[RandInt(unserved_.size())];
    if (d_.penalty[u] <= 0 || !(d_.demand_key[u] > 0)) return;
    ps_price_ = Uniform() * static_cast<double>(d_.penalty[u]) / d_.demand_key[u];
    ps_seen_.resize(d_.m + 1, 0);
    ++ps_now_;
  }
  // Recreate, before the choice to leave c out: true if c waits for the
  // second pass (at the end of removed_).
  bool PsLater(int c, int64_t best, int best_v) {
    const int64_t pc = d_.penalty[c];
    if (pc < 0 || best_v < 0 || best > pc || ps_seen_[c] == ps_now_) return false;
    if (static_cast<double>(best) + ps_price_ * d_.demand_key[c] <= static_cast<double>(pc)) return false;
    ps_seen_[c] = ps_now_;
    removed_.push_back(c);
    return true;
  }
