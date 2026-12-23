// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d24d]:
// fresh-vehicle table for RecreateScan with many vehicle classes.
//
// ScanFresh tries, for every removed visit c, the first empty vehicle of
// every vehicle class: with hundreds of classes (one per vehicle type x
// depot) each try reads the depot row / column of another cost, length and
// time matrix (cache misses on ~1 GB of matrices) and ScanFresh dominated
// the iteration. Vehicles of a class are identical (Finalize), so the part
// of a fresh insertion that does not depend on the search state is static:
// cost fixed + C(0,c) + C(c,0), the length limit and the window check
// (tstart/tend). FdSetup lists per visit the classes passing the static
// checks, sorted by that cost (ties: class order, as ScanFresh). FdScanFresh
// walks the list and takes the first class passing the dynamic checks of
// ScanFresh, in the same order (empty vehicle left, allowed class, WaCls,
// SpanFits, Fits, Blink, TdtFits1, DepFits1, XlFits1): it is the cheapest
// one ScanFresh would take. Off (ScanFresh as before) with time costs,
// breaks, global span or crossover bias (dynamic parts of the delta), and
// with fewer than kFdMinClasses classes (old models keep their path).
  static constexpr int kFdMinClasses = 32;
  struct FdEntry {
    int64_t delta;
    int cls;
  };
  bool fd_on_ = false;
  std::vector<int> fd_off_;        // per node: first entry, size n + 1
  std::vector<FdEntry> fd_list_;   // entries of node c: [fd_off_[c], ...)

  // Called at the end of the constructor.
  void FdSetup() {
    fd_on_ = false;
    if (!hetero_ || knn_ > 0 || num_classes_ < kFdMinClasses || tc_ ||
        brk_ || gs_) {
      return;
    }
    const char* e = std::getenv("ORT_ILS_FAST_NO_FD");  // A/B switch
    if (e != nullptr && e[0] == '1') return;
    const int n = d_.m + 1;
    const int nv = d_.num_vehicles;
    // A representative vehicle per class.
    std::vector<int> rep(num_classes_, -1);
    for (int v = 0; v < nv; ++v) {
      const int k = d_.vehicle_class[v];
      if (rep[k] < 0) rep[k] = v;
    }
    const bool mtw = d_.has_mtw;
    fd_off_.assign(n + 1, 0);
    fd_list_.clear();
    fd_list_.reserve(static_cast<size_t>(n) * num_classes_);
    for (int c = 0; c < n; ++c) {
      fd_off_[c] = fd_list_.size();
      if (c == 0) continue;
      for (int k = 0; k < num_classes_; ++k) {
        const int v = rep[k];
        if (v < 0) continue;
        if (d_.limit[v] < kFastIlsInfinity) {
          const int lc = multi_len_ ? d_.len_class[v] : 0;
          const int64_t* lm = d_.Len(lc);
          if (lm[c] + lm[static_cast<size_t>(c) * n] > d_.limit[v]) continue;
        }
        if (tw_) {
          const int tc = multi_time_ ? d_.time_class[v] : 0;
          const int64_t* tm = d_.Tt(tc);
          const int64_t ec =
              d_.UpIf(mtw, c, std::max(d_.tstart[v] + tm[c], d_.open[c]));
          if (ec > d_.close[c] ||
              ec + tm[static_cast<size_t>(c) * n] > d_.tend[v]) {
            continue;
          }
        }
        const int64_t* dm = d_.Dist(d_.cost_class[v]);
        fd_list_.push_back(
            {d_.fixed[v] + dm[c] + dm[static_cast<size_t>(c) * n], k});
      }
      std::sort(fd_list_.begin() + fd_off_[c], fd_list_.end(),
                [](const FdEntry& a, const FdEntry& b) {
                  return a.delta != b.delta ? a.delta < b.delta
                                            : a.cls < b.cls;
                });
    }
    fd_off_[n] = fd_list_.size();
    fd_on_ = true;
  }

  // ScanFresh with the table (fd_on_ and no crossover bias). Same result as
  // ScanFresh: the cheapest class (first in class order among equals)
  // passing every check, Blink drawn for the classes passing the checks
  // before it, in list order up to the one taken.
  template <bool kTw, bool kExt>
  void FdScanFresh(int c, uint64_t cmask, bool can_open, int64_t& best,
                   int& best_v, int& best_pos, bool& best_fresh) {
    if (!can_open) return;
    const FdEntry* p = fd_list_.data() + fd_off_[c];
    const FdEntry* end = fd_list_.data() + fd_off_[c + 1];
    for (; p != end; ++p) {
      if (p->delta >= best) return;
      const int cls = p->cls;
      if (empty_idx_[cls] >= static_cast<int>(empties_[cls].size())) continue;
      if constexpr (kExt) {
        if (!((cmask >> d_.md.cbit[cls]) & 1)) continue;
        if (wa_on_ && !WaCls(c, cls)) [[unlikely]] continue;
      }
      const int v = empties_[cls][empty_idx_[cls]];
      if constexpr (kTw) {
        if (SubOn(v) && !SpanFits(&c, 1, v)) continue;
      }
      if (!Fits(v, c) || Blink()) continue;
      if (tdt_on_ && !TdtFits1(v, c)) continue;
      if (dep_on_ && !DepFits1(v, c)) continue;
      if (xl_on_ && !XlFits1(v, c)) [[unlikely]] continue;
      best = p->delta;
      best_v = v;
      best_pos = 0;
      best_fresh = true;
      return;
    }
  }

  // [d24d] FindUpgradeInsertion with many classes: per route v, the smallest
  // base (fixed[w] + CostUnder(v, cc_w) - cur) over the classes that could
  // take v whatever c is (capacity >= load + the smallest demand, class
  // allowed by rmask_; same and mixed_pol classes skipped as there). It does
  // not depend on c, so it is kept per route with a signature of its visits
  // (and rmask_) and recomputed when they change. When it reaches *best the
  // class loop would skip every class at its base check: the route is
  // skipped at once (same result, ~300 classes not scanned).
  // Two cached (signature, bound) per route: a rejected move restores it.
  std::vector<uint64_t> fu_key_;  // [2 * v + slot] (0: empty)
  std::vector<int64_t> fu_min_;
  // Per class: fixed cost, cost class, cost family (CostUnder), mask bit,
  // capacities [cls * nd + k] lowered by min(0, smallest demand).
  std::vector<int64_t> fq_fixed_, fq_cap_;
  std::vector<int> fq_cc_, fq_fam_, fq_bit_;

  uint64_t FdSig(int v) const {
    const std::vector<int>& s = seq_[v];
    uint64_t h = 0x9E3779B97F4A7C15ull ^ s.size();
    for (const int x : s) h = (h ^ static_cast<uint64_t>(x)) * 0x100000001B3ull;
    if (d_.has_allowed) h ^= rmask_[v] * 0xC2B2AE3D27D4EB4Full;
    return h | 1;  // never 0
  }

  void FdUpInit() {
    const int nv = d_.num_vehicles;
    const int nd = d_.num_dims;
    fu_key_.assign(2 * static_cast<size_t>(nv), 0);
    fu_min_.assign(2 * static_cast<size_t>(nv), 0);
    std::vector<int64_t> dmin(nd, 0);
    for (size_t i = 0; i < d_.demand.size(); ++i) {
      dmin[i % nd] = std::min(dmin[i % nd], d_.demand[i]);
    }
    fq_fixed_.assign(num_classes_, 0);
    fq_cap_.assign(static_cast<size_t>(num_classes_) * nd, 0);
    fq_cc_.assign(num_classes_, -1);
    fq_fam_.assign(num_classes_, 0);
    fq_bit_.assign(num_classes_, 0);
    for (int w = 0; w < nv; ++w) {
      const int k = d_.vehicle_class[w];
      if (fq_cc_[k] >= 0) continue;
      const int cc = d_.cost_class[w];
      fq_fixed_[k] = d_.fixed[w];
      fq_cc_[k] = cc;
      fq_fam_[k] = fam_mode_ ? d_.cost_family[cc] : cc;
      fq_bit_[k] = d_.has_allowed ? d_.md.cbit[k] : 0;
      for (int j = 0; j < nd; ++j) {
        const int64_t c0 = d_.capacity[w * nd + j];  // saturated c0 - dmin
        fq_cap_[static_cast<size_t>(k) * nd + j] =
            c0 > std::numeric_limits<int64_t>::max() + dmin[j]
                ? std::numeric_limits<int64_t>::max()
                : c0 - dmin[j];
      }
    }
  }

  // Smallest fixed[w] + CostUnder(v, cc_w) over the classes that may take v.
  int64_t FdUpMin(int v) const {
    const int nd = d_.num_dims;
    const int cls_v = d_.vehicle_class[v];
    const std::vector<int>& s = seq_[v];
    const int64_t* cs = &csum_[static_cast<size_t>(v) * ncs_];
    const size_t ncc = d_.num_cost_classes;
    const int64_t* dout = fam_mode_ ? dep_out_.data() + s[0] * ncc : nullptr;
    const int64_t* din = fam_mode_ ? dep_in_.data() + s.back() * ncc : nullptr;
    const int64_t* ld = &load_[static_cast<size_t>(v) * nd];
    const uint64_t rm = d_.has_allowed ? rmask_[v] : ~uint64_t{0};
    int64_t m = kFastIlsInfinity;
    for (int cls = 0; cls < num_classes_; ++cls) {
      bool ok = cls != cls_v && ((rm >> fq_bit_[cls]) & 1);
      const int64_t* cap = &fq_cap_[static_cast<size_t>(cls) * nd];
      for (int k = 0; k < nd; ++k) ok &= ld[k] <= cap[k];
      if (d_.mixed_pol && d_.class_base[cls] == d_.class_base[cls_v]) ok = false;
      if (!ok) continue;
      const int cc = fq_cc_[cls];
      int64_t x = fq_fixed_[cls] + cs[fq_fam_[cls]];
      if (fam_mode_) x += dout[cc] + din[cc];
      m = std::min(m, x);
    }
    return m;
  }

  // True if no class can pass the base check of FindUpgradeInsertion for
  // route v (cur: its cost as computed there).
  bool FdUpSkip(int v, int64_t cur, int64_t best) {
    if (fu_key_.empty()) FdUpInit();
    const uint64_t key = FdSig(v);
    const size_t i = 2 * static_cast<size_t>(v);
    int64_t m;
    if (fu_key_[i] == key) {
      m = fu_min_[i];
    } else if (fu_key_[i + 1] == key) {
      m = fu_min_[i + 1];
      std::swap(fu_key_[i], fu_key_[i + 1]);
      std::swap(fu_min_[i], fu_min_[i + 1]);
    } else {
      m = FdUpMin(v);
      fu_key_[i + 1] = fu_key_[i];
      fu_min_[i + 1] = fu_min_[i];
      fu_key_[i] = key;
      fu_min_[i] = m;
    }
    return m >= kFastIlsInfinity || m - cur >= best;
  }
