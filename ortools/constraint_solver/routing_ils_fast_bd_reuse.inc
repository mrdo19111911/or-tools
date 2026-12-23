// Fragment of class FastSisrSearch (routing_ils_fast_bd_search.inc): [dot16]
// speed of the interbreak checks: the labels computed by the last BdInsOk
// that passed (bdx_*) are reused by BdRouteInserted when that insertion is
// made; the scans defer BdInsOk (BdResolve). Same results as before.
  // Keeps the labels of the run as new position k (BdInsOk).
  void BdKeep(const FastIlsBdRun& run, int k, size_t S) const {
    const size_t SC = S * FastIlsBdRun::C;
    if (bdx_cnt_.size() < (k + 1) * S) {
      bdx_lab_.resize((k + 1) * SC * 2);
      bdx_cnt_.resize((k + 1) * S * 2);
    }
    run.Save(bdx_lab_.data() + k * SC, bdx_cnt_.data() + k * S);
  }
  // BdInsOk passed (s: the route of vehicle w, c at gap i) with nk kept
  // positions (new path positions i + 1..i + nk).
  void BdKept(const std::vector<int>& s, int w, int i, int c, int nk) const {
    bdx_ok_ = true;
    bdx_v_ = w;
    bdx_i_ = i;
    bdx_c_ = c;
    bdx_n_ = nk;
    bdx_seq_.assign(s.begin(), s.end());
  }
  // [dot16] BdRoute after the insertion of seq_[v][pos]: from the saved
  // labels of the unchanged prefix when they are those of the old route.
  bool BdRouteInserted(int v, int pos) const {
    const std::vector<int>& s = seq_[v];
    const size_t len = s.size();
    const bool hit = static_cast<int>(bdc_ok_.size()) > v && bdc_ok_[v] &&
                     bdc_seq_[v].size() + 1 == len &&
                     std::equal(s.begin(), s.begin() + pos, bdc_seq_[v].begin()) &&
                     std::equal(s.begin() + pos + 1, s.end(),
                                bdc_seq_[v].begin() + pos);
    if (!hit) return BdFits(s.data(), len, v);
    const bool kept = bdx_ok_ && bdx_v_ == v && bdx_i_ == pos &&
                      bdx_c_ == s[pos] && bdx_seq_ == bdc_seq_[v];
    return BdFits(s.data(), len, v, pos, kept ? bdx_n_ : 0);
  }
  // [dot16] Deferred checks of ScanRoutes (lazy): the queued candidates of
  // routes with an interbreak rule passed every other O(1) check; they are
  // taken in increasing (delta, scan order) and the first one passing the
  // break, duration limit and interbreak checks becomes the best one if it
  // beats it (ties: queued before bord wins). Same choice as checking each
  // candidate beating the running best in scan order.
  struct BdCand {
    int64_t delta;
    int ord, v, i;
  };
  void BdResolve(int c, size_t bord, int64_t& best, int& best_v,
                 int& best_pos, bool& best_fresh) {
    auto worse = [](const BdCand& a, const BdCand& b) {
      return a.delta > b.delta || (a.delta == b.delta && a.ord > b.ord);
    };
    size_t m = 0;
    for (const BdCand& x : bdq_) {
      if (x.delta < best ||
          (x.delta == best && static_cast<size_t>(x.ord) < bord)) {
        bdq_[m++] = x;
      }
    }
    bdq_.resize(m);
    std::make_heap(bdq_.begin(), bdq_.end(), worse);
    const int n = d_.m + 1;
    while (!bdq_.empty()) {
      std::pop_heap(bdq_.begin(), bdq_.end(), worse);
      const BdCand x = bdq_.back();
      bdq_.pop_back();
      const std::vector<int>& s = seq_[x.v];
      const int len = s.size();
      const int prev = x.i > 0 ? s[x.i - 1] : 0;
      const int next = x.i < len ? s[x.i] : 0;
      const int64_t* tt = d_.Tt(d_.time_class[x.v]);
      if (!BreakInsertOk(bE_[x.v], bL_[x.v], bR_[x.v], x.v, x.i, prev, c,
                         next) ||
          (SubOn(x.v) && !SpanInsertOk(x.v, x.i, c, prev, next,
                                       tt[prev * n + c], tt[c * n + next])) ||
          !BdInsOk(s, x.v, x.i, c) ||
          (SubOn(x.v) && !BrkSpanInsOk(x.v, x.i, c))) {  // [dot18b]
        continue;
      }
      best = x.delta;
      best_v = x.v;
      best_pos = x.i;
      best_fresh = false;
      break;
    }
    bdq_.clear();
  }
  std::vector<BdCand> bdq_;
  // [dot16] InsertPairEval: duration limit and interbreak checks of route v
  // with c at gap i and c2 at gap j >= i (SpanInsertedOk arguments).
  bool PairRouteOk(int v, int i, int c, int j, int c2) {
    if (md_on_ && !MdPairOk(v, i, c, j, c2)) [[unlikely]] return false;  // [d23c]
    if (xl_on_ && !XlPairOk(v, i, c, j, c2)) [[unlikely]] return false;  // [d24a]
    if (stn_on_ && !StnPairOk(v, i, c, j, c2)) return false;  // [c21]
    if (rt_on_ && !RtPairOk(v, i, c, j, c2)) [[unlikely]] return false;  // [d23a]
    if (!SpanInsertedOk(v, i, c, j, c2)) return false;
    // Only in the second round of Init (every plain attempt failed): else
    // the insertion marks the route tbad_ as before (with the check on, the
    // solutions were worse at equal iterations: measured, 8 seeds).
    if (!bd_pair_) return true;
    const FastIlsBreaks* br = BrkOf(v);
    if (br == nullptr || br->xlim < 0) return true;
    const std::vector<int>& s = seq_[v];
    bds_.assign(s.begin(), s.begin() + i);
    bds_.push_back(c);
    bds_.insert(bds_.end(), s.begin() + i, s.begin() + j);
    bds_.push_back(c2);
    bds_.insert(bds_.end(), s.begin() + j, s.end());
    return BdFits(bds_.data(), bds_.size(), v);
  }
  // BdFits of s with c at gap i under w from the labels of s kept by
  // BdFits (bdu_*): same result, the prefix is not computed again.
  bool BdInsKept(const std::vector<int>& s, int w, int i, int c) const {
    const FastIlsBreaks& br = *BrkOf(w);
    FastIlsBdRun run;
    run.Setup(br, d_.tend[w], &bdw_);
    const size_t S = run.J + 1;
    run.Load(bdu_lab_.data() + i * S * FastIlsBdRun::C, bdu_cnt_.data() + i * S);
    int u = i == 0 ? 0 : s[i - 1];
    if (!run.Step(BdLeg(br, w, u, c, false))) return false;
    u = c;
    const int len = s.size();
    for (int p = i + 1; p <= len + 1; ++p) {
      const int x = p <= len ? s[p - 1] : 0;
      if (!run.Step(BdLeg(br, w, u, x, p > len))) return false;
      u = x;
    }
    return run.Finish();
  }
  bool bd_pair_ = false;  // PairRouteOk checks the interbreak rule (Init)
  mutable std::vector<FastIlsBdLab> bdu_lab_;
  mutable std::vector<int> bdu_cnt_;
  mutable std::vector<int> bdu_seq_;
  mutable bool bdu_ok_ = false;
  mutable int bdu_w_ = -1;
  mutable std::vector<FastIlsBdLab> bdx_lab_;
  mutable std::vector<int> bdx_cnt_;
  mutable std::vector<int> bdx_seq_;
  mutable bool bdx_ok_ = false;
  mutable int bdx_v_ = -1, bdx_i_ = 0, bdx_c_ = 0, bdx_n_ = 0;
