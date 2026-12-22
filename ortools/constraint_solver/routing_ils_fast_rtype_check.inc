// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d23a]
// visit types beyond the old masks (data: routing_ils_fast_rtype_data.inc).
// Exact route check, as TypeIncompatibilityChecker (hard incompatibilities
// on) + TypeRequirementChecker + the rule of TypeRegulationsFilter, on the
// visits of a route (the start has no type: FastIlsRtAccept):
// - A visit of type t, policy REMOVED, when R[t] == A[t] (nothing to remove)
//   is skipped: no check, no count.
// - "t on the vehicle" at position k: R[t] < A[t] (counts before k) or a
//   visit UP_TO of t at a position >= k (the last one of the route).
// - Non-REMOVED visit: no u of temp(t) on; no u of hard(t) among the types
//   of the non-REMOVED visits of the route (symmetric: the filter rule; t in
//   hard(t) fails for one visit); each same-vehicle set has a type of a
//   non-REMOVED visit of the route.
// - ADDED / SIMUL: each "when adding" set has a type on; SIMUL / UP_TO /
//   REMOVED (not skipped): each "when removing" set has a type on.
// - Then ADDED, SIMUL: A[t]++; SIMUL, REMOVED: R[t]++.
// RtScan computes on_at[k] (k = 0..len), the skips and the presence; the
// insertion scan (RtSel, routing_ils_fast_rtype_sel.inc) uses them.
  bool rt_on_ = false;
  int rt_w_ = 1;
  std::vector<int> rt_a_, rt_r_, rt_luv_;  // per type (reset via rt_tl_)
  std::vector<int> rt_tl_;                 // types touched by the last scan
  std::vector<uint64_t> rt_on_at_;         // (len + 1) * w
  std::vector<uint64_t> rt_pm_, rt_cur_, rt_uvo_;  // w each
  std::vector<char> rt_skip_;              // per position
  std::vector<char> rt_ok_, rt_oku_;       // per gap (RtSel)
  std::vector<char> rt_alone_;             // per node: fits an empty route
  std::vector<int> rt_buf_;                // a route with a pair (RtPairOk)

  void RtSetup() {
    rt_on_ = d_.rt.on;
    if (!rt_on_) return;
    const int nt = d_.rt.nt;
    rt_w_ = d_.rt.w;
    rt_a_.assign(nt, 0);
    rt_r_.assign(nt, 0);
    rt_luv_.assign(nt, -1);
    rt_pm_.assign(rt_w_, 0);
    rt_cur_.assign(rt_w_, 0);
    rt_uvo_.assign(rt_w_, 0);
    rt_alone_.assign(d_.m + 1, 1);
    for (int c = 1; c <= d_.m; ++c) rt_alone_[c] = RtFail(&c, 1) < 0;
  }
  // Scan of the route s[0..len): on_at, skips, presence (rt_pm_), last
  // UP_TO positions (rt_luv_).
  void RtScan(const int* s, int len) {
    const int w = rt_w_;
    const FastIlsRtData& r = d_.rt;
    for (const int t : rt_tl_) {
      rt_a_[t] = 0;
      rt_r_[t] = 0;
      rt_luv_[t] = -1;
    }
    rt_tl_.clear();
    std::fill(rt_pm_.begin(), rt_pm_.end(), 0);
    std::fill(rt_cur_.begin(), rt_cur_.end(), 0);
    std::fill(rt_uvo_.begin(), rt_uvo_.end(), 0);
    for (int k = 0; k < len; ++k) {
      const int t = r.type[s[k]];
      if (t < 0) continue;
      if (rt_luv_[t] == -1 && rt_a_[t] == 0) {
        rt_tl_.push_back(t);
        rt_a_[t] = 1;  // touched mark, cleared below
      }
      const uint8_t p = r.pol[s[k]];
      if (p != kRtRemoved) FastIlsRtSet(rt_pm_.data(), t);
      if (p == kRtUpTo) {
        rt_luv_[t] = k;
        FastIlsRtSet(rt_uvo_.data(), t);
      }
    }
    for (const int t : rt_tl_) rt_a_[t] = 0;
    rt_on_at_.resize(static_cast<size_t>(len + 1) * w);
    rt_skip_.resize(len);
    for (int k = 0; k < len; ++k) {
      uint64_t* on = &rt_on_at_[static_cast<size_t>(k) * w];
      for (int j = 0; j < w; ++j) on[j] = rt_cur_[j] | rt_uvo_[j];
      rt_skip_[k] = 0;
      const int t = r.type[s[k]];
      if (t < 0) continue;
      const uint8_t p = r.pol[s[k]];
      if (p == kRtRemoved) {
        if (rt_r_[t] == rt_a_[t]) {
          rt_skip_[k] = 1;
        } else if (++rt_r_[t] == rt_a_[t]) {
          FastIlsRtClr(rt_cur_.data(), t);
        }
      } else if (p == kRtAdded) {
        ++rt_a_[t];
        FastIlsRtSet(rt_cur_.data(), t);
      } else if (p == kRtSimul) {
        ++rt_a_[t];
        ++rt_r_[t];
      } else if (rt_luv_[t] == k) {
        FastIlsRtClr(rt_uvo_.data(), t);
      }
    }
    uint64_t* on = &rt_on_at_[static_cast<size_t>(len) * w];
    for (int j = 0; j < w; ++j) on[j] = rt_cur_[j] | rt_uvo_[j];
  }
  // Each set of a (types t) holds a type of `on`.
  bool RtSetsMet(const FastIlsRtAlts& a, int t, const uint64_t* on) const {
    for (int j = a.Begin(t); j < a.End(t); ++j) {
      if (!FastIlsRtMeets(a.Set(j, rt_w_), on, rt_w_)) return false;
    }
    return true;
  }
  // Checks of visit x at position k of the last scanned route.
  bool RtVisitOk(int x, int k) const {
    const FastIlsRtData& r = d_.rt;
    const int t = r.type[x];
    if (t < 0) return true;
    const uint8_t p = r.pol[x];
    if (p == kRtRemoved && rt_skip_[k]) return true;
    const uint64_t* on = &rt_on_at_[static_cast<size_t>(k) * rt_w_];
    if (p != kRtRemoved) {
      if (r.self_hard[t]) return false;
      if (FastIlsRtMeets(r.Temp(t), on, rt_w_)) return false;
      if (FastIlsRtMeets(r.Hard(t), rt_pm_.data(), rt_w_)) return false;
      if (!RtSetsMet(r.sv, t, rt_pm_.data())) return false;
    }
    if ((p == kRtAdded || p == kRtSimul) && !RtSetsMet(r.add, t, on)) {
      return false;
    }
    if (p != kRtAdded && !RtSetsMet(r.rem, t, on)) return false;
    return true;
  }
  // Position of the first visit of s[0..len) failing its checks, -1 if none.
  int RtFail(const int* s, int len) {
    RtScan(s, len);
    for (int k = 0; k < len; ++k) {
      if (!RtVisitOk(s[k], k)) return k;
    }
    return -1;
  }
  // Removes from s the failing visits (with their pair siblings) until the
  // route passes; the removed visits go to `out` when not null.
  void RtCleanSeq(std::vector<int>& s, std::vector<int>* out) {
    for (int f; !s.empty() && (f = RtFail(s.data(), s.size())) >= 0;) {
      const int x = s[f];
      const int sib = pd_ ? d_.sibling[x] : 0;
      if (out != nullptr) out->push_back(x);
      s.erase(s.begin() + f);
      if (sib != 0) {
        const auto it = std::find(s.begin(), s.end(), sib);
        if (it != s.end()) {
          if (out != nullptr) out->push_back(sib);
          s.erase(it);
        }
      }
    }
  }
  // After the ruin of route v (before RebuildArcs): the visits left failing
  // are removed too.
  void RtFixRuin(int v) {
    std::vector<int>& s = seq_[v];
    if (RtFail(s.data(), s.size()) < 0) return;
    rt_buf_.clear();
    RtCleanSeq(s, &rt_buf_);
    for (const int x : rt_buf_) RemoveCustomer(v, x);
  }
  // LoadRoutes: the initial route s cleaned up (route_of_ not set yet).
  void RtFilterLoad(std::vector<int>& s) { RtCleanSeq(s, nullptr); }
  // Safety net after a recreate: the touched routes pass.
  bool RtOk() {
    for (const int v : touched_) {
      if (RtFail(seq_[v].data(), seq_[v].size()) >= 0) return false;
    }
    return true;
  }
  bool RtAllOk() {
    for (int v = 0; v < d_.num_vehicles; ++v) {
      if (RtFail(seq_[v].data(), seq_[v].size()) >= 0) return false;
    }
    return true;
  }
  // Insertion order: lower levels (providers of required types) first,
  // the order of SortRemoved kept within a level.
  void RtSort() {
    const FastIlsRtData& r = d_.rt;
    auto lv = [&r](int c) { return r.type[c] < 0 ? 0 : r.level[r.type[c]]; };
    std::stable_sort(removed_.begin(), removed_.end(),
                     [&lv](int a, int b) { return lv(a) < lv(b); });
  }
  // Pair: c before s[i] and c2 before s[j] (j >= i) on route v (exact).
  bool RtPairOk(int v, int i, int c, int j, int c2) {
    if (d_.rt.type[c] < 0 && d_.rt.type[c2] < 0) return true;
    const std::vector<int>& s = seq_[v];
    rt_buf_.assign(s.begin(), s.begin() + i);
    rt_buf_.push_back(c);
    rt_buf_.insert(rt_buf_.end(), s.begin() + i, s.begin() + j);
    rt_buf_.push_back(c2);
    rt_buf_.insert(rt_buf_.end(), s.begin() + j, s.end());
    return RtFail(rt_buf_.data(), rt_buf_.size()) < 0;
  }
