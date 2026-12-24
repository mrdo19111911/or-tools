// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25k]
// faster recreate for the plainest models with optional visits: one load
// dimension, identical vehicles, arc costs only (no window, length limit,
// pair, group, lock...). Same choices and same random draws as
// RecreateScan<false, false, true>: ORT_PF=0 gives the same solutions, slower.
// The gain comes from a 32-bit copy of the arc matrix (it stays in the L2
// cache, so no row is prefetched), from reading each entry once per position
// instead of twice when the matrix is symmetric, and from the tests of the
// other features left out.
  int pf_on_ = -1;  // lazy: -1 unknown, 0 off, 1 on
  std::vector<int32_t> pf_d_, pf_t_;  // arc costs from / to c (pf_t_: asymmetric)

  bool PfOn() {
    if (pf_on_ >= 0) [[likely]] return pf_on_ > 0;
    pf_on_ = 0;
    const size_t n = d_.m + 1;
    if (!op_on_ || hetero_ || !ext_ || d_.num_dims != 1 || num_classes_ != 1 ||
        n > 2000 || !d_.grp.empty() || dj_any_ || pa_any_ || rl_on_ || rt_on_ ||
        inc_ || d_.has_allowed || xc_on_ || xl_on_ || md_on_ || locks_ ||
        res_on_ || d_.dk.on || d_.stock || fd_on_) {
      return false;
    }
    if (const char* e = std::getenv("ORT_PF"); e != nullptr && std::atoi(e) == 0) return false;
    pf_d_.resize(n * n);
    for (size_t i = 0; i < n * n; ++i) {
      if (d_.dist[i] < 0 || d_.dist[i] > (1 << 29)) return false;
      pf_d_[i] = static_cast<int32_t>(d_.dist[i]);
    }
    if (!symmetric_) {
      pf_t_.resize(n * n);
      for (size_t a = 0; a < n; ++a) {
        for (size_t b = 0; b < n; ++b) pf_t_[b * n + a] = pf_d_[a * n + b];
      }
    }
    pf_on_ = 1;
    return true;
  }

  // Best position of c in the non-empty route v (cost below *best).
  template <bool kSym>
  ORT_FAST_INLINE void PfRoute(int v, const int32_t* rc, const int32_t* cl,
                               int64_t* best, int* best_v, int* best_pos) {
    const int* sp = seq_[v].data();
    const int len = seq_[v].size();
    const int64_t* arc = arc_[v].data();
    int64_t lb = *best;
    int li = -1;
    int64_t in = cl[0];  // arc from the previous visit
    if (blink_left_ > len) {
      blink_left_ -= len + 1;
      for (int i = 0; i < len; ++i) {
        const int next = sp[i];
        const int64_t out = rc[next];
        const int64_t delta = in + out - arc[i];
        const bool b = delta < lb;
        lb = b ? delta : lb;
        li = b ? i : li;
        in = kSym ? out : cl[next];
      }
      const int64_t delta = in + rc[0] - arc[len];
      if (delta < lb) lb = delta, li = len;
    } else {
      for (int i = 0; i <= len; ++i) {
        const int next = i < len ? sp[i] : 0;
        const int64_t delta = in + rc[next] - arc[i];
        if (!Blink() && delta < lb) lb = delta, li = i;
        in = cl[next];
      }
    }
    if (li >= 0) *best = lb, *best_v = v, *best_pos = li;
  }

  template <bool kSym>
  bool PfRecreate() {
    const uint64_t p0 = Tsc();
    SortRemoved();
    prof_sort_ += Tsc() - p0;
    const size_t n = d_.m + 1;
    const int32_t* const from = pf_d_.data();
    const int32_t* const to = kSym ? from : pf_t_.data();
    for (size_t ri = 0; ri < removed_.size(); ++ri) {  // PsLater appends
      const int c = removed_[ri];
      const int32_t* rc = from + c * n;
      const int32_t* cl = to + c * n;
      const int64_t q = d_.demand[c];
      const bool can_open = used_ < max_routes_;
      int64_t best = kFastIlsInfinity;
      int best_v = -1, best_pos = -1;
      bool best_fresh = false;
      if (can_open && empty_idx_[0] < static_cast<int>(empties_[0].size())) {
        const int v = empties_[0][empty_idx_[0]];
        if (load_[v] + q <= d_.capacity[v] && !Blink()) {
          best = OpPrice(d_.fixed[v] + cl[0] + rc[0], c);
          best_v = v;
          best_pos = 0;
          best_fresh = true;
        }
      }
      for (const std::vector<int>* const list : {&active_, &opened_}) {
        for (const int v : *list) {
          if (load_[v] + q > d_.capacity[v]) continue;
          if (seq_[v].empty()) {  // emptied by the ruin
            if (!can_open || Blink()) continue;
            const int64_t delta = OpPrice(d_.fixed[v] + cl[0] + rc[0], c);
            if (delta >= best) continue;
            best = delta;
            best_v = v;
            best_pos = 0;
            best_fresh = false;
            continue;
          }
          const int64_t before = best;
          PfRoute<kSym>(v, rc, cl, &best, &best_v, &best_pos);
          if (best < before) best_fresh = false;
        }
      }
      if (ps_price_ > 0 && PsLater(c, best, best_v)) continue;
      const int64_t pc = d_.penalty[c];
      if (pc >= 0 && (best_v < 0 || best > pc)) {
        dropped_now_.push_back(c);
        continue;
      }
      if (best_v < 0) return false;
      Touch(best_v);
      std::vector<int>& bs = seq_[best_v];
      std::vector<int64_t>& ba = arc_[best_v];
      const int len = bs.size();
      if (len == 0) {
        ++used_;
        ba.assign({cl[0], rc[0]});
      } else {
        ba[best_pos] = cl[best_pos > 0 ? bs[best_pos - 1] : 0];
        ba.insert(ba.begin() + best_pos + 1, rc[best_pos < len ? bs[best_pos] : 0]);
      }
      bs.insert(bs.begin() + best_pos, c);
      route_of_[c] = best_v;
      load_[best_v] += q;
      if (best_fresh) {
        opened_.push_back(best_v);
        ++empty_idx_[0];
      }
    }
    return true;
  }
