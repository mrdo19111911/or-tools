// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot13]
// route duration limits (d_.has_sub, see FastIlsFinalizeSub).
  //
  // Shortest duration of a window-feasible route (no breaks: see
  // FastIlsFinalizeSub; [dot17] routes with gaps: GapSpan). With path positions p in [0, P), P =
  // len + 2 (0: start, P - 1: end), pre_p the time (travel + service) from
  // the start to p, o_p = open_p - pre_p (start: tstart, end: -inf) and c_p =
  // close_p - pre_p (start: sdep, end: tend): leaving at s, service at p
  // starts at pre_p + max(s, max_{j <= p} o_j), so the end is reached at
  // pre_end + max(s, max_p o_p), and s is feasible iff s <= min_p c_p (the
  // route being window-feasible). The latest departure gives the shortest
  // duration pre_end + max(0, max o - min c).
  static int64_t SpanDur(int64_t total, int64_t mo, int64_t mc) {
    return total + std::max<int64_t>(0, mo - mc);
  }
  bool SubOn(int w) const { return d_.has_sub && d_.sub[w] < kFastIlsInfinity; }
  // Tables of the visits s served by w, appended by ComputeTimes to ls after
  // its P entries (so that they follow ls_ through the backups):
  // ls[P + p] = pre_p, ls[2P + p] = max_{j <= p} o_j, ls[3P + p] = max_{j >=
  // p} o_j, ls[4P + p] = min_{j <= p} c_j, ls[5P + p] = min_{j >= p} c_j.
  // Returns false if the shortest duration exceeds sub[w].
  bool SpanTables(const int* s, int len, int w,
                  std::vector<int64_t>* ls_out) const {
    const int P = len + 2;
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    ls_out->resize(static_cast<size_t>(6) * P + d_.has_mtw);
    if (d_.has_mtw) [[unlikely]] {  // [dot17] gaps: flag ls[6P], exact span
      const bool gap = RouteHasGap(s, len);
      (*ls_out)[6 * P] = gap;
      if (gap) return GapSpan(s, len, w) <= d_.sub[w];
    }
    int64_t* pre = ls_out->data() + P;
    int64_t* pmo = pre + P;
    int64_t* smo = pmo + P;
    int64_t* pmc = smo + P;
    int64_t* smc = pmc + P;
    pre[0] = 0;
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      pre[k + 1] = pre[k] + tt[prev * n + s[k]];
      prev = s[k];
    }
    pre[P - 1] = pre[P - 2] + tt[prev * n];
    auto o = [&](int p) {
      return p == 0       ? d_.tstart[w]
             : p == P - 1 ? -kFastIlsInfinity
                          : d_.open[s[p - 1]] - pre[p];
    };
    auto c = [&](int p) {
      return p == 0       ? d_.sdep[w]
             : p == P - 1 ? d_.tend[w] - pre[p]
                          : d_.close[s[p - 1]] - pre[p];
    };
    pmo[0] = o(0);
    pmc[0] = c(0);
    for (int p = 1; p < P; ++p) {
      pmo[p] = std::max(pmo[p - 1], o(p));
      pmc[p] = std::min(pmc[p - 1], c(p));
    }
    smo[P - 1] = o(P - 1);
    smc[P - 1] = c(P - 1);
    for (int p = P - 2; p >= 0; --p) {
      smo[p] = std::max(smo[p + 1], o(p));
      smc[p] = std::min(smc[p + 1], c(p));
    }
    return SpanDur(pre[P - 1], pmo[P - 1], pmc[P - 1]) <= d_.sub[w];
  }
  // O(1): true if route v (window-feasible with c at gap i, between path
  // positions i and i + 1 / nodes prev and next; t_in = time prev -> c,
  // t_out = time c -> next) keeps its shortest duration <= sub[v]. Needs
  // SubOn(v) (tables of ls_[v]). The visits after the gap move by dl.
  ORT_FAST_COLD bool SpanInsertOk(int v, int i, int c, int prev, int next,
                                  int64_t t_in, int64_t t_out) const {
    const int P = seq_[v].size() + 2;
    const int64_t* t = ls_[v].data();
    if (d_.has_mtw && (t[6 * P] != 0 || d_.Gaps(c))) {  // [dot17] O(len)
      return SpanInsertedOk(v, i, c);
    }
    const int64_t* tt = d_.Tt(d_.time_class[v]);
    const int64_t dl = t_in + t_out - tt[prev * (d_.m + 1) + next];
    const int64_t pc = t[P + i] + t_in;
    const int64_t mo = std::max(std::max(t[2 * P + i], d_.open[c] - pc),
                                t[3 * P + i + 1] - dl);
    const int64_t mc = std::min(std::min(t[4 * P + i], d_.close[c] - pc),
                                t[5 * P + i + 1] - dl);
    return SpanDur(t[2 * P - 1] + dl, mo, mc) <= d_.sub[v];
  }
  // O(len): true if the visits s (window-feasible) served by w keep their
  // shortest duration <= sub[w].
  ORT_FAST_COLD bool SpanFits(const int* s, int len, int w) const {
    if (!SubOn(w)) return true;
    if (d_.has_mtw && RouteHasGap(s, len)) return GapSpan(s, len, w) <= d_.sub[w];
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    int64_t pre = 0;
    int64_t mo = d_.tstart[w];
    int64_t mc = d_.sdep[w];
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      pre += tt[prev * n + s[k]];
      prev = s[k];
      mo = std::max(mo, d_.open[prev] - pre);
      mc = std::min(mc, d_.close[prev] - pre);
    }
    pre += tt[prev * n];
    mc = std::min(mc, d_.tend[w] - pre);
    return SpanDur(pre, mo, mc) <= d_.sub[w];
  }
  // O(len): SpanFits of route v (served by v) with c inserted at gap i, and
  // c2 at gap j >= i too if c2 > 0 (pairs).
  bool SpanInsertedOk(int v, int i, int c, int j = 0, int c2 = 0) const {
    if (!SubOn(v)) return true;
    const std::vector<int>& s = seq_[v];
    sub_seq_.clear();
    sub_seq_.insert(sub_seq_.end(), s.begin(), s.begin() + i);
    sub_seq_.push_back(c);
    if (c2 > 0) {
      sub_seq_.insert(sub_seq_.end(), s.begin() + i, s.begin() + j);
      sub_seq_.push_back(c2);
      sub_seq_.insert(sub_seq_.end(), s.begin() + j, s.end());
    } else {
      sub_seq_.insert(sub_seq_.end(), s.begin() + i, s.end());
    }
    return SpanFits(sub_seq_.data(), sub_seq_.size(), v);
  }
  mutable std::vector<int> sub_seq_;  // scratch of SpanInsertedOk
  // [dot18] Breaks (no interbreak rule) with lateness costs or a duration
  // limit: [dot18b] FastIlsBrkDp on the visits s served by w (wage < 0: a
  // feasibility check, labels kept in tab if given). Returns the cheapest
  // time cost, -1 if no schedule.
  int64_t BrkLateRun(const int* s, int len, int w, int64_t wage) const {
    BrkInputs(&bdp_, s, len, w, wage);
    return bdp_.Run();
  }
  // [dot18b] The inputs of FastIlsBrkDp for the visits s (len) served by w
  // (wage < 0: feasibility).
  void BrkInputs(FastIlsBrkDp* f, const int* s, int len, int w,
                 int64_t wage) const {
    f->br = &d_.brk[d_.brk_class[w]];
    f->s = s;
    f->len = len;
    f->tt = d_.Tt(d_.time_class[w]);
    f->n = d_.m + 1;
    f->open = d_.open.data();
    f->close = d_.close.data();
    const bool tc = d_.has_tcost && wage >= 0;
    f->soft = tc ? d_.soft.data() : nullptr;
    f->late = tc ? d_.late.data() : nullptr;
    f->tstart = d_.tstart[w];
    f->xmax = SubOn(w) ? d_.sdep[w] : FastIlsBreaks::kInf;
    f->tend = d_.tend[w];
    f->wage = std::max<int64_t>(0, wage);
    f->ub = SubOn(w) ? d_.sub[w] : FastIlsBreaks::kInf;
  }
  // [dot18] True if some visit of s has a lateness cost.
  bool BrkLateRoute(const int* s, int len) const {
    if (!d_.has_tcost) return false;
    for (int k = 0; k < len; ++k) {
      if (d_.late[s[k]] > 0) return true;
    }
    return false;
  }
  // [dot18] Duration limit of a break route (exact; the tables of SpanTables
  // ignore the breaks, a necessary condition only). [dot18b] The last route
  // found feasible is kept (bok_w_, bok_): an insertion checked by
  // BrkSpanInsOk is then not checked again once made.
  bool BrkSubOk(const int* s, int len, int w) const {
    if (!SubOn(w) || len == 0) return true;
    if (w == bok_w_ && std::equal(s, s + len, bok_.begin(), bok_.end())) {
      return true;
    }
    if (BrkLateRun(s, len, w, -1) < 0) return false;
    bok_w_ = w;
    bok_.assign(s, s + len);
    return true;
  }
  // [dot18b] Exact duration limit check of route v (served by v, with
  // breaks) with c inserted at gap i.
  bool BrkSpanInsOk(int v, int i, int c) const {
    const std::vector<int>& s = seq_[v];
    bins_.assign(s.begin(), s.begin() + i);
    bins_.push_back(c);
    bins_.insert(bins_.end(), s.begin() + i, s.end());
    return BrkSubOk(bins_.data(), bins_.size(), v);
  }
