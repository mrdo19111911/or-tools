// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [patch soft]
// time costs, lengths, global span.
  // [patch soft] Time cost of the visits s[0..len) served by vehicle w:
  // min over the departure x in [lo, hi] of
  //   wage * (waiting of the earliest schedule from x)
  //   + sum_k late_k * max(0, start_k(x) - soft_k),
  // the wage x transit part being in the arc costs. With P_k the transit
  // time from the depot to visit k and M_k = max_{j<=k} (open_j - P_j), the
  // earliest start at k is P_k + max(x, M_k), the waiting max(0, M - x)
  // (M = M_len), and the cost
  //   f(x) = wage * max(0, M - x) + sum_k late_k * (max(x, c_k) - sigma_k)
  // with sigma_k = soft_k - P_k, c_k = max(sigma_k, M_k): convex piecewise
  // linear, minimal at min(M, q), q the smallest c with
  // sum_{c_k <= c} late_k >= wage, clamped to [lo, hi] (lo = tstart, hi the
  // latest feasible departure: min of close_k - P_k, tend - P_end, tsmax).
  // O(len) (plus a sort of the visits late before M). wlo is the waiting of
  // the earliest schedule (departure lo): no insertion can lower the waiting
  // by more than wlo. An infeasible route (hi < lo) gets the cost at lo.
  struct TimeCost {
    int64_t cost = 0;
    int64_t wlo = 0;
  };
  TimeCost TimeCostOf(const int* s, int len, int w) {
    TimeCost r;
    if (len == 0) return r;
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    const int64_t lo = d_.tstart[w];
    const int64_t wage = d_.wage[w];
    const int64_t* open = d_.open.data();
    const int64_t* close = d_.close.data();
    const int64_t* soft = d_.soft.data();
    const int64_t* late = d_.late.data();
    int64_t* bc = tc_c_.data();
    int64_t* bs = tc_s_.data();
    int64_t* bl = tc_l_.data();
    int64_t p = 0;
    int64_t mk = std::numeric_limits<int64_t>::min() / 2;
    int64_t hi = d_.tsmax[w];
    int nb = 0;
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      const int c = s[k];
      p += tt[prev * n + c];
      mk = std::max(mk, open[c] - p);
      hi = std::min(hi, close[c] - p);
      if (late[c] > 0) {
        const int64_t sig = soft[c] - p;
        bc[nb] = std::max(sig, mk);
        bs[nb] = sig;
        bl[nb] = late[c];
        ++nb;
      }
      prev = c;
    }
    p += tt[prev * n];
    hi = std::min(hi, d_.tend[w] - p);
    int64_t x = lo;
    if (wage > 0) {
      // q: smallest c_k (< mk) with cumulated late >= wage.
      int64_t q = mk;
      int64_t total = 0;
      int nq = 0;
      for (int k = 0; k < nb; ++k) {
        if (bc[k] < mk) {
          total += bl[k];
          // Compact the candidates at the front (bs is not needed for them).
          std::swap(bc[nq], bc[k]);
          std::swap(bs[nq], bs[k]);
          std::swap(bl[nq], bl[k]);
          ++nq;
        }
      }
      if (total >= wage) {
        // Insertion sort by c of the (few) candidates, then accumulate.
        for (int a = 1; a < nq; ++a) {
          const int64_t kc = bc[a], ks = bs[a], kl = bl[a];
          int b = a - 1;
          while (b >= 0 && bc[b] > kc) {
            bc[b + 1] = bc[b];
            bs[b + 1] = bs[b];
            bl[b + 1] = bl[b];
            --b;
          }
          bc[b + 1] = kc;
          bs[b + 1] = ks;
          bl[b + 1] = kl;
        }
        int64_t acc = 0;
        for (int a = 0; a < nq; ++a) {
          acc += bl[a];
          if (acc >= wage) {
            q = bc[a];
            break;
          }
        }
      }
      x = std::min(mk, q);
    }
    x = std::min(x, std::max(lo, hi));
    x = std::max(x, lo);
    int64_t cost = wage * std::max<int64_t>(0, mk - x);
    for (int k = 0; k < nb; ++k) cost += bl[k] * (std::max(x, bc[k]) - bs[k]);
    r.cost = cost;
    r.wlo = std::max<int64_t>(0, mk - lo);
    return r;
  }
  // [dot12] Exact time cost of route v: with breaks (span costs only, no
  // lateness) wage x (shortest duration - transit), see FastIlsBrkSpan. The
  // searches use the cost without breaks (tcost_, a heuristic estimate), the
  // route costs of the solutions (rcost_, acceptance) this one.
  int64_t ExactTimeCost(int v) {
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    if (!brk_ || d_.brk_class[v] < 0 || len == 0) return tcost_[v];
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[v]);
    const int64_t span =
        bsp_.MinSpan(d_.brk[d_.brk_class[v]], d_.tstart[v], s.data(), len, tt,
                     n, d_.open.data(), d_.close.data(), d_.tend[v]);
    if (span < 0) return tcost_[v];  // no schedule (tbad_ is set)
    int64_t p = 0;
    int prev = 0;
    for (int k = 0; k < len; prev = s[k++]) p += tt[prev * n + s[k]];
    return d_.wage[v] * std::max<int64_t>(0, span - p - tt[prev * n]);
  }
  // [patch soft] Time cost of route v served by w with visit c inserted at
  // gap i (before s[i]), and with c2 at gap j >= i too if c2 > 0 (pairs).
  int64_t TimeCostInserted(int v, int w, int i, int c, int j = 0, int c2 = 0) {
    const std::vector<int>& s = seq_[v];
    const int len = s.size();
    tc_seq_.clear();
    tc_seq_.insert(tc_seq_.end(), s.begin(), s.begin() + i);
    tc_seq_.push_back(c);
    if (c2 > 0) {
      tc_seq_.insert(tc_seq_.end(), s.begin() + i, s.begin() + j);
      tc_seq_.push_back(c2);
      tc_seq_.insert(tc_seq_.end(), s.begin() + j, s.end());
    } else {
      tc_seq_.insert(tc_seq_.end(), s.begin() + i, s.end());
    }
    (void)len;
    return TimeCostOf(tc_seq_.data(), tc_seq_.size(), w).cost;
  }
  // [patch soft] Same time costs for the same visits.
  bool SameTimeCost(int v, int w) const {
    return SameTimes(v, w) && d_.wage[v] == d_.wage[w] &&
           d_.tsmax[v] == d_.tsmax[w];
  }
  // [patch soft] Time cost of route v if served by vehicle w.
  int64_t RouteTimeCostFor(int v, int w) {
    if (SameTimeCost(v, w)) return tcost_[v];
    return TimeCostOf(seq_[v].data(), seq_[v].size(), w).cost;
  }
  // [patch soft] Lower bound on the change of the time cost of a route
  // (current time cost tc, earliest-schedule waiting wlo, wage) when visits
  // are inserted with a total change of transit time dt (all insertion
  // detours >= 0 iff nonneg): the waiting drops by at most min(dt, wlo),
  // lateness never drops; otherwise only "the cost stays >= 0".
  static int64_t TimeDropBound(int64_t tc, int64_t wlo, int64_t wage,
                               int64_t dt, bool nonneg) {
    if (!nonneg) return tc;
    return std::min(tc, wage * std::min(dt, wlo));
  }
  // [patch md] Earliest / latest start times of the visits s served by
  // vehicle w (its time matrix and range); returns true if a window is
  // violated.
  bool ComputeTimes(const std::vector<int>& s, int w, std::vector<int64_t>* es_out,
                    std::vector<int64_t>* ls_out) const {
    const int len = s.size();
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    std::vector<int64_t>& es = *es_out;
    std::vector<int64_t>& ls = *ls_out;
    es.resize(len + 2);
    ls.resize(len + 2);
    bool bad = false;
    int64_t t = d_.tstart[w];
    const bool mtw = d_.has_mtw;
    es[0] = t;
    int prev = 0;
    for (int k = 0; k < len; ++k) {
      const int c = s[k];
      t = d_.UpIf(mtw, c, std::max(t + tt[prev * n + c], d_.open[c]));  // [dot12]
      bad |= t > d_.close[c];
      es[k + 1] = t;
      prev = c;
    }
    t += tt[prev * n];
    es[len + 1] = t;
    bad |= t > d_.tend[w];
    t = d_.tend[w];
    ls[len + 1] = t;
    int next = 0;
    for (int k = len - 1; k >= 0; --k) {
      const int c = s[k];
      t = d_.DownIf(c, std::min(t - tt[c * n + next], d_.close[c]));
      ls[k + 1] = t;
      next = c;
    }
    ls[0] = t - tt[next];
    // [dot13] Route duration limit (tables after the P entries of ls).
    if (SubOn(w) && !SpanTables(s.data(), len, w, ls_out)) bad = true;
    return bad;
  }
  // True if the visits s can be served by vehicle w (time windows only).
  bool TimeFits(const std::vector<int>& s, int w) const {
    if (BrkOf(w) != nullptr) return BreakFits(s.data(), s.size(), w);
    if (!SpanFits(s.data(), s.size(), w)) return false;  // [dot13] (cold)
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    int64_t t = d_.tstart[w];
    int prev = 0;
    for (const int c : s) {
      t = d_.UpIf(d_.has_mtw, c, std::max(t + tt[prev * n + c], d_.open[c]));
      if (t > d_.close[c]) return false;
      prev = c;
    }
    return t + tt[prev * n] <= d_.tend[w];
  }
  // Same schedules for the same visits ([patch md] same time matrix too).
  bool SameTimes(int v, int w) const {
    return d_.tstart[v] == d_.tstart[w] && d_.tend[v] == d_.tend[w] &&
           d_.time_class[v] == d_.time_class[w] &&
           d_.brk_class[v] == d_.brk_class[w] &&  // [patch brk]
           FastIlsSameSub(d_, v, w);               // [dot13]
  }
  // [patch md] Length of the visits s under the length matrix lc.
  int64_t LenUnder(const std::vector<int>& s, int lc) const {
    if (s.empty()) return 0;
    const int n = d_.m + 1;
    const int64_t* lm = d_.Len(lc);
    int64_t l = 0;
    int prev = 0;
    for (const int c : s) {
      l += lm[prev * n + c];
      prev = c;
    }
    return l + lm[prev * n];
  }
  // [patch md] Length of route v if served by vehicle w.
  int64_t RouteLenFor(int v, int w) const {
    return d_.len_class[v] == d_.len_class[w]
               ? rlen_[v]
               : LenUnder(seq_[v], d_.len_class[w]);
  }
  // [patch bal] Global span length of visits s under gs class gc, of route v
  // if served by vehicle w, and the global span cost of the current routes
  // (coefficient x the longest route; empty routes have length 0).
  int64_t GsLenUnder(const std::vector<int>& s, int gc) const {
    if (s.empty()) return 0;
    const int n = d_.m + 1;
    const int64_t* gm = d_.Gs(gc);
    int64_t l = 0;
    int prev = 0;
    for (const int c : s) {
      l += gm[prev * n + c];
      prev = c;
    }
    return l + gm[prev * n];
  }
  int64_t GsLenFor(int v, int w) const {
    return d_.gs_class[v] == d_.gs_class[w]
               ? glen_[v]
               : GsLenUnder(seq_[v], d_.gs_class[w]);
  }
  int64_t MaxGsLen() const {
    int64_t mx = 0;
    for (const int64_t l : glen_) mx = std::max(mx, l);
    return mx;
  }
  int64_t SpanCost() const { return gs_ ? d_.gs_coef * MaxGsLen() : 0; }
  // Span cost added by a route of length `base` + `dl` when the longest
  // route has length gmax_ (base = route length - gmax_).
  int64_t GsExtra(int64_t base, int64_t dl) const {
    const int64_t x = base + dl;
    return x > 0 ? d_.gs_coef * x : 0;
  }
  static void Transpose(const std::vector<int64_t>& src, int n,
                        std::vector<int64_t>* dst) {
    const size_t nn = static_cast<size_t>(n) * n;
    for (size_t off = 0; off < src.size(); off += nn) {
      for (int a = 0; a < n; ++a) {
        for (int b = 0; b < n; ++b) {
          (*dst)[off + static_cast<size_t>(b) * n + a] =
              src[off + static_cast<size_t>(a) * n + b];
        }
      }
    }
  }
