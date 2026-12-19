// Fragment of routing_ils.cc (textual include), [c21]: schedule of one route
// under the pair time bounds of FastIlsStnData (pickup-to-delivery limits,
// precedences inside a pair). Included after routing_ils_fast_data.inc. No
// model dependency (also used by the bench harness and the fuzz test).
//
// The start times of a route form a simple temporal network: chain edges
// t[k] >= t[k-1] + tt (waiting is free), windows, route start / end, and per
// bounded pair (pickup at kp, delivery at kq > kp) a forward edge
// t[kq] >= t[kp] + lo and a back edge t[kp] >= t[kq] - hi. The earliest
// (latest) times are its least (greatest) solution: one forward (backward)
// pass handles the chain and the forward (back) edges, the other edges are
// then repaired and the pass redone from the first changed position. A
// shortest path uses each repaired edge at most once, so |edges| + 1 passes
// suffice; one more change means a positive cycle (infeasible). Times only
// move one way, so each pass keeps the previous value as a bound.
namespace {

struct FastIlsStnEdge {
  int kp, kq;  // 1-based positions of the pickup / delivery
  int64_t lo, hi;
};

// Scratch of the functions below.
struct FastIlsStnWork {
  std::vector<int> pos;   // per node: last 1-based position seen (stale ok)
  std::vector<int> at_p;  // per position: edge whose pickup is there, or -1
  std::vector<FastIlsStnEdge> e;  // bounded pairs of the route, by kq
  std::vector<int64_t> pre;       // travel time prefix sums
  std::vector<int> seq;           // route with inserted visits
  std::vector<int64_t> es;        // earliest times of seq
};

// Bounded pairs of route s (len visits) into w.e; returns their number.
inline int FastIlsStnEdges(const FastIlsData& d, const int* s, int len,
                           FastIlsStnWork& w) {
  const FastIlsStnData& st = d.stn;
  if (w.pos.size() < static_cast<size_t>(d.m + 1)) w.pos.assign(d.m + 1, 0);
  w.e.clear();
  for (int k = 1; k <= len; ++k) {
    const int c = s[k - 1];
    w.pos[c] = k;
    if (!st.on[c] || d.pd_role[c] != 2) continue;
    const int p = d.sibling[c];
    const int kp = w.pos[p];
    if (kp >= 1 && kp < k && s[kp - 1] == p) {
      w.e.push_back({kp, k, st.lo[c], st.hi[c]});
    }
  }
  if (!w.e.empty()) {
    w.at_p.assign(len + 2, -1);
    for (int i = 0; i < static_cast<int>(w.e.size()); ++i) w.at_p[w.e[i].kp] = i;
  }
  return w.e.size();
}

// Earliest start times es[0..len+1] of route s on vehicle v with the edges
// of w.e (FastIlsStnEdges first). False if infeasible.
inline bool FastIlsStnEarliest(const FastIlsData& d, const int* s, int len,
                               int v, const FastIlsStnWork& w, int64_t* es) {
  const int n = d.m + 1;
  const int64_t* tt = d.Tt(d.time_class[v]);
  const int ne = w.e.size();
  es[0] = d.tstart[v];
  int from = 1;
  bool fresh = true;
  for (int round = 0;; ++round) {
    int ei = 0;
    while (ei < ne && w.e[ei].kq < from) ++ei;
    for (int k = from; k <= len; ++k) {
      const int c = s[k - 1];
      const int prev = k > 1 ? s[k - 2] : 0;
      int64_t t = std::max(es[k - 1] + tt[prev * n + c], d.open[c]);
      if (ei < ne && w.e[ei].kq == k) {
        if (w.e[ei].lo > -kFastIlsStnInf) {
          t = std::max(t, es[w.e[ei].kp] + w.e[ei].lo);
        }
        ++ei;
      }
      if (!fresh) t = std::max(t, es[k]);
      if (t > d.close[c]) return false;
      es[k] = t;
    }
    if (from <= len + 1) {
      es[len + 1] = es[len] + tt[(len > 0 ? s[len - 1] : 0) * n];
      if (es[len + 1] > d.tend[v]) return false;
    }
    from = len + 1;
    for (const FastIlsStnEdge& e : w.e) {
      if (e.hi < kFastIlsStnInf && es[e.kq] - es[e.kp] > e.hi) {
        es[e.kp] = es[e.kq] - e.hi;
        from = std::min(from, e.kp);
      }
    }
    if (from > len) return true;
    if (round >= ne) return false;
    fresh = false;
  }
}

// Latest start times ls[0..len+1] (same edges), for a feasible route.
inline void FastIlsStnLatest(const FastIlsData& d, const int* s, int len,
                             int v, const FastIlsStnWork& w, int64_t* ls) {
  const int n = d.m + 1;
  const int64_t* tt = d.Tt(d.time_class[v]);
  const int ne = w.e.size();
  ls[len + 1] = d.tend[v];
  int from = len;
  bool fresh = true;
  for (int round = 0; round <= ne; ++round) {
    for (int k = from; k >= 1; --k) {
      const int c = s[k - 1];
      const int next = k < len ? s[k] : 0;
      int64_t t = std::min(ls[k + 1] - tt[c * n + next], d.close[c]);
      const int ei = ne > 0 ? w.at_p[k] : -1;
      if (ei >= 0 && w.e[ei].lo > -kFastIlsStnInf) {
        t = std::min(t, ls[w.e[ei].kq] - w.e[ei].lo);
      }
      if (!fresh) t = std::min(t, ls[k]);
      ls[k] = t;
    }
    from = 0;
    for (const FastIlsStnEdge& e : w.e) {
      if (e.hi < kFastIlsStnInf && ls[e.kq] > ls[e.kp] + e.hi) {
        ls[e.kq] = ls[e.kp] + e.hi;
        from = std::max(from, e.kq);
      }
    }
    if (from == 0) break;
    fresh = false;
  }
  ls[0] = ls[1] - tt[len > 0 ? s[0] : 0];
}

// Appends to ls (len + 2 entries) the insertion table of the route: per gap
// i in [0, len] (before visit i) the slack hi - (travel time from the pickup
// to the delivery) of the tightest upper bound spanning the gap
// (kFastIlsStnInf if none), then the number of bounded pairs, then the
// travel time prefix sums pre[1..len] (pre[k]: from the first visit to the
// k-th one).
inline void FastIlsStnTable(const FastIlsData& d, const int* s, int len, int v,
                            FastIlsStnWork& w, std::vector<int64_t>* ls) {
  const size_t P = len + 2;
  ls->resize(P + 2 * len + 2);
  int64_t* sl = ls->data() + P;
  int64_t* pre = sl + len + 1;  // pre[k] for k in [1, len]
  std::fill(sl, sl + len + 1, kFastIlsStnInf);
  sl[len + 1] = w.e.size();
  const int n = d.m + 1;
  const int64_t* tt = d.Tt(d.time_class[v]);
  if (len > 0) pre[1] = 0;
  for (int k = 1; k < len; ++k) pre[k + 1] = pre[k] + tt[s[k - 1] * n + s[k]];
  for (const FastIlsStnEdge& e : w.e) {
    if (e.hi >= kFastIlsStnInf) continue;
    const int64_t x = e.hi - (pre[e.kq] - pre[e.kp]);
    for (int i = e.kp; i < e.kq; ++i) sl[i] = std::min(sl[i], x);
  }
}

// Necessary conditions (O(1), table T = ls + len + 2 of FastIlsStnTable) for
// inserting c before s[i] (single) or c before s[i] and c2 before s[j]
// (pair): the travel time a gap gains stays within its slack, and the
// inserted pair's own upper bound covers its travel time. False: infeasible.
inline bool FastIlsStnInsFilter(const FastIlsData& d, const int* s, int len,
                                int v, const int64_t* T, int i, int c) {
  const int n = d.m + 1;
  const int64_t* tt = d.Tt(d.time_class[v]);
  const int a = i > 0 ? s[i - 1] : 0;
  const int b = i < len ? s[i] : 0;
  return tt[a * n + c] + tt[c * n + b] - tt[a * n + b] <= T[i];
}
inline bool FastIlsStnPairFilter(const FastIlsData& d, const int* s, int len,
                                 int v, const int64_t* T, int i, int c, int j,
                                 int c2) {
  const int n = d.m + 1;
  const int64_t* tt = d.Tt(d.time_class[v]);
  const int a = i > 0 ? s[i - 1] : 0;
  const int b = i < len ? s[i] : 0;
  int64_t path;
  if (i == j) {
    if (tt[a * n + c] + tt[c * n + c2] + tt[c2 * n + b] - tt[a * n + b] > T[i]) {
      return false;
    }
    path = tt[c * n + c2];
  } else {
    if (!FastIlsStnInsFilter(d, s, len, v, T, i, c)) return false;
    if (!FastIlsStnInsFilter(d, s, len, v, T, j, c2)) return false;
    const int64_t* pre = T + len + 1;
    path = tt[c * n + b] + pre[j] - pre[i + 1] + tt[s[j - 1] * n + c2];
  }
  return !d.stn.on[c2] || path <= d.stn.hi[c2];  // c2: the delivery
}

// Route times with the pair bounds (after the plain ones of ComputeTimes):
// es / ls exact, ls extended by FastIlsStnTable. Returns `bad` (route
// infeasible).
inline bool FastIlsStnTimes(const FastIlsData& d, const int* s, int len, int v,
                            bool bad, FastIlsStnWork& w,
                            std::vector<int64_t>* es, std::vector<int64_t>* ls) {
  FastIlsStnEdges(d, s, len, w);
  if (!w.e.empty() && !bad) {
    if (FastIlsStnEarliest(d, s, len, v, w, es->data())) {
      FastIlsStnLatest(d, s, len, v, w, ls->data());
    } else {
      bad = true;
    }
  }
  FastIlsStnTable(d, s, len, v, w, ls);
  return bad;
}

// Exact check: route s with c inserted before s[i] and (c2 > 0) c2 before
// s[j] (j >= i, as PairRouteOk) is feasible on vehicle v.
inline bool FastIlsStnInsertOk(const FastIlsData& d, const int* s, int len,
                               int v, FastIlsStnWork& w, int i, int c, int j,
                               int c2) {
  std::vector<int>& q = w.seq;
  q.assign(s, s + i);
  q.push_back(c);
  if (c2 > 0) {
    q.insert(q.end(), s + i, s + j);
    q.push_back(c2);
    q.insert(q.end(), s + j, s + len);
  } else {
    q.insert(q.end(), s + i, s + len);
  }
  const int ql = q.size();
  FastIlsStnEdges(d, q.data(), ql, w);
  w.es.resize(ql + 2);
  return FastIlsStnEarliest(d, q.data(), ql, v, w, w.es.data());
}

// Precedence t(s) >= t(f) + off across routes (FastIlsNarrowPrec): narrows
// the windows to close f <= m - off, open s >= m. The usable windows (reach
// from / back to a depot, best vehicle) bound the split; m balances the two
// widths left (as the split of the PyVRP workaround). Implied: no change.
// False if no split exists.
inline bool FastIlsNarrowWindows(FastIlsData* d, int f, int s, int64_t off) {
  if (d->close[f] + off <= d->open[s]) return true;  // implied
  const int n = d->m + 1;
  int64_t of = kFastIlsStnInf, cs = -kFastIlsStnInf;
  for (int v = 0; v < d->num_vehicles; ++v) {
    const int64_t* tt = d->Tt(d->time_class[v]);
    of = std::min(of, d->tstart[v] + tt[f]);
    cs = std::max(cs, d->tend[v] - tt[s * n]);
  }
  of = std::max(of, d->open[f]);
  cs = std::min(cs, d->close[s]);
  const int64_t lo = std::max(d->open[s], of + off);
  const int64_t hi = std::min(cs, d->close[f] + off);
  if (lo > hi) return false;
  const int64_t m = std::clamp((cs + of + off) / 2, lo, hi);
  d->close[f] = std::min(d->close[f], m - off);
  d->open[s] = std::max(d->open[s], m);
  return true;
}

}  // namespace
