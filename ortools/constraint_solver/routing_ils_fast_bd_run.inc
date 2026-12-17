// Fragment of routing_ils.cc (textual include): [dot15] the label program of
// routing_ils_fast_brkdist.inc over a route, leg by leg (no RoutingModel;
// also used by ort_cpp/bench).
namespace {

// One run: Begin (labels of the start) or Load (saved labels), Step per leg,
// Finish. Labels of a position: slot k (k = 0..J breaks decided) holds
// cnt[k] <= C labels at lab[k * C ..].
struct FastIlsBdRun {
  static constexpr int64_t kBig = int64_t{1} << 56;
  static constexpr int C = kFastIlsBdCap;
  const FastIlsBreaks* br = nullptr;
  int J = 0, g0 = 0;
  FastIlsBdLab* cur = nullptr;
  FastIlsBdLab* nxt = nullptr;
  int* ccur = nullptr;
  int* cnxt = nullptr;
  const FastIlsBdWork* wk = nullptr;

  // Latest service start at a node (visit sw) with k breaks decided.
  int64_t Deadline(int k, int64_t close, int64_t sw) const {
    return k < J && !br->xopt[k] ? std::min(close, br->xb[k] - sw) : close;
  }
  // Workspace; uniform suffix [g0, J): identical mandatory breaks that fit
  // after any end (tend: latest end); there a label of slot k beats the same
  // or a worse one of slot k' > k (map break i of the k' schedule to
  // i - (k' - k), the extra ones after the end).
  void Setup(const FastIlsBreaks& b, int64_t tend, FastIlsBdWork* w) {
    br = &b;
    J = b.xa.size();
    FastIlsBdTables(b, w);
    wk = w;
    for (int z = 0; z < 2; ++z) {
      if (static_cast<int>(w->cnt[z].size()) < J + 1) {
        w->lab[z].resize(static_cast<size_t>(J + 1) * C);
        w->cnt[z].resize(J + 1);
      }
    }
    cur = w->lab[0].data();
    nxt = w->lab[1].data();
    ccur = w->cnt[0].data();
    cnxt = w->cnt[1].data();
    g0 = J;
    if (J == 0 || b.xopt[J - 1]) return;
    const int64_t tc = std::min(tend, kBig);
    const int64_t a = b.xa[J - 1], bb = b.xb[J - 1], d = b.xdur[J - 1];
    for (int i = J - 1; i >= 0; --i) {
      if (b.xopt[i] || b.xa[i] != a || b.xb[i] != bb || b.xdur[i] != d ||
          b.xel[i] != b.xel[J - 1] || bb < std::max(a, tc) + (J - i) * d) {
        break;
      }
      g0 = i;
    }
  }
  bool Dominates(const FastIlsBdLab& f, const FastIlsBdLab& l) const {
    return f.lo <= l.lo && f.r >= l.r && f.hi + f.r >= l.hi + l.r;
  }
  void Prune(FastIlsBdLab* lab, int* cnt) const {
    FastIlsBdLab fr[16];
    int nf = 0;
    for (int k = g0; k <= J; ++k) {
      int m = 0;
      for (int i = 0; i < cnt[k]; ++i) {
        const FastIlsBdLab l = lab[k * C + i];
        bool dom = false;
        for (int f = 0; f < nf && !dom; ++f) dom = Dominates(fr[f], l);
        if (!dom) lab[k * C + m++] = l;
      }
      for (int i = 0; i < m && nf < 16; ++i) fr[nf++] = lab[k * C + i];
      cnt[k] = m;
    }
  }
  // Labels of the start: departure in [tstart, br.smax].
  void Begin(int64_t tstart) {
    std::fill(ccur, ccur + J + 1, 0);
    const int64_t smax = std::min(br->smax, kBig);
    int64_t e = -kBig;  // end of the mandatory breaks before the start
    for (int k = 0; k <= J; ++k) {
      if (k > 0 && !br->xopt[k - 1]) {
        const int64_t s = std::max(e, br->xa[k - 1]);
        if (s > br->xb[k - 1]) break;
        e = s + br->xdur[k - 1];
      }
      FastIlsBdAdd(std::max(tstart, e), smax, br->xlim,
                   Deadline(k, smax, br->svc[0]), cur + k * C, &ccur[k]);
    }
    Prune(cur, ccur);
  }
  void Load(const FastIlsBdLab* lab, const int* cnt) {
    std::copy(cnt, cnt + J + 1, ccur);
    for (int k = 0; k <= J; ++k) std::copy(lab + k * C, lab + k * C + cnt[k], cur + k * C);
  }
  void Save(FastIlsBdLab* lab, int* cnt) const {
    std::copy(ccur, ccur + J + 1, cnt);
    for (int k = 0; k <= J; ++k) std::copy(cur + k * C, cur + k * C + ccur[k], lab + k * C);
  }
  // Leg g into the next position; false if no label is left.
  bool Step(FastIlsBdLeg g) {
    g.close = std::min(g.close, kBig);
    std::fill(cnxt, cnxt + J + 1, 0);
    for (int k = 0; k <= J; ++k) {
      for (int i = 0; i < ccur[k]; ++i) {
        const FastIlsBdLab l = cur[k * C + i];
        FastIlsBdAdd(std::max(l.lo + g.t, g.open), l.hi + g.t, l.r - g.t,
                     Deadline(k, g.close, g.sw), nxt + k * C, &cnxt[k]);
        for (int e = k; e < J && e < k + kFastIlsBdLegMax; ++e) {
          int64_t ylo, al, be;
          if (!FastIlsBdChain(*br, l, g, k, e, *wk, &ylo, &al, &be)) break;
          if (ylo > g.close) break;
          FastIlsBdAdd(ylo, be - al, al, Deadline(e + 1, g.close, g.sw),
                       nxt + (e + 1) * C, &cnxt[e + 1]);
        }
      }
    }
    bool any = false;
    for (int k = 0; k <= J; ++k) {  // optional breaks skipped
      if (k < J && br->xopt[k]) {
        for (int i = 0; i < cnxt[k]; ++i) {
          const FastIlsBdLab l = nxt[k * C + i];
          FastIlsBdAdd(l.lo, l.hi, l.r, Deadline(k + 1, g.close, g.sw),
                       nxt + (k + 1) * C, &cnxt[k + 1]);
        }
      }
      any |= cnxt[k] > 0;
    }
    if (!any) return false;
    Prune(nxt, cnxt);
    std::swap(cur, nxt);
    std::swap(ccur, cnxt);
    return true;
  }
  // True if every saved label (lab, cnt) is beaten by a current one (same
  // slot, or a lower one in the uniform suffix): the rest of a route that
  // was feasible from the saved labels is then feasible from these.
  bool Covers(const FastIlsBdLab* lab, const int* cnt) const {
    for (int k = 0; k <= J; ++k) {
      for (int i = 0; i < cnt[k]; ++i) {
        const FastIlsBdLab& l = lab[k * C + i];
        bool dom = false;
        for (int q = k >= g0 ? g0 : k; q <= k && !dom; ++q) {
          for (int f = 0; f < ccur[q] && !dom; ++f) {
            dom = Dominates(cur[q * C + f], l);
          }
        }
        if (!dom) return false;
      }
    }
    return true;
  }
  // At the end (labels of the end position): the arrival lo (cover lo + r
  // >= lo), mandatory breaks left chained after it.
  bool Finish() const {
    for (int k = 0; k <= J; ++k) {
      for (int i = 0; i < ccur[k]; ++i) {
        int64_t e = cur[k * C + i].lo;
        bool ok = true;
        for (int q = k; q < J && ok; ++q) {
          if (br->xopt[q]) continue;
          const int64_t s = std::max(e, br->xa[q]);
          ok = s <= br->xb[q];
          e = s + br->xdur[q];
        }
        if (ok) return true;
      }
    }
    return false;
  }
};

// True if the route has a schedule with the breaks and the interbreak limit
// of br (xlim >= 0): len visits, leg(j) for j = 1..len + 1 the leg into path
// position j (the end: window [br.emin, tend], visit 0); departure in
// [tstart, br.smax], visit br.svc[0] at the start.
template <typename LegFn>
bool FastIlsBdFeasible(const FastIlsBreaks& br, int len, int64_t tstart,
                       LegFn leg, FastIlsBdWork* w) {
  FastIlsBdRun run;
  run.Setup(br, leg(len + 1).close, w);
  run.Begin(tstart);
  for (int j = 1; j <= len + 1; ++j) {
    if (!run.Step(leg(j))) return false;
  }
  return run.Finish();
}

}  // namespace
