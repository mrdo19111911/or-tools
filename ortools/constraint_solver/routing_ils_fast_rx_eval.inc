// Fragment of routing_ils.cc (textual include): [d25g] exact evaluation of the
// routes of FastIlsRx: feasibility and costs of the dimensions, given the
// windows in force (user constraints).
namespace {

constexpr int64_t kFastIlsRxNone = std::numeric_limits<int64_t>::max() / 4;

// A route with everything needed to try insertions.
struct FastIlsRxRoute {
  std::vector<int> seq;  // start, visits, end
  bool ok = false;
  int64_t arc = 0;       // arcs + fixed cost, 0 if empty
  struct Chain {
    // T ranges per position: reachable from the start (hull of the zones) /
    // from which the end can be reached (breaks and y left out).
    std::vector<int64_t> fl, fh, bl, bh;
    std::vector<std::vector<FastIlsRxZone>> zones;  // not for plain chains
    std::vector<FastIlsRxEnd> ends;                 // chains with costs
    int64_t transit = 0;                            // chains with costs
  };
  std::vector<Chain> ch;
  bool Used() const { return seq.size() > 2; }
};

class FastIlsRxEval {
 public:
  struct Window {  // cumul windows in force, per chain
    std::vector<int64_t> lo, hi, lo2, hi2;
  };
  explicit FastIlsRxEval(const FastIlsRx& d) : d_(d), win_(d.chains.size()) {
    for (size_t c = 0; c < win_.size(); ++c) ResetWindow(c);
  }
  std::vector<Window>& windows() { return win_; }
  void ResetWindow(size_t c) {
    const FastIlsRxChain& x = d_.chains[c];
    win_[c].lo = x.t.lo;
    win_[c].hi = x.t.hi;
    win_[c].lo2 = x.y.lo;
    win_[c].hi2 = x.y.hi;
  }

  // Zones at w after the arc u -> w, from those at u. False: none.
  bool Extend(int c, int v, int u, int w, const std::vector<FastIlsRxZone>& in,
              std::vector<FastIlsRxZone>* out) const {
    const FastIlsRxChain& x = d_.chains[c];
    const Window& win = win_[c];
    FastIlsRxLeg g;
    g.t = x.t.Transit(d_.n, v, u, w);
    g.s0 = x.t.s0[u];
    g.s1 = x.t.s1[u];
    g.lo = win.lo[w];
    g.hi = std::min(win.hi[w], x.t.cap[v]);
    if (x.y.dim >= 0) {
      g.t2 = x.y.Transit(d_.n, v, u, w);
      g.u0 = x.y.s0[u];
      g.u1 = x.y.s1[u];
      g.linked = x.linked[u];
      g.lo2 = win.lo2[w];
      g.hi2 = std::min(win.hi2[w], x.y.cap[v]);
    } else {
      g.clock = true;
    }
    const FastIlsBreaks* const b = x.brk_of[v] < 0 ? nullptr : &x.brk[x.brk_of[v]];
    out->clear();
    FastIlsRxZone z;
    for (int i = 0; i < static_cast<int>(in.size()); ++i) {
      if (FastIlsRxStep(in[i], g, kFastIlsRxInf, 0, -kFastIlsRxInf, &z)) {
        z.from = i;
        FastIlsRxAdd(z, out);
      }
      if (b == nullptr) continue;
      const int K = b->nb + 1;
      for (int m = 1; in[i].k + m <= b->nb; ++m) {
        const int at = in[i].k * K + m;
        const int64_t cut = b->gmax[at] - b->svc[u];
        if (cut < in[i].tl) break;  // gmax does not increase with m
        const int64_t smin = b->dsum[at] + std::max<int64_t>(0, b->svc[u] - g.t);
        if (!FastIlsRxStep(in[i], g, cut, smin, b->chain[at], &z)) continue;
        z.k = in[i].k + m;
        z.from = i;
        FastIlsRxAdd(z, out);
      }
    }
    return !out->empty();
  }

  // Zones at the start of vehicle v.
  bool Begin(int c, int v, std::vector<FastIlsRxZone>* out) const {
    const FastIlsRxChain& x = d_.chains[c];
    const Window& win = win_[c];
    const int s = d_.start[v];
    out->clear();
    FastIlsRxZone z;
    z.tl = win.lo[s];
    z.th = std::min(win.hi[s], x.t.cap[v]);
    if (x.y.dim >= 0) {
      z.yl = win.lo2[s];
      z.yh = std::min(win.hi2[s], x.y.cap[v]);
      z.dl = -kFastIlsRxInf;
      z.dh = kFastIlsRxInf;
    } else {
      z.yl = z.tl;
      z.yh = z.th;
    }
    const FastIlsBreaks* const b = x.brk_of[v] < 0 ? nullptr : &x.brk[x.brk_of[v]];
    for (int k = 0; k <= (b == nullptr ? 0 : b->nb); ++k) {
      FastIlsRxZone y = z;
      y.k = k;
      if (k > 0) y.tl = std::max(y.tl, b->chain[k]);
      if (y.Close()) FastIlsRxAdd(y, out);
    }
    return !out->empty();
  }

  // Zones at the end once the breaks left are taken after it, span limit.
  bool Finish(int c, int v, std::vector<FastIlsRxZone>* zones) const {
    const FastIlsRxChain& x = d_.chains[c];
    const FastIlsBreaks* const b = x.brk_of[v] < 0 ? nullptr : &x.brk[x.brk_of[v]];
    size_t kept = 0;
    for (FastIlsRxZone z : *zones) {
      if (b != nullptr && z.k < b->nb) {
        z.th = std::min(z.th, b->gmax[z.k * (b->nb + 1) + b->nb - z.k]);
      }
      if (x.clock && x.span_ub[v] < kFastIlsRxInf) z.dl = std::max(z.dl, -x.span_ub[v]);
      if (z.Close()) (*zones)[kept++] = z;
    }
    zones->resize(kept);
    return kept > 0;
  }
  static void Ends(const std::vector<FastIlsRxZone>& zones,
                   std::vector<FastIlsRxEnd>* out) {
    out->clear();
    for (const FastIlsRxZone& z : zones) out->push_back({z.tl, z.yh, -z.dh});
  }

  // Everything of route r (seq set) of vehicle v; false: not feasible.
  bool Fill(int v, FastIlsRxRoute* r) const {
    const std::vector<int>& q = r->seq;
    const int len = q.size();
    r->ok = false;
    r->arc = 0;
    if (r->Used()) {
      r->arc = d_.fixed[v];
      for (int i = 1; i < len; ++i) r->arc += d_.Cost(v, q[i - 1], q[i]);
    }
    for (int i = 1; i < len && !d_.ban.empty(); ++i) {  // empty routes too
      if (d_.ban[static_cast<size_t>(q[i - 1]) * d_.n + q[i]]) return false;
    }
    r->ch.resize(d_.chains.size());
    for (size_t c = 0; c < d_.chains.size(); ++c) {
      const FastIlsRxChain& x = d_.chains[c];
      const Window& win = win_[c];
      FastIlsRxRoute::Chain& h = r->ch[c];
      h.fl.resize(len), h.fh.resize(len), h.bl.resize(len), h.bh.resize(len);
      const bool plain = x.Plain();
      if (!plain) {
        h.zones.resize(len);
        if (!Begin(c, v, &h.zones[0])) return false;
      }
      h.transit = 0;
      for (int i = 0; i < len; ++i) {
        const int w = q[i];
        if (i > 0 && x.Costs()) h.transit += x.t.Transit(d_.n, v, q[i - 1], w);
        if (!plain) {
          if (i > 0 && !Extend(c, v, q[i - 1], w, h.zones[i - 1], &h.zones[i])) return false;
          if (i == len - 1 && !Finish(c, v, &h.zones[i])) return false;
          h.fl[i] = h.zones[i][0].tl;
          h.fh[i] = h.zones[i][0].th;
          for (const FastIlsRxZone& z : h.zones[i]) {
            h.fl[i] = std::min(h.fl[i], z.tl);
            h.fh[i] = std::max(h.fh[i], z.th);
          }
          continue;
        }
        h.fl[i] = win.lo[w];
        h.fh[i] = std::min(win.hi[w], x.t.cap[v]);
        if (i > 0) {
          const int u = q[i - 1];
          const int64_t t = x.t.Transit(d_.n, v, u, w);
          h.fl[i] = std::max(h.fl[i], h.fl[i - 1] + t + x.t.s0[u]);
          h.fh[i] = std::min(h.fh[i], h.fh[i - 1] + t + x.t.s1[u]);
        }
        if (h.fl[i] > h.fh[i]) return false;
      }
      for (int i = len - 1; i >= 0; --i) {
        const int u = q[i];
        h.bl[i] = win.lo[u];
        h.bh[i] = std::min(win.hi[u], x.t.cap[v]);
        if (i == len - 1) continue;
        const int64_t t = x.t.Transit(d_.n, v, u, q[i + 1]);
        h.bl[i] = std::max(h.bl[i], h.bl[i + 1] - t - x.t.s1[u]);
        h.bh[i] = std::min(h.bh[i], h.bh[i + 1] - t - x.t.s0[u]);
      }
      if (x.Costs()) Ends(h.zones[len - 1], &h.ends);
    }
    r->ok = true;
    return true;
  }

  // Visit c between positions i - 1 and i of r: necessary, and exact for the
  // plain chains.
  bool Gap(const FastIlsRxRoute& r, int v, int i, int c) const {
    const int a = r.seq[i - 1], b = r.seq[i];
    for (size_t k = 0; k < d_.chains.size(); ++k) {
      const FastIlsRxDim& t = d_.chains[k].t;
      const FastIlsRxRoute::Chain& h = r.ch[k];
      const int64_t t1 = t.Transit(d_.n, v, a, c), t2 = t.Transit(d_.n, v, c, b);
      const int64_t lo = std::max(win_[k].lo[c], h.fl[i - 1] + t1 + t.s0[a]);
      const int64_t hi = std::min(std::min(win_[k].hi[c], t.cap[v]),
                                  h.fh[i - 1] + t1 + t.s1[a]);
      if (lo > hi || lo + t2 + t.s0[c] > h.bh[i] || hi + t2 + t.s1[c] < h.bl[i]) {
        return false;
      }
    }
    return true;
  }

  // The rest of chain k (not plain) of r with c inserted at i; its ends in *out.
  bool Tail(const FastIlsRxRoute& r, int v, int i, int c, int k,
            std::vector<FastIlsRxEnd>* out) {
    const FastIlsRxRoute::Chain& h = r.ch[k];
    if (!Extend(k, v, r.seq[i - 1], c, h.zones[i - 1], &a_)) return false;
    int u = c;
    for (size_t j = i; j < r.seq.size(); ++j) {
      if (!Extend(k, v, u, r.seq[j], a_, &b_)) return false;
      a_.swap(b_);
      u = r.seq[j];
    }
    if (!Finish(k, v, &a_)) return false;
    if (d_.chains[k].Costs()) Ends(a_, out);
    return true;
  }

 private:
  const FastIlsRx& d_;
  std::vector<Window> win_;
  std::vector<FastIlsRxZone> a_, b_;
};

}  // namespace
