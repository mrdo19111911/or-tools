// Fragment of routing_ils.cc (textual include): [d25g] "exact routes" (rx), the
// zones of the route evaluation. State at a node: k breaks done and a zone of
// (T, y), T the cumul of the dimension, y either the cumul of a dimension whose
// slacks are linked to those of T (it grows with T while waiting) or the
// departure time (a frozen clock). A zone is a set of integer pairs given by
// bounds on T, y and y - T; the steps below keep that form exactly (each is the
// elimination of one variable from a system of differences).
namespace {

constexpr int64_t kFastIlsRxInf = int64_t{1} << 58;

struct FastIlsRxZone {
  int64_t tl = 0, th = 0, yl = 0, yh = 0, dl = 0, dh = 0;  // d = y - T
  int k = 0;      // breaks done
  int from = -1;  // zone of the previous node it comes from
  // Tightest bounds of the same set; false if it is empty.
  bool Close() {
    tl = std::max(tl, yl - dh);
    th = std::min(th, yh - dl);
    yl = std::max(yl, tl + dl);
    yh = std::min(yh, th + dh);
    dl = std::max(dl, yl - th);
    dh = std::min(dh, yh - tl);
    return tl <= th && yl <= yh && dl <= dh;
  }
  bool Covers(const FastIlsRxZone& o) const {
    return k == o.k && tl <= o.tl && th >= o.th && yl <= o.yl && yh >= o.yh &&
           dl <= o.dl && dh >= o.dh;
  }
};

// Leg u -> w: transits, slack ranges of u, windows of w.
struct FastIlsRxLeg {
  int64_t t = 0, t2 = 0;        // transits of T and of y
  int64_t s0 = 0, s1 = 0;       // slack of T
  int64_t u0 = 0, u1 = 0;       // slack of y (not a frozen clock)
  int64_t lo = 0, hi = 0;       // window of T at w
  int64_t lo2 = -kFastIlsRxInf, hi2 = kFastIlsRxInf;  // window of y at w
  bool clock = false;           // y is frozen
  bool linked = false;          // one slack for T and y
};

// The zone after the leg, T leaving at most at `cut`, a slack >= smin and an
// arrival >= tmin (breaks of the leg). False if empty.
inline bool FastIlsRxStep(const FastIlsRxZone& z, const FastIlsRxLeg& g,
                          int64_t cut, int64_t smin, int64_t tmin,
                          FastIlsRxZone* out) {
  FastIlsRxZone r = z;
  if (cut < r.th) {
    r.th = cut;
    if (!r.Close()) return false;
  }
  int64_t s0 = std::max(g.s0, smin), s1 = g.s1;
  if (g.linked) {
    s0 = std::max(s0, g.u0);
    s1 = std::min(s1, g.u1);
  }
  if (s0 > s1) return false;
  r.tl += g.t + s0;
  r.th += g.t + s1;
  if (g.linked) {
    r.yl += g.t2 + s0;
    r.yh += g.t2 + s1;
    r.dl += g.t2 - g.t;
    r.dh += g.t2 - g.t;
  } else {
    r.dl -= g.t + s1;
    r.dh -= g.t + s0;
    if (!g.clock) {
      r.yl += g.t2 + g.u0;
      r.yh += g.t2 + g.u1;
      r.dl += g.t2 + g.u0;
      r.dh += g.t2 + g.u1;
    }
  }
  r.tl = std::max(r.tl, std::max(g.lo, tmin));
  r.th = std::min(r.th, g.hi);
  r.yl = std::max(r.yl, g.lo2);
  r.yh = std::min(r.yh, g.hi2);
  if (!r.Close()) return false;
  *out = r;
  return true;
}

// Adds z to the union `out` unless covered; drops the zones it covers.
inline void FastIlsRxAdd(const FastIlsRxZone& z, std::vector<FastIlsRxZone>* out) {
  size_t kept = 0;
  for (size_t i = 0; i < out->size(); ++i) {
    if ((*out)[i].Covers(z)) return;  // nothing dropped before: z covers none
  }
  for (size_t i = 0; i < out->size(); ++i) {
    if (!z.Covers((*out)[i])) (*out)[kept++] = (*out)[i];
  }
  out->resize(kept);
  out->push_back(z);
}

// What a route offers at its end: arrival >= e, departure <= s, and
// arrival - departure >= d; for a departure >= L (L <= s) the earliest arrival
// is max(e, L + d), and the shortest duration stays d.
struct FastIlsRxEnd {
  int64_t e = 0, s = 0, d = 0;
};

}  // namespace
