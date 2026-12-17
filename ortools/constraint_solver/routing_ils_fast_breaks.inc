// Fragment of routing_ils.cc (textual include): [patch brk] FastIlsBreaks (no
// RoutingModel; also used by ort_cpp/bench).
namespace {

// [patch brk] begin (also extracted by ort_cpp/bench/mk.sh)
// Driver breaks of one class of vehicles (SetBreakIntervalsOfVehicle on the
// time dimension): nb mandatory breaks, break k of fixed duration dur[k]
// starting in [a[k], b[k]], ranges ordered and disjoint (b[k] + dur[k] <=
// a[k + 1]), hence taken in this order in any schedule. Semantics of
// GlobalVehicleBreaksConstraint (routing_constraints.cc, routing_breaks.cc)
// with fixed cumuls: a break never overlaps a visit [cumul(u), cumul(u) +
// svc[u]) (svc: node visit transits, svc[0] that of the vehicle start; the
// end has none); it lies before the start (end <= cumul(start)), after the
// end (start >= cumul(end)) or in a leg u -> w: start >= cumul(u) + svc[u],
// end <= cumul(w), and cumul(w) >= cumul(u) + transit(u, w) + the durations
// of the breaks of the leg (the slack of u absorbs them).
// Tables over (k, m), m breaks taken in a row from break k (k + m <= nb):
//   dsum: their total duration; chain: their end when taken as early as
//   possible from time -inf; gmax: the latest time from which they can still
//   be taken in a row (min over j < m of b[k + j] - dsum(k, j); kInf if m = 0).
// Leg u -> w with service start s at u, k breaks done, m breaks in the leg:
//   m = 0: arrival s + T; m > 0: needs s + svc[u] <= gmax(k, m), arrival
//   max(s + max(T, svc[u]) + dsum(k, m), chain(k, m)) (nondecreasing in m).
// Earlier is never worse for a given k (waiting is free), so the earliest
// schedule is a dynamic program over k (earliest service start per number of
// breaks done), and "the rest of the route is feasible from (node, k)" is
// "arrival <= latest(node, k)" (backward program).
// smax / emin: range of the start cumul upper bound / end cumul lower bound
// of the vehicles of the class (the departure may be delayed by breaks taken
// before the start; the remaining breaks start after max(arrival, emin)).
struct FastIlsBreaks {
  static constexpr int64_t kInf = std::numeric_limits<int64_t>::max() / 4;
  int nb = 0;
  std::vector<int64_t> a, b, dur;
  int64_t smax = kInf;
  int64_t emin = 0;
  std::vector<int64_t> svc;  // per local node (0: vehicle start)
  std::vector<int64_t> dsum, chain, gmax;  // (nb + 1)^2, index k * (nb+1) + m
  // [dot15] Interbreak limit (SetBreakDistanceDurationOfVehicle, -1: none),
  // exact check in routing_ils_fast_brkdist.inc; a, b, dur above are then a
  // relaxation (mandatory breaks only). x*: every break in index order
  // (optional short ones dropped), xel: long enough to count.
  int64_t xlim = -1;
  std::vector<int64_t> xa, xb, xdur;
  std::vector<char> xopt, xel;
  bool Empty() const { return a.empty() && xlim < 0; }
  void Build() {
    nb = a.size();
    const int K = nb + 1;
    dsum.assign(K * K, 0);
    chain.assign(K * K, -kInf);
    gmax.assign(K * K, kInf);
    for (int k = 0; k <= nb; ++k) {
      int64_t ds = 0, ch = -kInf, g = kInf;
      for (int m = 1; k + m <= nb; ++m) {
        const int j = k + m - 1;
        g = std::min(g, b[j] - ds);
        ch = std::max(ch, a[j]) + dur[j];
        ds += dur[j];
        dsum[k * K + m] = ds;
        chain[k * K + m] = ch;
        gmax[k * K + m] = g;
      }
    }
  }
  bool SameAs(const FastIlsBreaks& o) const {
    return a == o.a && b == o.b && dur == o.dur && smax == o.smax &&
           emin == o.emin && svc == o.svc && xlim == o.xlim && xa == o.xa &&
           xb == o.xb && xdur == o.xdur && xopt == o.xopt && xel == o.xel;
  }
  // Earliest starts at the vehicle start (breaks before the departure,
  // departure in [tstart, smax]); returns false if none.
  bool Start(int64_t tstart, int64_t* e, int* lo, int* hi) const {
    std::fill(e, e + nb + 1, kInf);
    *lo = nb + 1;
    *hi = -1;
    for (int k = 0; k <= nb; ++k) {
      const int64_t t = std::max(tstart, k == 0 ? -kInf : chain[k]);
      if (t > smax) break;
      if (k < nb && t + svc[0] > b[k]) continue;
      e[k] = t;
      *lo = std::min(*lo, k);
      *hi = k;
    }
    return *hi >= 0;
  }
  // One leg u -> w of the earliest schedule: ein[lo..hi] at u (visit su,
  // kInf: unreachable), eout[*olo..*ohi] at w (window [open, close], visit
  // sw; the end: [emin, tend], 0; entries outside the range are not set and
  // never read). Returns false if no state is left.
  bool Leg(const int64_t* ein, int lo, int hi, int64_t su, int64_t t,
           int64_t open, int64_t close, int64_t sw, int64_t* eout, int* olo,
           int* ohi) const {
    const int K = nb + 1;
    int nlo = K, nhi = -1;
    if (lo <= hi) std::fill(eout + lo, eout + K, kInf);
    for (int k = lo; k <= hi; ++k) {
      const int64_t s = ein[k];
      if (s >= kInf) continue;
      // No break in the leg; more breaks only arrive later.
      const int64_t x0 = std::max(s + t, open);
      if (x0 > close) continue;
      if ((k == nb || x0 + sw <= b[k]) && x0 < eout[k]) {
        eout[k] = x0;
        nlo = std::min(nlo, k);
        nhi = std::max(nhi, k);
      }
      const int64_t s0 = s + su;
      const int64_t base = s + std::max(t, su);
      const int i0 = k * K;
      for (int m = 1; k + m <= nb; ++m) {
        if (s0 > gmax[i0 + m]) break;
        const int64_t x =
            std::max(std::max(base + dsum[i0 + m], chain[i0 + m]), open);
        if (x > close) break;
        const int k2 = k + m;
        if (k2 < nb && x + sw > b[k2]) continue;
        if (x < eout[k2]) {
          eout[k2] = x;
          nlo = std::min(nlo, k2);
          nhi = std::max(nhi, k2);
        }
      }
    }
    *olo = nlo;
    *ohi = nhi;
    return nhi >= 0;
  }
  // Latest arrivals at the end (-kInf: none).
  void End(int64_t tend, int64_t* l) const {
    for (int k = 0; k <= nb; ++k) {
      const int64_t x = k < nb ? std::min(tend, b[k]) : tend;
      l[k] = x < emin ? -kInf : x;
    }
  }
  // Backward leg: lw[0..nb] latest arrivals at w, writes those at u (window
  // [open, close], visit su), leg time t, for k in [lo, hi] (-kInf outside:
  // callers pass the range of the earliest schedule at u widened by kBreaksUp
  // above; with the triangle inequality no insertion before u lowers its
  // smallest k, and an insertion adding more than kBreaksUp breaks before u
  // is rare: the range only makes the checks stricter, never wrong). Latest
  // arrivals never decrease with k in the range (a break done earlier can be
  // replaced by waiting), hence the stop when the breaks of the leg end after
  // the largest one.
  static constexpr int kBreaksUp = 2;
  void LegBack(const int64_t* lw, int64_t su, int64_t t, int64_t open,
               int64_t close, int lo, int hi, int64_t* lu) const {
    const int K = nb + 1;
    hi = std::min(hi, nb);
    int64_t lmax = -kInf;
    for (int k = nb; k >= 0; --k) {
      if (lw[k] > -kInf) {
        lmax = lw[k];
        break;
      }
    }
    for (int k = 0; k < lo && k <= nb; ++k) lu[k] = -kInf;
    for (int k = std::max(hi + 1, lo); k <= nb; ++k) lu[k] = -kInf;
    for (int k = lo; k <= hi; ++k) {
      int64_t best = lw[k] - t;
      for (int m = 1; k + m <= nb; ++m) {
        const int i = k * K + m;
        const int64_t g = gmax[i] - su;
        if (g <= best || chain[i] > lmax) break;  // gmax nonincreasing in m
        const int64_t l2 = lw[k + m];
        if (chain[i] > l2) continue;
        best = std::max(best, std::min(l2 - std::max(t, su) - dsum[i], g));
      }
      best = std::min(best, close);
      if (k < nb) best = std::min(best, b[k] - su);
      lu[k] = best < open ? -kInf : best;
    }
  }
  // True if a visit (window [oc, cc], visit sc) fits between u (earliest
  // starts eu[lo..hi], visit su, time t1 to the visit) and w (latest
  // arrivals lw, time t2 from the visit).
  bool InsertOk(const int64_t* eu, int lo, int hi, int64_t su, int64_t t1,
                int64_t oc, int64_t cc, int64_t sc, int64_t t2,
                const int64_t* lw) const {
    const int K = nb + 1;
    const int64_t bt2 = std::max(t2, sc);
    for (int k = lo; k <= hi; ++k) {
      const int64_t s = eu[k];
      if (s >= kInf) continue;
      const int64_t s0 = s + su;
      const int64_t base = s + std::max(t1, su);
      const int i0 = k * K;
      for (int m1 = 0; k + m1 <= nb; ++m1) {
        int64_t x;
        if (m1 == 0) {
          x = std::max(s + t1, oc);
        } else {
          if (s0 > gmax[i0 + m1]) break;
          x = std::max(std::max(base + dsum[i0 + m1], chain[i0 + m1]), oc);
        }
        if (x > cc) break;
        const int k1 = k + m1;
        if (k1 < nb && x + sc > b[k1]) continue;
        if (x + t2 <= lw[k1]) return true;
        const int64_t x0 = x + sc;
        const int64_t xb = x + bt2;
        const int i1 = k1 * K;
        for (int m2 = 1; k1 + m2 <= nb; ++m2) {
          if (x0 > gmax[i1 + m2]) break;
          if (std::max(xb + dsum[i1 + m2], chain[i1 + m2]) <= lw[k1 + m2]) {
            return true;
          }
        }
      }
    }
    return false;
  }
};
// [patch brk] end

}  // namespace
