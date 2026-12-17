// Fragment of routing_ils.cc (textual include): [dot15] exact interbreak
// check (no RoutingModel; also used by ort_cpp/bench).
namespace {

// Semantics (routing.cc SetBreakDistanceDurationOfVehicle, the ordering of
// the breaks by index when a vehicle has an interbreak limit, routing_breaks.cc
// PropagateInterbreak) with fixed cumuls: breaks are taken in index order
// (break j starts after break j - 1 ends, unperformed ones excepted); the
// timeline is covered by (-inf, cumul(start) + L), [cumul(end), +inf) and
// [s, e + L) for each performed break [s, e) of duration >= the minimum
// (xel); placement of breaks as in FastIlsBreaks (before the start, after
// the end, or in a leg u -> w after the visit of u, before cumul(w), the leg
// needing transit + break durations). With breaks in time order, the cover
// condition is: every break of the route starts by the cover (cumul(start)
// + L, then the end of the last counted break + L) and cumul(end) <= cover.
// Program over the path positions and k = breaks decided (taken or skipped,
// in index order). A label (lo, hi, r) stands for the states "service start
// y >= lo, cover until min(y, hi) + r" (waiting keeps the cover; r <= L);
// per k at most kFastIlsBdCap labels (non dominated ones; overflow drops the
// worst: an under-approximation, never a wrong yes). Leg u -> w (transit t,
// visit su of u, window [open, close] of w):
//   no break: y >= max(lo + t, open), cover min(y, hi + t) + r - t;
//   breaks k..e (consecutive, at most kFastIlsBdLegMax) in the leg: for a
//   given y everything is taken as late as possible (best for the cover,
//   and the lower bounds then hold if any schedule does): latest starts
//   U_i = min(b_i, U_{i+1} - d_i), U_e = min(b_e, y - d_e); departure x =
//   min(hi, U_k - su, y - t - (d_k + .. + d_e)); s_i = min(U_i, cover);
//   cover = s_i + d_i + L after a counted break (>= the previous cover as
//   r <= L). Each quantity is min(y + al, be) (closed under min and + c),
//   lower bounds (x >= lo, s_i >= a_i) give thresholds on y.
// The end: the earliest arrival; mandatory breaks left chained after it.
constexpr int kFastIlsBdCap = 4;
constexpr int kFastIlsBdLegMax = 8;
struct FastIlsBdLab {
  int64_t lo, hi, r;
};
struct FastIlsBdLeg {
  int64_t t, su, open, close, sw;
};
struct FastIlsBdWork {
  std::vector<FastIlsBdLab> lab[2];
  std::vector<int> cnt[2];
  // [dot16] Chain tables of the breaks tb (FastIlsBdTables): for breaks
  // k..e (m = e - k < kFastIlsBdLegMax) at ((k * M + m) * M + j), j <= m:
  // ua = -(dur k + j..e), ub = the latest start of break k + j.
  const void* tb = nullptr;
  std::vector<int64_t> ua, ub;
};

// Fills the chain tables of w for br (once per breaks object in a row).
inline void FastIlsBdTables(const FastIlsBreaks& br, FastIlsBdWork* w) {
  if (w->tb == &br) return;
  constexpr int M = kFastIlsBdLegMax;
  const int J = br.xa.size();
  w->ua.assign(static_cast<size_t>(J) * M * M, 0);
  w->ub.assign(static_cast<size_t>(J) * M * M, 0);
  for (int k = 0; k < J; ++k) {
    for (int e = k; e < J && e < k + M; ++e) {
      int64_t* ua = &w->ua[(static_cast<size_t>(k) * M + (e - k)) * M];
      int64_t* ub = &w->ub[(static_cast<size_t>(k) * M + (e - k)) * M];
      int64_t ds = 0, bm = 0;
      for (int i = e; i >= k; --i) {
        ds += br.xdur[i];
        bm = i == e ? br.xb[i] : std::min(br.xb[i], bm - br.xdur[i]);
        ua[i - k] = -ds;
        ub[i - k] = bm;
      }
    }
  }
  w->tb = &br;
}

// Adds the label "y in [ylo, close], cover min(y, h) + r" to the slot.
inline void FastIlsBdAdd(int64_t ylo, int64_t h, int64_t r, int64_t close,
                         FastIlsBdLab* slot, int* cnt) {
  if (ylo > close) return;
  FastIlsBdLab l{ylo, std::min(h, close), r};
  if (ylo > h) l = {ylo, ylo, h + r - ylo};
  if (l.r < 0) return;
  int n = *cnt;
  for (int i = 0; i < n; ++i) {
    const FastIlsBdLab& o = slot[i];
    if (o.lo <= l.lo && o.r >= l.r && o.hi + o.r >= l.hi + l.r) return;
  }
  int m = 0;
  for (int i = 0; i < n; ++i) {
    const FastIlsBdLab& o = slot[i];
    if (!(l.lo <= o.lo && l.r >= o.r && l.hi + l.r >= o.hi + o.r)) {
      slot[m++] = o;
    }
  }
  if (m == kFastIlsBdCap) {
    int worst = 0;
    for (int i = 1; i < m; ++i) {
      if (slot[i].hi + slot[i].r < slot[worst].hi + slot[worst].r) worst = i;
    }
    if (slot[worst].hi + slot[worst].r >= l.hi + l.r) {
      *cnt = m;
      return;
    }
    slot[worst] = l;
  } else {
    slot[m++] = l;
  }
  *cnt = m;
}

// Breaks k..e taken in leg g from label l: false if never feasible, else
// the arrival threshold *ylo and the cover min(y + *al, *be).
// U_i = min(y + ua[i - k], ub[i - k]) (tables of FastIlsBdTables).
inline bool FastIlsBdChain(const FastIlsBreaks& br, const FastIlsBdLab& l,
                           const FastIlsBdLeg& g, int k, int e,
                           const FastIlsBdWork& w, int64_t* ylo, int64_t* al,
                           int64_t* be) {
  if (g.su > l.r) return false;
  constexpr int M = kFastIlsBdLegMax;
  const size_t at = (static_cast<size_t>(k) * M + (e - k)) * M;
  const int64_t* ua = w.ua.data() + at;
  const int64_t* ub = w.ub.data() + at;
  const int64_t ds = -ua[0];
  // Departure x = min(y + xa, xb); x >= lo.
  const int64_t xa = -ds - std::max(g.t, g.su);
  const int64_t xb = std::min(l.hi, ub[0] - g.su);
  if (xb < l.lo) return false;
  int64_t y0 = std::max(g.open, l.lo - xa);
  int64_t ca = xa + l.r, cb = xb + l.r;  // cover
  for (int i = k; i <= e; ++i) {
    const int64_t sa = std::min(ua[i - k], ca), sb = std::min(ub[i - k], cb);
    const int64_t a = br.xa[i];
    if (sb < a) return false;
    y0 = std::max(y0, a - sa);
    if (br.xel[i]) {
      ca = sa + br.xdur[i] + br.xlim;
      cb = sb + br.xdur[i] + br.xlim;
    } else if (i < e && (cb < sb + br.xdur[i] || ca < sa + br.xdur[i])) {
      return false;  // next start after this one ends, beyond the cover
    }
  }
  *ylo = y0;
  *al = ca;
  *be = cb;
  return true;
}

}  // namespace
