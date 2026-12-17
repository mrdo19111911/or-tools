// Fragment of routing_ils.cc (textual include): [dot12] driver breaks with a
// span cost (no RoutingModel; also used by ort_cpp/bench).
namespace {

// [dot12] Shortest route duration (end cumul - start cumul) over every
// departure x (start cumul) and break schedule (FastIlsBreaks semantics). It
// is the time the span cost pays for: OR-Tools sets the cumuls of a route
// with breaks by an exact scheduling MIP (routing_lp_scheduling.cc) and the
// span cost is coefficient x (end - start), the breaks inside the route
// (slack of their leg) included, those before the start / after the end not.
// For a fixed x, FastIlsBreaks::Leg gives the earliest service start E_k(x)
// at each position with k breaks done. As a function of x, E_k is
// nondecreasing, piecewise linear with slopes 0 / 1 and upward jumps, on a
// prefix of the departure range (all its operations are: + constant, max
// with a constant, "keep x while the value is <= c", pointwise min), so the
// same dynamic program runs on such functions (one run per number k0 of
// breaks taken before the departure: its range is [max(tstart, chain(0,
// k0)), min(smax, b[k0] - svc[0])]). The duration E(x) - x is constant on a
// slope-1 piece and decreasing on a slope-0 one: its minimum is at the left
// end of a slope-1 piece or the right end of a slope-0 one.
struct FastIlsBrkSpan {
  struct Pc {  // y = y0 + s (x - x0) on the integers x of [x0, x1]
    int64_t x0, x1, y0;
    int s;
  };
  using Fn = std::vector<Pc>;
  std::vector<Fn> cur, nxt;
  Fn tmp, mrg;

  // Appends a piece, merged with the last one when it continues it.
  static void Push(Fn* o, int64_t x0, int64_t x1, int64_t y0, int s) {
    if (x0 > x1) return;
    if (!o->empty()) {
      Pc& b = o->back();
      if (b.s == s && b.x1 + 1 == x0 && b.y0 + s * (x0 - b.x0) == y0) {
        b.x1 = x1;
        return;
      }
    }
    o->push_back({x0, x1, y0, s});
  }
  // out = {x : f(x) <= pre} -> max(f(x) + add, low), kept while <= cap.
  static void Option(const Fn& f, int64_t pre, int64_t add, int64_t low,
                     int64_t cap, Fn* out) {
    out->clear();
    if (low > cap) return;
    for (const Pc& q : f) {
      int64_t x0 = q.x0, x1 = q.x1, y0 = q.y0;
      bool last = false;
      if (y0 > pre) return;
      if (q.s == 1 && y0 + (x1 - x0) > pre) {
        x1 = x0 + (pre - y0);
        last = true;
      }
      y0 += add;
      if (q.s == 0) {
        y0 = std::max(y0, low);
        if (y0 > cap) return;
        Push(out, x0, x1, y0, 0);
      } else {
        if (y0 < low) {  // flat at low up to xs (value low at xs)
          const int64_t xs = x0 + (low - y0);
          if (xs >= x1) {
            Push(out, x0, x1, low, 0);
            if (last) return;
            continue;
          }
          Push(out, x0, xs, low, 0);
          x0 = xs + 1;
          y0 = low + 1;
        }
        if (y0 > cap) return;
        if (y0 + (x1 - x0) > cap) {
          Push(out, x0, x0 + (cap - y0), y0, 1);
          return;
        }
        Push(out, x0, x1, y0, 1);
      }
      if (last) return;
    }
  }
  // *g = min(*g, f) (domains: prefixes of the same range).
  void MinInto(Fn* g, const Fn& f) {
    if (f.empty()) return;
    if (g->empty()) {
      *g = f;
      return;
    }
    const Fn& a = *g;
    mrg.clear();
    size_t i = 0, j = 0;
    int64_t x = a[0].x0;
    auto at = [](const Pc& q, int64_t x) { return q.y0 + q.s * (x - q.x0); };
    while (i < a.size() && j < f.size()) {
      const Pc& A = a[i];
      const Pc& B = f[j];
      const int64_t r = std::min(A.x1, B.x1);
      const int64_t ya = at(A, x), yb = at(B, x);
      if (A.s == B.s) {
        Push(&mrg, x, r, std::min(ya, yb), A.s);
      } else {
        const int64_t c0 = A.s == 0 ? ya : yb;  // flat one
        const int64_t g0 = A.s == 0 ? yb : ya;  // slope-1 one
        if (g0 >= c0) {
          Push(&mrg, x, r, c0, 0);
        } else {
          const int64_t xs = x + (c0 - g0);
          if (xs >= r) {
            Push(&mrg, x, r, g0, 1);
          } else {
            Push(&mrg, x, xs, g0, 1);
            Push(&mrg, xs + 1, r, c0, 0);
          }
        }
      }
      x = r + 1;
      if (A.x1 == r) ++i;
      if (B.x1 == r) ++j;
    }
    // The longer function goes on alone (its current piece from x on).
    const Fn& rest = i < a.size() ? a : f;
    for (size_t k = i < a.size() ? i : j; k < rest.size(); ++k) {
      x = std::max(x, rest[k].x0);
      Push(&mrg, x, rest[k].x1, at(rest[k], x), rest[k].s);
    }
    g->swap(mrg);
  }
  // Shortest duration of the visits s[0..len) (local nodes; time matrix tt
  // of n columns, windows open / close, vehicle range [tstart, tend]) with
  // the breaks br; -1 if no schedule.
  int64_t MinSpan(const FastIlsBreaks& br, int64_t tstart, const int* s,
                  int len, const int64_t* tt, int n, const int64_t* open,
                  const int64_t* close, int64_t tend) {
    const int nb = br.nb;
    const int K = nb + 1;
    cur.resize(K);
    nxt.resize(K);
    int64_t best = -1;
    for (int k0 = 0; k0 <= nb; ++k0) {
      const int64_t x0 = std::max(tstart, k0 == 0 ? tstart : br.chain[k0]);
      int64_t x1 = br.smax;
      if (k0 < nb) x1 = std::min(x1, br.b[k0] - br.svc[0]);
      if (x0 > x1) continue;
      for (Fn& f : cur) f.clear();
      cur[k0].push_back({x0, x1, x0, 1});
      int prev = 0;
      bool alive = true;
      for (int j = 0; j <= len && alive; ++j) {
        const bool end = j == len;
        const int c = end ? 0 : s[j];
        const int64_t op = end ? br.emin : open[c];
        const int64_t cl = end ? tend : close[c];
        const int64_t sw = end ? 0 : br.svc[c];
        const int64_t t = tt[prev * n + c];
        const int64_t su = br.svc[prev];
        for (Fn& f : nxt) f.clear();
        alive = false;
        for (int k = 0; k <= nb; ++k) {
          if (cur[k].empty()) continue;
          for (int m = 0; k + m <= nb; ++m) {
            const int i0 = k * K + m;
            const int k2 = k + m;
            const int64_t cap = k2 < nb ? std::min(cl, br.b[k2] - sw) : cl;
            if (m == 0) {
              Option(cur[k], FastIlsBreaks::kInf, t, op, cap, &tmp);
            } else {
              // As in Leg: no more breaks in the leg once the smallest value
              // misses gmax or the window (both monotone in m).
              const int64_t y = cur[k][0].y0;
              const int64_t add = std::max(t, su) + br.dsum[i0];
              const int64_t low = std::max(br.chain[i0], op);
              if (y > br.gmax[i0] - su || std::max(y + add, low) > cl) break;
              Option(cur[k], br.gmax[i0] - su, add, low, cap, &tmp);
            }
            if (!tmp.empty()) {
              MinInto(&nxt[k2], tmp);
              alive = true;
            }
          }
        }
        cur.swap(nxt);
        prev = c;
      }
      if (!alive) continue;
      for (const Fn& f : cur) {
        for (const Pc& q : f) {
          const int64_t d = q.s == 0 ? q.y0 - q.x1 : q.y0 - q.x0;
          if (best < 0 || d < best) best = d;
        }
      }
    }
    return best;
  }
};

}  // namespace
