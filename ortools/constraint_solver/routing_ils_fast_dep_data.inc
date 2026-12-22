// Fragment of routing_ils.cc (textual include), [d23d]: data of the
// dimension-dependent transits of the time dimension (time depends on the
// load of a capacity dimension, see routing_ils_fast_dep_model.inc).
// Included before routing_ils_fast_data.inc (FastIlsData::dep). No model
// dependency (RangeIntToIntFunction only).
//
// Fast-path schedule of a route on vehicle w (local nodes, 0 = depot):
// loads L_0 = 0 at the start, L_1 = sd[w] (start demand) at the first visit,
// L_{k+1} = L_k + demand(s_k); t_{k+1} = max(open, t_k + tt(a, b) + G(a, b,
// L_k)) with tt the time matrix of the class, which already holds the lower
// bound m_ab of f_ab on the reachable loads, and G = f - m >= 0. The start
// arcs are read at load 0: their f is folded whole into tt (no function).
namespace {

struct FastIlsDepArc {
  const RangeIntToIntFunction* f = nullptr;  // nullptr: G == 0
  int64_t m = 0;                             // folded into tt
  int64_t M = 0;  // largest extra time (f - m) on the reachable loads
  int32_t off = 0;  // pieces in FastIlsDepData::pts (np > 0), else f
  int32_t np = 0;
  bool up = false;  // pieces non-decreasing: range bounds at the ends
};

// Few-piece functions are read from a shared table instead of the virtual
// calls: pts holds (first load, extra time) pairs, sorted by load, covering
// [lo, lmax] (lo = first load of the arc's class); loads below lo use f.
constexpr int kFastIlsDepMaxPieces = 8;

struct FastIlsDepData {
  bool on = false;
  int n = 0;                       // m + 1 local nodes
  int nd = 0;                      // FastIlsData::num_dims
  int k = -1;                      // base dimension in FastIlsData::capacity
  int64_t lmax = 0;                // loads are read on [0, lmax]
  std::vector<int64_t> sd;         // per vehicle: start demand of the base
  std::vector<FastIlsDepArc> arc;  // (time_class * n + a) * n + b
  std::vector<int64_t> pts;        // pieces, see above

  // [fix4] Compact form (Compact()): when every piece table starts at load 0
  // and all their breakpoints together are at most kCsW - 1 loads bx, arc id
  // keeps its extra time per step in cv[cs0 + id * kCsW + step] (int32) and
  // M in the last slot: one aligned 32-byte record, no pts / virtual call.
  static constexpr int kCsW = 8;
  bool cs = false;
  int ns = 0;
  int64_t bx[kCsW] = {};
  std::vector<int32_t> cv;
  size_t cs0 = 0;

  size_t Id(int tc, int a, int b) const {
    return (static_cast<size_t>(tc) * n + a) * n + b;
  }
  int64_t Clamp(int64_t x) const {
    return x < 0 ? 0 : (x > lmax ? lmax : x);
  }
  // Step of load x (bx[0] = 0; below 0 / past lmax: the end steps), counted
  // without data-dependent branches.
  int Step(int64_t x) const {
    int i = 0;
    for (int j = 1; j < ns; ++j) i += bx[j] <= x;
    return i;
  }
  const int32_t* Rec(size_t id) const { return cv.data() + cs0 + id * kCsW; }
  // Largest extra time of arc id.
  int64_t Mx(size_t id) const { return cs ? Rec(id)[kCsW - 1] : arc[id].M; }
  // Extra time of arc id at load x (on top of the matrix).
  int64_t G(size_t id, int64_t x) const {
    if (cs) return Rec(id)[Step(x)];
    const FastIlsDepArc& g = arc[id];
    if (g.f == nullptr) return 0;
    const int64_t y = Clamp(x);
    const int64_t* p = pts.data() + g.off;
    if (g.np == 0 || y < p[0]) return g.f->Query(y) - g.m;
    int i = g.np - 1;
    while (p[2 * i] > y) --i;
    return p[2 * i + 1];
  }
  // Largest / smallest extra time at a load in [x, x + dx].
  int64_t GHi(size_t id, int64_t x, int64_t dx) const {
    return GRange(id, x, dx, true);
  }
  int64_t GLo(size_t id, int64_t x, int64_t dx) const {
    return GRange(id, x, dx, false);
  }
  int64_t GRange(size_t id, int64_t x, int64_t dx, bool hi) const {
    if (cs) {
      const int32_t* v = Rec(id);
      const int64_t l0 = Clamp(x);
      const int i0 = Step(l0), j0 = Step(l0 + dx);
      int64_t r = v[i0];
      for (int i = 0; i < ns; ++i) {
        const int64_t y = v[i];
        const bool in = i > i0 && i <= j0;
        r = in ? (hi ? std::max(r, y) : std::min(r, y)) : r;
      }
      return r;
    }
    const FastIlsDepArc& g = arc[id];
    if (g.f == nullptr) return 0;
    const int64_t lo = Clamp(x), up = Clamp(lo + dx);
    const int64_t* p = pts.data() + g.off;
    if (g.up && lo >= p[0]) return G(id, hi ? up : lo);
    if (g.np == 0 || lo < p[0]) {
      return (hi ? g.f->RangeMax(lo, up + 1) : g.f->RangeMin(lo, up + 1)) - g.m;
    }
    int i = g.np - 1;
    while (p[2 * i] > lo) --i;
    int64_t r = p[2 * i + 1];
    for (++i; i < g.np && p[2 * i] <= up; ++i) {
      r = hi ? std::max(r, p[2 * i + 1]) : std::min(r, p[2 * i + 1]);
    }
    return r;
  }
  // Pieces of arc id (f, m set) on [lo, lmax], appended to pts; none (np = 0)
  // past kFastIlsDepMaxPieces.
  void Pieces(size_t id, int64_t lo) {
    FastIlsDepArc& g = arc[id];
    const size_t start = pts.size();
    int64_t x = lo;
    int np = 0;
    while (x <= lmax) {
      if (np == kFastIlsDepMaxPieces) {
        pts.resize(start);
        return;
      }
      const int64_t v = g.f->Query(x);
      pts.push_back(x);
      pts.push_back(v - g.m);
      ++np;
      x = std::min(g.f->RangeFirstInsideInterval(
                       x + 1, lmax + 1, std::numeric_limits<int64_t>::min(), v),
                   g.f->RangeFirstInsideInterval(
                       x + 1, lmax + 1, v + 1, std::numeric_limits<int64_t>::max()));
    }
    g.off = static_cast<int32_t>(start);
    g.np = np;
    g.up = true;
    for (int i = 1; i < np; ++i) g.up &= pts[start + 2 * i + 1] >= pts[start + 2 * i - 1];
  }
  // [fix4] Builds the compact form when it applies (see cs); else cs stays
  // false. bx = union of the breakpoints: each step lies inside one piece of
  // every arc.
  void Compact() {
    cs = false;
    constexpr int64_t kI32 = std::numeric_limits<int32_t>::max();
    std::vector<int64_t> u;
    for (const FastIlsDepArc& g : arc) {
      if (g.f == nullptr) continue;
      if (g.np == 0 || pts[g.off] != 0 || g.M > kI32) return;
      for (int j = 0; j < g.np; ++j) u.push_back(pts[g.off + 2 * j]);
      if (u.size() > 4096) {
        std::sort(u.begin(), u.end());
        u.erase(std::unique(u.begin(), u.end()), u.end());
        if (u.size() >= kCsW) return;
      }
    }
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    if (u.empty() || u.size() >= kCsW) return;
    ns = u.size();
    for (int i = 0; i < ns; ++i) bx[i] = u[i];
    cv.assign(arc.size() * kCsW + 16, 0);
    cs0 = (64 - reinterpret_cast<uintptr_t>(cv.data()) % 64) % 64 / 4;
    for (size_t id = 0; id < arc.size(); ++id) {
      const FastIlsDepArc& g = arc[id];
      if (g.f == nullptr) continue;
      int32_t* r = cv.data() + cs0 + id * kCsW;
      const int64_t* p = pts.data() + g.off;
      for (int i = 0, j = 0; i < ns; ++i) {
        while (j + 1 < g.np && p[2 * (j + 1)] <= bx[i]) ++j;
        if (p[2 * j + 1] > kI32 || p[2 * j + 1] < -kI32) {
          cv.clear();
          return;
        }
        r[i] = static_cast<int32_t>(p[2 * j + 1]);
      }
      r[kCsW - 1] = static_cast<int32_t>(g.M);
    }
    cs = true;
  }
};

// Mock function for the self-test: f(x) = b * step(x) / 1000 with a step
// table (or any shape through `up`): the same kind as the benchmark's.
class FastIlsDepMockFn : public RangeIntToIntFunction {
 public:
  FastIlsDepMockFn(int64_t b, bool up) : b_(b), up_(up) {}
  int64_t Query(int64_t x) const override {
    const int64_t m = up_ ? (x < 10 ? 1000 : x < 20 ? 1200 : 1500)
                          : (x % 7 == 0 ? 1300 : 1000);
    return b_ * (m - 1000) / 1000;
  }
  int64_t RangeMin(int64_t from, int64_t to) const override {
    int64_t r = Query(from);
    for (int64_t x = from + 1; x < to; ++x) r = std::min(r, Query(x));
    return r;
  }
  int64_t RangeMax(int64_t from, int64_t to) const override {
    int64_t r = Query(from);
    for (int64_t x = from + 1; x < to; ++x) r = std::max(r, Query(x));
    return r;
  }
  int64_t RangeFirstInsideInterval(int64_t from, int64_t to, int64_t lo,
                                   int64_t hi) const override {
    for (int64_t x = from; x < to; ++x) {
      if (lo <= Query(x) && Query(x) < hi) return x;
    }
    return to;
  }
  int64_t RangeLastInsideInterval(int64_t from, int64_t to, int64_t lo,
                                  int64_t hi) const override {
    for (int64_t x = to - 1; x >= from; --x) {
      if (lo <= Query(x) && Query(x) < hi) return x;
    }
    return from - 1;
  }

 private:
  int64_t b_;
  bool up_;
};

// Self-test of G / GHi / GLo on mock data (ORT_ILS_DEP_SELFTEST=1):
// returns the number of mismatches against a brute force.
int FastIlsDepSelfTest() {
  FastIlsDepMockFn up(500, true), wavy(300, false), low(4, true);
  FastIlsDepData d;
  d.n = 2;
  d.lmax = 30;
  d.arc.resize(4);
  d.arc[1] = {&up, 0, up.RangeMax(0, d.lmax + 1)};
  d.arc[2] = {&wavy, 0, wavy.RangeMax(0, d.lmax + 1)};
  d.arc[3] = d.arc[1];
  int bad = 0;
  d.Pieces(1, 0);  // 3 pieces: table
  d.Pieces(2, 0);  // > kFastIlsDepMaxPieces: virtual calls
  d.Pieces(3, 5);  // from load 5 (5, 10, 20), virtual calls below
  bad += (d.arc[1].np != 3) + (d.arc[2].np != 0) + (d.arc[3].np != 3);
  // Brute force of G / GLo / GHi / M on every arc of data e.
  const auto check = [&](const FastIlsDepData& e) {
    const auto f = [&](size_t id, int64_t y) {
      return e.arc[id].f == nullptr ? 0 : e.arc[id].f->Query(e.Clamp(y));
    };
    for (size_t id = 0; id < e.arc.size(); ++id) {
      for (int64_t x = -2; x <= 33; ++x) {
        for (int64_t dx = 0; dx <= 12; ++dx) {
          int64_t lo = f(id, x), hi = lo;
          bad += lo != e.G(id, x);
          for (int64_t y = std::max<int64_t>(x, 0); y <= std::max<int64_t>(x, 0) + dx; ++y) {
            lo = std::min(lo, f(id, y));
            hi = std::max(hi, f(id, y));
          }
          bad += (lo != e.GLo(id, x, dx)) + (hi != e.GHi(id, x, dx));
          bad += hi > e.Mx(id);  // M bounds every extra time
        }
      }
    }
  };
  check(d);
  bad += d.G(1, 15) != 100;   // 500 * 200 / 1000
  bad += d.G(1, 99) != 250;   // clamped to lmax
  bad += d.G(0, 5) != 0;      // no function
  d.Compact();
  bad += d.cs;  // a table past kFastIlsDepMaxPieces: no compact form
  // [fix4] Compact form: breakpoints {0, 10, 20} and {0, 20} -> 3 steps.
  FastIlsDepData c;
  c.n = 2;
  c.lmax = 30;
  c.arc.resize(4);
  c.arc[1] = {&up, 0, up.RangeMax(0, c.lmax + 1)};
  c.arc[2] = {&low, 0, low.RangeMax(0, c.lmax + 1)};
  c.Pieces(1, 0);
  c.Pieces(2, 0);
  c.Compact();
  bad += !c.cs + (c.ns != 3) + (c.arc[2].np != 2);
  check(c);
  return bad;
}

}  // namespace
