// Fragment of routing_ils.cc (textual include): [dot18b] driver breaks with a
// route duration limit and / or lateness costs (+ wage), exact dynamic
// program replacing the enumeration of FastIlsBrkLate (kept for the tests).
namespace {

// Same schedules and cost as FastIlsBrkLate (see there): a placement of the
// breaks with the departure x gives the service start P + max(x, M) at every
// position, for x in [l, h] (l: the earliest departure after the breaks
// taken before it, raised to M + P - ub with a duration limit; h: the upper
// bounds on the times so far). A label is such a piece at (position, k
// breaks done) with the lateness cost so far as a function of x,
//   f(x) = C + S x + sum_t late_t max(x, bc_t)   (l < bc_t < h),
// the other terms being folded into C and S. Label A dominates B (same
// position and k) if l_A <= l_B, h_A >= h_B, P_A <= P_B, P_A + M_A <= P_B +
// M_B and f_A <= f_B on [l_B, h_B]: every later time, bound and cost term is
// monotone in these. The labels of a position are those of the previous one
// through every leg (m breaks in it), the dominated ones dropped: exact.
// With wage 0 and no duration limit the earliest departure l is optimal: h =
// l. Without costs l stays the window start and a duration limit is the
// bound M + P - ub <= h (the time before M is waited). Every label keeps the
// rest feasible (lat_). kLabCap labels: `capped`, -1 (never a wrong yes).
struct FastIlsBrkDp {
  static constexpr int64_t kInf = FastIlsBreaks::kInf;
  static constexpr int kLabCap = 1 << 14;
  struct Lab {
    int64_t l, h, P, M, C, S;
    int t0, nt;  // terms [t0, t0 + nt) of the pool
  };
  struct Term { int64_t bc, late; };
  const FastIlsBreaks* br = nullptr;  // inputs (as FastIlsBrkLate)
  const int* s = nullptr;
  int len = 0;
  const int64_t* tt = nullptr;
  int n = 0;
  const int64_t *open = nullptr, *close = nullptr;
  const int64_t *soft = nullptr, *late = nullptr;  // may be nullptr
  int64_t tstart = 0, xmax = kInf, tend = kInf;
  int64_t wage = 0, ub = kInf;
  bool capped = false;  // outputs
  int64_t best = -1;

  // Min time cost (>= 0), -1 if no schedule (or capped).
  int64_t Run() {
    Setup();
    // The earliest end e (and the k reachable at each position), the latest
    // service starts lat_[p * K + k] at position p (0: departure) with k
    // breaks done for the rest to fit, the latest departure xl. No cost: x2
    // (the latest departure ending by e) fits if e - x2 <= ub; >= e - xl.
    const int64_t e = EarliestEnd();
    if (e >= kInf) return -1;
    const int64_t t0 = std::max(tstart, rg_[1] > 0 ? br->chain[rg_[1]] : 0);
    if (!costs_ && t0 <= xmax && e - tstart <= ub) return best = 0;
    if (!costs_ && ub < kInf) {
      const int64_t x2 = Latest(e, &lat2_);
      if (x2 > -kInf && e - x2 <= ub) return best = 0;
    }
    const int64_t xl = Latest(tend, &lat_);
    if (xl <= -kInf || (!costs_ && e - xl > ub)) return -1;
    return Pass();
  }

 private:
  int64_t Pass() {
    const FastIlsBreaks& b = *br;
    const int K = b.nb + 1;
    for (int k = 0; k < K; ++k) cur_[k].clear();
    pool_.clear();
    for (int k0 = 0; k0 <= b.nb; ++k0) {
      const int64_t lo = std::max(tstart, k0 == 0 ? tstart : b.chain[k0]);
      int64_t hi = std::min(xmax, b.smax);
      if (k0 < b.nb) hi = std::min(hi, b.b[k0] - b.svc[0]);
      if (fixed_) hi = std::min(hi, lo);
      if (lo > hi) continue;
      cur_[k0].push_back(Lab{lo, hi, 0, lo, 0, 0, 0, 0});
    }
    int u = 0;
    for (int p = 1; p <= len + 1 && !capped; ++p) {
      const int w = p <= len ? s[p - 1] : 0;
      if (!Leg(u, w, p)) break;
      u = w;
    }
    if (capped) best = -1;
    return best;
  }
  // Fills lat (see Run) with the end by te (FastIlsBreaks::LegBack on the
  // reachable k); returns the latest departure (-kInf: none).
  int64_t Latest(int64_t te, std::vector<int64_t>* lat) const {
    const FastIlsBreaks& b = *br;
    const int K = b.nb + 1;
    lat->resize(static_cast<size_t>(len + 2) * K);
    int64_t* l = lat->data();
    b.End(te, l + (len + 1) * K);
    for (int p = len; p >= 0; --p) {
      const int u = p > 0 ? s[p - 1] : 0, w = p < len ? s[p] : 0;
      b.LegBack(l + (p + 1) * K, b.svc[u], tt[u * n + w],
                p > 0 ? open[u] : tstart,
                p > 0 ? close[u] : std::min(xmax, b.smax), rg_[2 * p],
                rg_[2 * p + 1], l + p * K);
    }
    int64_t x = -kInf;
    for (int k = 0; k < K; ++k) {
      if (k == 0 || b.chain[k] <= l[k]) x = std::max(x, l[k]);
    }
    return x;
  }
  // Earliest end (FastIlsBreaks::Start / Leg), kInf if none; rg_: the
  // range of k at each position.
  int64_t EarliestEnd() {
    const FastIlsBreaks& b = *br;
    ea_.resize(b.nb + 1);
    eb_.resize(b.nb + 1);
    rg_.resize(2 * len + 4);
    int64_t *e = ea_.data(), *f = eb_.data();
    if (!b.Start(tstart, e, &rg_[0], &rg_[1])) return kInf;
    for (int p = 0, u = 0; p <= len; ++p) {
      const bool end = p == len;
      const int w = end ? 0 : s[p];
      if (!b.Leg(e, rg_[2 * p], rg_[2 * p + 1], b.svc[u], tt[u * n + w],
                 end ? b.emin : open[w], end ? tend : close[w],
                 end ? 0 : b.svc[w], f, &rg_[2 * p + 2], &rg_[2 * p + 3])) {
        return kInf;
      }
      std::swap(e, f);
      u = w;
    }
    return *std::min_element(e + rg_[2 * len + 2], e + rg_[2 * len + 3] + 1);
  }
  void Setup() {
    capped = false;
    best = -1;
    costs_ = wage > 0 || late != nullptr;
    fixed_ = wage == 0 && ub >= kInf;
    cur_.resize(std::max<size_t>(cur_.size(), br->nb + 1));
    nxt_.resize(cur_.size());
    transit_ = 0;
    for (int k = 0, prev = 0; wage > 0 && k <= len; ++k) {
      const int c = k < len ? s[k] : 0;
      transit_ += tt[prev * n + c];
      prev = c;
    }
  }
  // Leg u -> w (position p, end: back to the depot) from cur_ into cur_ (via
  // nxt_); at the end, the leaves update best. False if nothing is left.
  bool Leg(int u, int w, int p) {
    const FastIlsBreaks& b = *br;
    const int K = b.nb + 1;
    const bool end = p > len;
    for (int k = 0; k < K; ++k) nxt_[k].clear();
    const int64_t t = tt[u * n + w];
    const int64_t su = b.svc[u];
    const int64_t op = end ? b.emin : open[w];
    const int64_t cl = end ? tend : close[w];
    const int64_t sw = end ? 0 : b.svc[w];
    const bool lt = costs_ && !end && late != nullptr && late[w] > 0;
    bool any = false;
    int count = 0;
    for (int k = 0; k < K; ++k) {
      for (const Lab& a : cur_[k]) {
        for (int m = 0; k + m <= b.nb; ++m) {
          const int i0 = k * K + m;
          int64_t h = a.h, c, D;
          if (m == 0) {
            c = t;
            D = op;
          } else {
            if (a.P + a.M + su > b.gmax[i0]) break;  // nonincreasing in m
            h = std::min(h, b.gmax[i0] - su - a.P);
            c = std::max(t, su) + b.dsum[i0];
            D = std::max(b.chain[i0], op);
          }
          const int64_t P2 = a.P + c;
          const int64_t M2 = std::max(a.M, D - P2);
          if (M2 + P2 > cl) break;  // arrival nondecreasing in m
          h = std::min(h, cl - P2);
          const int k2 = k + m;
          if (k2 < b.nb) {
            if (M2 + P2 + sw > b.b[k2]) continue;
            h = std::min(h, b.b[k2] - sw - P2);
          }
          if (!end) {  // the rest must fit
            const int64_t lt2 = lat_[p * K + k2];
            if (M2 + P2 > lt2) continue;
            h = std::min(h, lt2 - P2);
          }
          int64_t l = a.l;
          if (ub < kInf) {  // no cost: keep l (the window, see Dominates)
            if (P2 > ub || M2 + P2 - ub > h) continue;
            if (costs_) l = std::max(l, M2 + P2 - ub);
          }
          if (h < l) continue;
          if (end) {
            Leaf(a, l, h, P2, M2);
            any = true;
            continue;
          }
          Lab z{l, h, P2, M2, a.C, a.S, static_cast<int>(pool_.size()), 0};
          if (costs_) {
            for (int j = a.t0; j < a.t0 + a.nt; ++j) AddTerm(&z, pool_[j]);
            if (lt) {
              const int64_t sig = soft[w] - P2;
              z.C -= late[w] * sig;
              AddTerm(&z, Term{std::max(sig, M2), late[w]});
            }
          }
          if (Insert(&nxt_[k2], z)) any = true;
          if (++count > kLabCap) {
            capped = true;
            return false;
          }
        }
      }
    }
    if (!end) std::swap(cur_, nxt_);
    return any;
  }
  void AddTerm(Lab* z, const Term& x) {
    if (x.bc <= z->l) {
      z->S += x.late;
    } else if (x.bc >= z->h) {
      z->C += x.late * x.bc;
    } else {
      pool_.push_back(x);
      ++z->nt;
    }
  }
  int64_t F(const Lab& a, int64_t x) const {
    int64_t v = a.C + a.S * x;
    for (int j = a.t0; j < a.t0 + a.nt; ++j) {
      v += pool_[j].late * std::max(x, pool_[j].bc);
    }
    return v;
  }
  bool Dominates(const Lab& a, const Lab& z) const {
    if (fixed_) {  // fixed departure: the arrival and the cost only matter
      return a.P + std::max(a.l, a.M) <= z.P + std::max(z.l, z.M) &&
             a.C + a.S * a.l <= z.C + z.S * z.l;  // nt = 0 (l = h)
    }
    // No cost: l <= M and every bound on h is >= M, so l never matters.
    if ((costs_ && a.l > z.l) || a.h < z.h || a.P > z.P ||
        a.P + a.M > z.P + z.M) {
      return false;
    }
    if (!costs_ || (a.nt == 0 && z.nt == 0 && a.S == z.S && a.C <= z.C)) {
      return true;
    }
    if (F(a, z.l) > F(z, z.l)) return false;
    const bool inf = z.h >= kInf / 2;
    if (!inf && F(a, z.h) > F(z, z.h)) return false;
    for (const Lab* y : {&a, &z}) {
      for (int j = y->t0; j < y->t0 + y->nt; ++j) {
        const int64_t x = pool_[j].bc;
        if (x > z.l && x < z.h && F(a, x) > F(z, x)) return false;
      }
    }
    if (inf) {  // slopes beyond every breakpoint
      int64_t sa = a.S, sz = z.S;
      for (int j = a.t0; j < a.t0 + a.nt; ++j) sa += pool_[j].late;
      for (int j = z.t0; j < z.t0 + z.nt; ++j) sz += pool_[j].late;
      if (sa > sz) return false;
    }
    return true;
  }
  // Adds z to the bucket unless dominated; drops the labels it dominates.
  bool Insert(std::vector<Lab>* q, const Lab& z) {
    for (const Lab& a : *q) if (Dominates(a, z)) return false;
    size_t m = 0;
    for (size_t j = 0; j < q->size(); ++j) {
      if (!Dominates(z, (*q)[j])) (*q)[m++] = (*q)[j];
    }
    q->resize(m);
    q->push_back(z);
    return true;
  }
  // End label (from a): the cheapest x in [l, h] of
  //   wage (P - transit + max(0, M - x)) + f(x)   (convex piecewise linear).
  void Leaf(const Lab& a, int64_t l, int64_t h, int64_t P, int64_t M) {
    if (!costs_) best = 0;
    if (!costs_) return;
    int64_t mn = -1;
    auto eval = [&](int64_t x) {
      if (x < l || x > h) return;
      const int64_t v = wage * std::max<int64_t>(0, M - x) + F(a, x);
      if (mn < 0 || v < mn) mn = v;
    };
    eval(l);
    if (h < kInf / 2) eval(h);
    eval(M);
    for (int j = a.t0; j < a.t0 + a.nt; ++j) eval(pool_[j].bc);
    const int64_t cost = wage * (P - transit_) + mn;
    if (best < 0 || cost < best) best = cost;
  }
  bool costs_ = false, fixed_ = false;
  int64_t transit_ = 0;
  std::vector<std::vector<Lab>> cur_, nxt_;
  std::vector<Term> pool_;
  std::vector<int64_t> lat_, lat2_, ea_, eb_;
  std::vector<int> rg_;
};

}  // namespace
