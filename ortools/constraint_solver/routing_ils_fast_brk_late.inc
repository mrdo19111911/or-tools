// Fragment of routing_ils.cc (textual include): [dot18] driver breaks with
// lateness costs (soft upper bounds) and / or a route duration limit (no
// RoutingModel; also used by ort_cpp/bench).
namespace {

// Cheapest schedule of a route with breaks (FastIlsBreaks semantics, no
// interbreak rule) for the time cost
//   wage x (end - start - transit) + sum_j late_j x max(0, E_j - soft_j)
// under end - start <= ub. A placement fixes k0 (breaks taken before the
// departure x) and m_j (breaks taken in leg j); for it, the earliest
// schedule from x is E_j(x) = P_j + max(x, M_j): every leg maps a service
// start s to max(s + c, D) (no break: c = transit, D = open; m breaks from
// k: c = max(transit, svc_u) + dsum(k, m), D = max(chain(k, m), open)), and
// such maps compose. Times only grow with x and every cost term is
// nondecreasing in the times, so for a fixed (placement, x) the earliest
// schedule is the cheapest, and every constraint is an upper bound on a time
// (close, break start <= b, gmax), i.e. x <= hi; M_0 = lo (= max(tstart,
// chain(0, k0))) makes "M_j + P_j <= U_j" the remaining condition. The
// duration E_end - x = P_end + max(0, M_end - x) <= ub adds x >= M_end +
// P_end - ub. The cost in x is convex piecewise linear (as TimeCostOf):
// minimal at min(M_end, q) clamped. Exact = min over the placements (a
// depth-first enumeration, pruned on infeasibility; at most kLeafCap
// leaves, then `capped` is set and the result is only an upper bound).
// Most breaks of a vehicle with lateness costs (FastIlsFinalizeBrkLate, model
// side reason 12): the placements grow as visits^breaks.
constexpr int kFastIlsBrkLateMax = 3;
struct FastIlsBrkLate {
  static constexpr int64_t kInf = FastIlsBreaks::kInf;
  static constexpr int64_t kLeafCap = int64_t{1} << 18;
  // Inputs of Best (set by the caller).
  const FastIlsBreaks* br = nullptr;
  const int* s = nullptr;
  int len = 0;
  const int64_t* tt = nullptr;  // time matrix (n columns)
  int n = 0;
  const int64_t *open = nullptr, *close = nullptr;
  const int64_t *soft = nullptr, *late = nullptr;  // may be nullptr
  int64_t tstart = 0, xmax = kInf, tend = kInf;
  int64_t wage = 0, ub = kInf;
  // Outputs.
  bool capped = false;
  int64_t best = -1;
  // Scratch.
  std::vector<int64_t> bc, bs, bl;  // late visits on the current branch
  std::vector<int64_t> c2, s2, l2;
  int64_t leaves = 0, transit = 0, lo = 0;
  bool first_only = false;

  // Min time cost (>= 0), -1 if no schedule.
  int64_t Best() {
    capped = false;
    best = -1;
    leaves = 0;
    transit = 0;
    bool any_late = false;
    int prev = 0;
    for (int k = 0; k <= len; ++k) {
      const int c = k < len ? s[k] : 0;
      transit += tt[prev * n + c];
      if (k < len && late != nullptr && late[c] > 0) any_late = true;
      prev = c;
    }
    first_only = wage == 0 && !any_late;  // feasibility only (cost 0)
    const FastIlsBreaks& b = *br;
    for (int k0 = 0; k0 <= b.nb && !Done(); ++k0) {
      lo = std::max(tstart, k0 == 0 ? tstart : b.chain[k0]);
      int64_t hi = std::min(xmax, b.smax);
      if (k0 < b.nb) hi = std::min(hi, b.b[k0] - b.svc[0]);
      if (lo > hi) continue;
      bc.clear();
      bs.clear();
      bl.clear();
      Dfs(0, k0, 0, lo, hi);
    }
    return best;
  }

 private:
  bool Done() const { return capped || (first_only && best >= 0); }
  // At path position p (0: start; node u), k breaks done, service start
  // P + max(x, M), x <= hi.
  void Dfs(int p, int k, int64_t P, int64_t M, int64_t hi) {
    if (Done()) return;
    const FastIlsBreaks& b = *br;
    const int K = b.nb + 1;
    const int u = p == 0 ? 0 : s[p - 1];
    const bool end = p == len;
    const int w = end ? 0 : s[p];
    const int64_t t = tt[u * n + w];
    const int64_t su = b.svc[u];
    const int64_t op = end ? b.emin : open[w];
    const int64_t cl = end ? tend : close[w];
    const int64_t sw = end ? 0 : b.svc[w];
    for (int m = 0; k + m <= b.nb && !Done(); ++m) {
      const int i0 = k * K + m;
      int64_t h = hi;
      int64_t c, D;
      if (m == 0) {
        c = t;
        D = op;
      } else {
        if (P + M + su > b.gmax[i0]) break;  // gmax nonincreasing in m
        h = std::min(h, b.gmax[i0] - su - P);
        c = std::max(t, su) + b.dsum[i0];
        D = std::max(b.chain[i0], op);
      }
      const int64_t P2 = P + c;
      const int64_t M2 = std::max(M, D - P2);
      if (M2 + P2 > cl) break;  // arrival nondecreasing in m
      h = std::min(h, cl - P2);
      const int k2 = k + m;
      if (k2 < b.nb) {
        if (M2 + P2 + sw > b.b[k2]) continue;
        h = std::min(h, b.b[k2] - sw - P2);
      }
      if (h < lo) continue;
      if (end) {
        Leaf(P2, M2, h);
        continue;
      }
      const bool lt = late != nullptr && late[w] > 0;
      if (lt) {
        const int64_t sig = soft[w] - P2;
        bc.push_back(std::max(sig, M2));
        bs.push_back(sig);
        bl.push_back(late[w]);
      }
      Dfs(p + 1, k2, P2, M2, h);
      if (lt) {
        bc.pop_back();
        bs.pop_back();
        bl.pop_back();
      }
    }
  }
  void Leaf(int64_t P, int64_t M, int64_t hi) {
    if (++leaves > kLeafCap) {
      capped = true;
      return;
    }
    int64_t xl = lo;
    if (ub < kInf) {
      if (P > ub) return;
      xl = std::max(xl, M + P - ub);
    }
    if (xl > hi) return;
    // Cheapest x in [xl, hi] (as DepartureCost): q = the smallest c_k < M
    // with cumulated late >= wage (sorted), x = min(M, q) clamped.
    int64_t x = xl;
    if (wage > 0) {
      c2.clear();
      l2.clear();
      int64_t total = 0;
      for (size_t i = 0; i < bc.size(); ++i) {
        if (bc[i] < M) {
          c2.push_back(bc[i]);
          l2.push_back(bl[i]);
          total += bl[i];
        }
      }
      int64_t q = M;
      if (total >= wage) {
        s2.resize(c2.size());
        for (size_t i = 0; i < c2.size(); ++i) s2[i] = static_cast<int64_t>(i);
        std::sort(s2.begin(), s2.end(),
                  [&](int64_t a, int64_t z) { return c2[a] < c2[z]; });
        int64_t acc = 0;
        for (const int64_t i : s2) {
          acc += l2[i];
          if (acc >= wage) {
            q = c2[i];
            break;
          }
        }
      }
      x = std::min(std::max(std::min(M, q), xl), hi);
    }
    int64_t cost = wage * (P - transit + std::max<int64_t>(0, M - x));
    for (size_t i = 0; i < bc.size(); ++i) {
      cost += bl[i] * (std::max(x, bc[i]) - bs[i]);
    }
    if (best < 0 || cost < best) best = cost;
  }
};

}  // namespace
