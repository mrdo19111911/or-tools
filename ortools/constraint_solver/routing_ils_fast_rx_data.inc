// Fragment of routing_ils.cc (textual include): [d25g] data of the exact
// routes path (rx), indexed by the variable indices of the model: visits and
// starts < size, then the ends.
namespace {

constexpr int kFastIlsRxMaxIndices = 1000;                  // size + vehicles
constexpr int64_t kFastIlsRxMaxCells = int64_t{1} << 26;    // of all matrices
constexpr int64_t kFastIlsRxMaxValue = int64_t{1} << 44;    // times, transits
constexpr double kFastIlsRxMaxTotal = 1e18;                 // bound of the whole cost
constexpr int64_t kFastIlsRxMaxCost = int64_t{1} << 40;     // cost coefficients
// Penalty of the mandatory visits while the first routes are built.
constexpr int64_t kFastIlsRxMust = int64_t{1} << 46;

// One dimension, or two whose slacks are linked (twin).
struct FastIlsRxDim {
  int dim = -1;                       // in model.GetDimensions()
  std::vector<int64_t> lo, hi;        // cumul domains
  std::vector<int64_t> s0, s1;        // slack domains (indices < size)
  std::vector<int64_t> cap;           // per vehicle
  std::vector<int> cls;               // per vehicle: matrix
  std::vector<std::vector<int64_t>> mat;  // n x n
  int64_t Transit(int n, int v, int a, int b) const {
    return mat[cls[v]][static_cast<size_t>(a) * n + b];
  }
};

struct FastIlsRxChain {
  FastIlsRxDim t, y;              // y.dim < 0: no twin
  std::vector<char> linked;       // per index (twin)
  int64_t gspan = 0;              // coef x (max end - min start), 2+ vehicles
  std::vector<int64_t> wage;      // per vehicle: coef of end - start
  std::vector<int64_t> per_transit;  // per vehicle: coef of the route transits
  std::vector<int64_t> span_ub;   // per vehicle
  bool clock = false;             // y is the departure time
  std::vector<int> brk_of;        // per vehicle: class in brk, -1 none
  std::vector<FastIlsBreaks> brk;
  bool Costs() const { return gspan != 0 || !wage.empty(); }
  bool Plain() const { return !clock && y.dim < 0 && brk.empty(); }
};

// Window [lo, hi] on the cumul of `node`; chain < 0: never holds.
struct FastIlsRxRule {
  int chain = -1;
  bool second = false;  // on the twin
  int node = -1;
  int64_t lo = 0, hi = -1;
};

struct FastIlsRx {
  int size = 0, nv = 0, n = 0;     // n = size + nv
  std::vector<int> start, end;     // per vehicle
  std::vector<int> visits;         // indices that can be served
  std::vector<int64_t> penalty;    // per index, -1: mandatory
  std::vector<int64_t> fixed;      // per vehicle
  std::vector<int> cost_cls;
  std::vector<std::vector<int64_t>> cost;  // per cost class, n x n
  std::vector<char> allowed;       // nv x n
  std::vector<char> ban;           // n x n arcs, empty: none
  int max_active = 0;
  int64_t offset = 0;              // penalties of the forced-inactive indices
  std::vector<FastIlsRxChain> chains;
  // User constraints. rule_of[a * n + b]: rules in force when Next(a) == b
  // (b == a: a is left out), -1 none. tops: the others, evaluated when all
  // routes are known.
  std::shared_ptr<const FastIlsUcModel> uc;
  std::vector<int> rule_of;
  std::vector<std::vector<FastIlsRxRule>> rules;
  std::vector<int> tops;
  std::vector<std::pair<int, bool>> dim_chain;  // per model dimension
  bool Ruled() const { return !rules.empty() || !tops.empty(); }
  int64_t Cost(int v, int a, int b) const {
    return cost[cost_cls[v]][static_cast<size_t>(a) * n + b];
  }
};

// c x + b, x the cumul of a user constraint.
struct FastIlsRxLin {
  int64_t c = 0, b = 0;
};

// Value of node id, value(node) giving that of Next / Vehicle / Active / Used.
template <class F>
FastIlsRxLin FastIlsRxEvalNode(const std::vector<FastIlsUcNode>& nodes, int id,
                               const F& value) {
  const FastIlsUcNode& x = nodes[id];
  switch (x.op) {
    case kUcConst: return {0, x.k};
    case kUcCum: return {1, 0};
    case kUcLin: {
      FastIlsRxLin r{0, x.k};
      for (size_t i = 0; i < x.kid.size(); ++i) {
        const FastIlsRxLin y = FastIlsRxEvalNode(nodes, x.kid[i], value);
        r.c = CapAdd(r.c, CapProd(x.coef[i], y.c));
        r.b = CapAdd(r.b, CapProd(x.coef[i], y.b));
      }
      return r;
    }
    case kUcMul: {
      FastIlsRxLin p = FastIlsRxEvalNode(nodes, x.kid[0], value);
      if (p.c == 0 && p.b == 0) return p;
      FastIlsRxLin q = FastIlsRxEvalNode(nodes, x.kid[1], value);
      if (p.c != 0) std::swap(p, q);
      return {CapProd(p.b, q.c), CapProd(p.b, q.b)};
    }
    case kUcIn: {
      const int64_t y = FastIlsRxEvalNode(nodes, x.kid[0], value).b;
      return {0, FastIlsUcInside(x.in, {y, y}) == 1};
    }
    case kUcMin:
    case kUcMax: {
      int64_t r = FastIlsRxEvalNode(nodes, x.kid[0], value).b;
      for (size_t i = 1; i < x.kid.size(); ++i) {
        const int64_t y = FastIlsRxEvalNode(nodes, x.kid[i], value).b;
        r = x.op == kUcMin ? std::min(r, y) : std::max(r, y);
      }
      return {0, r};
    }
    case kUcAbs:
      return {0, std::abs(FastIlsRxEvalNode(nodes, x.kid[0], value).b)};
    default: return {0, value(x)};
  }
}

inline int64_t FastIlsRxFloorDiv(int64_t a, int64_t b) {
  const int64_t q = a / b;
  return q - ((a % b != 0) && ((a < 0) != (b < 0)));
}

// The values of x for which top `id` holds, as [lo, hi]; {1, 0}: none.
template <class F>
FastIlsUcRange FastIlsRxTopWindow(const std::vector<FastIlsUcNode>& nodes,
                                  int id, const F& value) {
  const FastIlsUcNode& top = nodes[id];
  constexpr FastIlsUcRange all{-kFastIlsRxInf, kFastIlsRxInf}, none{1, 0};
  if (top.op != kUcIn) {  // without cumul
    return FastIlsRxEvalNode(nodes, id, value).b != 0 ? all : none;
  }
  const FastIlsRxLin l = FastIlsRxEvalNode(nodes, top.kid[0], value);
  if (l.c == 0) return FastIlsUcInside(top.in, {l.b, l.b}) == 1 ? all : none;
  FastIlsUcRange r = all;  // top.in is a single range (FastIlsRxTopOk)
  const int64_t a = top.in[0].lo, b = top.in[0].hi;
  const bool has_a = a != kFastIlsUcMin, has_b = b != kFastIlsUcMax;
  const auto ceil_div = [](int64_t p, int64_t q) {
    return -FastIlsRxFloorDiv(-p, q);
  };
  if (l.c > 0) {
    if (has_a) r.lo = ceil_div(CapSub(a, l.b), l.c);
    if (has_b) r.hi = FastIlsRxFloorDiv(CapSub(b, l.b), l.c);
  } else {
    if (has_a) r.hi = FastIlsRxFloorDiv(CapSub(a, l.b), l.c);
    if (has_b) r.lo = ceil_div(CapSub(b, l.b), l.c);
  }
  return r;
}

}  // namespace
