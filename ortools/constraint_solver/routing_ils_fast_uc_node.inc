// Fragment of routing_ils.cc (textual include): [d25c] expression nodes of the
// user constraints, their interval evaluation and their builder.
namespace {

struct FastIlsUcRange {
  int64_t lo = 0, hi = 0;
};
constexpr int64_t kFastIlsUcMin = std::numeric_limits<int64_t>::min();
constexpr int64_t kFastIlsUcMax = std::numeric_limits<int64_t>::max();

enum FastIlsUcOp : char {
  kUcConst,  // k
  // Atoms: variables of the routing model. a: index (or vehicle), dim.
  kUcNext, kUcVeh, kUcAct, kUcCum, kUcSlack, kUcUsed,
  kUcLin,    // k + sum coef[i] * kid[i]
  kUcMul,    // kid[0] * kid[1]
  kUcIn,     // 1 if kid[0] is in one of the ranges, else 0
  kUcMin, kUcMax, kUcAbs,
};

struct FastIlsUcNode {
  FastIlsUcOp op = kUcConst;
  int a = -1;
  int dim = -1;
  int64_t k = 0;
  bool ends = false;  // kUcLin over end loads only (see FastIlsUcEval)
  std::vector<int> kid;
  std::vector<int64_t> coef;
  std::vector<FastIlsUcRange> in;  // sorted, disjoint
  // kUcLin, optional: rest[i] encloses k and the terms after i whatever the
  // atoms, so that kUcIn over the sum can stop early.
  std::vector<FastIlsUcRange> rest;
  bool Atom() const { return op >= kUcNext && op <= kUcUsed; }
};

inline FastIlsUcRange FastIlsUcScale(FastIlsUcRange x, int64_t c) {
  return c >= 0 ? FastIlsUcRange{CapProd(x.lo, c), CapProd(x.hi, c)}
                : FastIlsUcRange{CapProd(x.hi, c), CapProd(x.lo, c)};
}

// Of the ranges `in`, y meets: 1 all of y inside, 0 none, -1 some.
inline int FastIlsUcInside(const std::vector<FastIlsUcRange>& in,
                           const FastIlsUcRange& y) {
  bool some = false;
  for (const FastIlsUcRange& r : in) {
    if (r.lo <= y.lo && y.hi <= r.hi) return 1;
    some |= r.lo <= y.hi && y.lo <= r.hi;
  }
  return some ? -1 : 0;
}

// Values node id can take, given atom(node) -> range of an atom. Exact when
// every atom is fixed; an enclosing range otherwise. end_room(node): largest
// total increase of the end loads of a kUcLin with `ends` set.
template <class FAtom, class FRoom>
FastIlsUcRange FastIlsUcEval(const std::vector<FastIlsUcNode>& nodes, int id,
                             const FAtom& atom, const FRoom& end_room) {
  const FastIlsUcNode& x = nodes[id];
  switch (x.op) {
    case kUcConst:
      return {x.k, x.k};
    case kUcLin: {
      FastIlsUcRange r{x.k, x.k};
      for (size_t i = 0; i < x.kid.size(); ++i) {
        const FastIlsUcRange y = FastIlsUcScale(
            FastIlsUcEval(nodes, x.kid[i], atom, end_room), x.coef[i]);
        r.lo = CapAdd(r.lo, y.lo);
        r.hi = CapAdd(r.hi, y.hi);
      }
      if (x.ends && r.hi > r.lo) {
        r.hi = std::min(r.hi, CapAdd(r.lo, end_room(x)));
      }
      return r;
    }
    case kUcMul: {
      const FastIlsUcRange p = FastIlsUcEval(nodes, x.kid[0], atom, end_room);
      if (p.lo == 0 && p.hi == 0) return p;
      const FastIlsUcRange q = FastIlsUcEval(nodes, x.kid[1], atom, end_room);
      const int64_t v[4] = {CapProd(p.lo, q.lo), CapProd(p.lo, q.hi),
                            CapProd(p.hi, q.lo), CapProd(p.hi, q.hi)};
      return {*std::min_element(v, v + 4), *std::max_element(v, v + 4)};
    }
    case kUcIn: {
      const FastIlsUcNode& sum = nodes[x.kid[0]];
      int in = -1;
      if (sum.rest.empty()) {
        in = FastIlsUcInside(x.in, FastIlsUcEval(nodes, x.kid[0], atom, end_room));
      } else {
        FastIlsUcRange r{0, 0};
        for (size_t i = 0; i < sum.kid.size() && in < 0; ++i) {
          const FastIlsUcRange y = FastIlsUcScale(
              FastIlsUcEval(nodes, sum.kid[i], atom, end_room), sum.coef[i]);
          r.lo = CapAdd(r.lo, y.lo);
          r.hi = CapAdd(r.hi, y.hi);
          const FastIlsUcRange& e = sum.rest[i];
          in = FastIlsUcInside(x.in, {CapAdd(r.lo, e.lo), CapAdd(r.hi, e.hi)});
        }
      }
      return {in == 1, in != 0};
    }
    case kUcMin:
    case kUcMax: {
      FastIlsUcRange r = FastIlsUcEval(nodes, x.kid[0], atom, end_room);
      for (size_t i = 1; i < x.kid.size(); ++i) {
        const FastIlsUcRange y = FastIlsUcEval(nodes, x.kid[i], atom, end_room);
        r.lo = x.op == kUcMin ? std::min(r.lo, y.lo) : std::max(r.lo, y.lo);
        r.hi = x.op == kUcMin ? std::min(r.hi, y.hi) : std::max(r.hi, y.hi);
      }
      return r;
    }
    case kUcAbs: {
      const FastIlsUcRange y = FastIlsUcEval(nodes, x.kid[0], atom, end_room);
      if (y.lo >= 0) return y;
      if (y.hi <= 0) return FastIlsUcScale(y, -1);
      return {0, std::max(CapOpp(y.lo), y.hi)};
    }
    default:
      return atom(x);
  }
}

// Builds nodes with constant folding and flattened sums.
class FastIlsUcBuilder {
 public:
  using Terms = std::vector<std::pair<int, int64_t>>;
  std::vector<FastIlsUcNode> nodes;
  std::function<FastIlsUcRange(const FastIlsUcNode&)> domain;  // of an atom

  FastIlsUcRange Range(int id) const {
    return FastIlsUcEval(nodes, id, domain,
                         [](const FastIlsUcNode&) { return kFastIlsUcMax; });
  }
  bool IsConst(int id) const { return nodes[id].op == kUcConst; }
  int Add(FastIlsUcNode x) {
    nodes.push_back(std::move(x));
    return static_cast<int>(nodes.size()) - 1;
  }
  int Const(int64_t k) {
    FastIlsUcNode x;
    x.k = k;
    return Add(x);
  }
  int Lin(const Terms& terms, int64_t k) {
    std::map<int, int64_t> sum;
    for (const auto& [id, c] : terms) {
      const FastIlsUcNode& y = nodes[id];
      if (y.op == kUcConst) {
        k = CapAdd(k, CapProd(c, y.k));
      } else if (y.op == kUcLin) {
        k = CapAdd(k, CapProd(c, y.k));
        for (size_t i = 0; i < y.kid.size(); ++i) {
          sum[y.kid[i]] = CapAdd(sum[y.kid[i]], CapProd(c, y.coef[i]));
        }
      } else {
        sum[id] = CapAdd(sum[id], c);
      }
    }
    FastIlsUcNode x;
    x.op = kUcLin;
    x.k = k;
    for (const auto& [id, c] : sum) {
      if (c == 0) continue;
      x.kid.push_back(id);
      x.coef.push_back(c);
    }
    if (x.kid.empty()) return Const(k);
    if (x.kid.size() == 1 && x.coef[0] == 1 && k == 0) return x.kid[0];
    return Add(x);
  }
  int Mul(int a, int b) {
    if (IsConst(a)) return Lin({{b, nodes[a].k}}, 0);
    if (IsConst(b)) return Lin({{a, nodes[b].k}}, 0);
    FastIlsUcNode x;
    x.op = kUcMul;
    x.kid = {a, b};
    return Add(x);
  }
  int Many(FastIlsUcOp op, const std::vector<int>& kids) {
    FastIlsUcNode x;
    x.op = op;
    x.kid = kids;
    return Add(x);
  }
  // node id in the ranges; id = c * atom + k is rewritten over the atom.
  int In(int id, std::vector<FastIlsUcRange> in) {
    const FastIlsUcNode y = nodes[id];
    if (y.op == kUcLin && y.kid.size() == 1 && std::abs(y.coef[0]) == 1) {
      std::vector<FastIlsUcRange> to;
      for (const FastIlsUcRange& r : in) {
        FastIlsUcRange t{r.lo == kFastIlsUcMin ? r.lo : CapSub(r.lo, y.k),
                         r.hi == kFastIlsUcMax ? r.hi : CapSub(r.hi, y.k)};
        if (y.coef[0] < 0) t = {CapOpp(t.hi), CapOpp(t.lo)};
        to.push_back(t);
      }
      if (y.coef[0] < 0) std::reverse(to.begin(), to.end());
      return In(y.kid[0], to);
    }
    FastIlsUcNode x;
    x.op = kUcIn;
    x.kid = {id};
    x.in = std::move(in);
    const int out = Add(x);
    const FastIlsUcRange r = Range(out);
    return r.lo == r.hi ? Const(r.lo) : out;
  }
  static std::vector<FastIlsUcRange> Outside(
      const std::vector<FastIlsUcRange>& in) {
    std::vector<FastIlsUcRange> out;
    int64_t lo = kFastIlsUcMin;
    for (const FastIlsUcRange& r : in) {
      if (r.lo > lo) out.push_back({lo, r.lo - 1});
      if (r.hi == kFastIlsUcMax) return out;
      lo = r.hi + 1;
    }
    out.push_back({lo, kFastIlsUcMax});
    return out;
  }
  static std::vector<FastIlsUcRange> Points(std::vector<int64_t> values) {
    std::sort(values.begin(), values.end());
    std::vector<FastIlsUcRange> out;
    for (const int64_t v : values) {
      if (!out.empty() && v <= out.back().hi) continue;
      if (!out.empty() && v == out.back().hi + 1) {
        out.back().hi = v;
      } else {
        out.push_back({v, v});
      }
    }
    return out;
  }
};

}  // namespace
