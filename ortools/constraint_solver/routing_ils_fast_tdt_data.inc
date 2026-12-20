// Fragment of routing_ils.cc (textual include), [d22a]: data of the
// time-dependent (cumul-dependent) transits of the time dimension
// (RoutingModel::RegisterCumulDependentTransitCallback,
// AddDimensionWithCumulDependentVehicleTransitAndCapacity). Included before
// routing_ils_fast_data.inc (FastIlsData::tdt). No model dependency.
//
// Semantics (as the model states them): t_j >= t_i + fixed(i, j) + f_ij(t_i)
// with f_ij a FloatSlopePiecewiseLinearFunction evaluated as its
// ComputeConvexValue (first / last segment extended, double slope, rounding
// half away from zero), nullptr = 0. Accepted functions are FIFO (strictly
// t + f(t) non-decreasing on the integers, see routing_ils_fast_tdt_model.inc)
// with f >= 0, so the arrival A(t) = t + fixed + f(t) is non-decreasing and
// the latest departure for an arrival bound is found by a search.
namespace {

// One x anchor array (shared by the functions with the same breakpoints)
// with a bucket table: bucket[bo + ((t - x_0) >> shift)] is the last segment
// starting at or before the bucket start (O(1) segment search).
struct FastIlsTdtX {
  int32_t xo = 0;  // offset in FastIlsTdtData::xs
  int32_t k = 0;   // number of anchors (>= 2)
  int32_t bo = 0;  // offset in FastIlsTdtData::bucket
  int32_t shift = 0;
};
// Function of one arc slot: y anchors at ys[yo] (-1: f == 0), x array xa.
struct FastIlsTdtArc {
  int32_t yo = -1;
  int32_t xa = 0;
};

struct FastIlsTdtData {
  bool on = false;
  int n = 0;                       // m + 1 local nodes (0: start / end)
  std::vector<FastIlsTdtArc> arc;  // (time_class * n + a) * n + b
  std::vector<int64_t> fmax;       // per arc slot: largest value
  std::vector<FastIlsTdtX> xa;
  std::vector<int64_t> xs, ys;
  std::vector<int32_t> bucket;

  size_t Id(int tc, int a, int b) const {
    return (static_cast<size_t>(tc) * n + a) * n + b;
  }
  // Segment of t (extended first / last segment outside the anchors).
  static int Seg(const FastIlsTdtX& X, const int64_t* x,
                 const std::vector<int32_t>& bk, int64_t t) {
    if (t <= x[0]) return 0;
    if (t >= x[X.k - 1]) return X.k - 2;
    int s = bk[X.bo + ((t - x[0]) >> X.shift)];
    while (x[s + 1] <= t) ++s;
    return s;
  }
  // f(t) exactly as FloatSlopePiecewiseLinearFunction::ComputeConvexValue.
  int64_t Eval(size_t id, int64_t t) const {
    const FastIlsTdtArc g = arc[id];
    if (g.yo < 0) return 0;
    const FastIlsTdtX& X = xa[g.xa];
    const int64_t* x = xs.data() + X.xo;
    const int64_t* y = ys.data() + g.yo;
    const int s = Seg(X, x, bucket, t);
    const double slope =
        static_cast<double>(y[s + 1] - y[s]) / (x[s + 1] - x[s]);
    const double v = slope * (t - x[s]) + y[s];
    if (v > -0.5 && v < 0.5) return 0;
    return static_cast<int64_t>(v < 0 ? (v - 0.5) : (v + 0.5));
  }
  // Arrival (start of the next visit before waiting) when leaving at t.
  int64_t Arr(size_t id, int64_t fixed, int64_t t) const {
    return t + fixed + Eval(id, t);
  }
  // Latest t with Arr(id, fixed, t) <= L, exact when it is >= x_0 (then
  // L - fixed - fmax is feasible too); otherwise some value < x_0 <= 0, below
  // every start time (no feasible schedule either way). Inverts the linear
  // piece under the crossing (Arr is nondecreasing: FIFO), then corrects the
  // rounding by a step or two; LatestDepSearch if that does not settle.
  int64_t LatestDep(size_t id, int64_t fixed, int64_t L) const {
    const int64_t top = L - fixed;
    const FastIlsTdtArc g = arc[id];
    if (g.yo < 0) return top;
    const FastIlsTdtX& X = xa[g.xa];
    const int64_t* x = xs.data() + X.xo;
    const int64_t* y = ys.data() + g.yo;
    int s = Seg(X, x, bucket, top);
    double hi = static_cast<double>(top);
    double ts;
    for (;;) {
      const double slope =
          static_cast<double>(y[s + 1] - y[s]) / (x[s + 1] - x[s]);
      ts = (top - y[s] + slope * x[s]) / (1.0 + slope);
      if (s == 0 || ts >= x[s]) break;
      hi = static_cast<double>(x[s]);
      --s;
    }
    int64_t c = static_cast<int64_t>(std::floor(std::min(ts, hi)));
    for (int k = 0; k < 4; ++k) {
      if (Arr(id, fixed, c) > L) {
        --c;
      } else if (Arr(id, fixed, c + 1) <= L) {
        ++c;
      } else {
        return c;
      }
    }
    return LatestDepSearch(id, fixed, L);
  }
  // Same by galloping and bisection (no assumption on the rounding).
  int64_t LatestDepSearch(size_t id, int64_t fixed, int64_t L) const {
    const int64_t top = L - fixed;
    const int64_t f_top = Eval(id, top);
    if (f_top == 0) return top;
    const int64_t bottom = top - fmax[id];  // feasible
    int64_t c = top - f_top;
    int64_t lo, hi;  // Arr(lo) <= L < Arr(hi)
    if (Arr(id, fixed, c) <= L) {
      lo = c;
      hi = top;  // Arr(top) > L since f_top > 0
      for (int64_t step = 1; lo + step < hi; step *= 2) {
        if (Arr(id, fixed, lo + step) > L) {
          hi = lo + step;
          break;
        }
        lo += step;
      }
    } else {
      hi = c;
      lo = bottom;
      for (int64_t step = 1; hi - step > bottom; step *= 2) {
        if (Arr(id, fixed, hi - step) <= L) {
          lo = hi - step;
          break;
        }
        hi -= step;
      }
    }
    while (hi - lo > 1) {
      const int64_t mid = lo + (hi - lo) / 2;
      if (Arr(id, fixed, mid) <= L) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    return lo;
  }
};

// Fills the anchor pools: one entry per function pointer, x arrays shared.
class FastIlsTdtPool {
 public:
  explicit FastIlsTdtPool(FastIlsTdtData* t) : t_(t) {}
  // Arc slot of f (yo = -1 for nullptr) and its largest value.
  FastIlsTdtArc Add(const FloatSlopePiecewiseLinearFunction* f, int64_t* fmax) {
    *fmax = 0;
    if (f == nullptr) return FastIlsTdtArc();
    auto it = ids_.find(f);
    if (it != ids_.end()) {
      *fmax = it->second.second;
      return it->second.first;
    }
    const auto& y = f->y_anchors();
    FastIlsTdtArc g;
    g.xa = XArray(f->x_anchors());
    g.yo = t_->ys.size();
    for (const int64_t v : y) *fmax = std::max(*fmax, v);
    t_->ys.insert(t_->ys.end(), y.begin(), y.end());
    ids_.emplace(f, std::make_pair(g, *fmax));
    return g;
  }

 private:
  int32_t XArray(const absl::InlinedVector<int64_t, 8>& x) {
    uint64_t h = 1469598103934665603ull ^ x.size();
    for (const int64_t v : x) h = (h ^ static_cast<uint64_t>(v)) * 1099511628211ull;
    auto it = xh_.find(h);
    if (it != xh_.end()) {
      const FastIlsTdtX& X = t_->xa[it->second];
      if (X.k == static_cast<int32_t>(x.size()) &&
          std::equal(x.begin(), x.end(), t_->xs.begin() + X.xo)) {
        return it->second;
      }
    }
    FastIlsTdtX X;
    X.xo = t_->xs.size();
    X.k = x.size();
    X.bo = t_->bucket.size();
    const int64_t range = x.back() - x[0];
    while ((range >> X.shift) >= 4 * static_cast<int64_t>(x.size())) ++X.shift;
    int s = 0;
    for (int64_t b = 0; b <= (range >> X.shift); ++b) {
      const int64_t t = x[0] + (b << X.shift);
      while (s + 1 < X.k - 1 && x[s + 1] <= t) ++s;
      t_->bucket.push_back(s);
    }
    t_->xs.insert(t_->xs.end(), x.begin(), x.end());
    const int32_t id = t_->xa.size();
    t_->xa.push_back(X);
    if (it == xh_.end()) xh_.emplace(h, id);
    return id;
  }
  FastIlsTdtData* t_;
  std::unordered_map<const FloatSlopePiecewiseLinearFunction*,
                     std::pair<FastIlsTdtArc, int64_t>> ids_;
  std::unordered_map<uint64_t, int32_t> xh_;
};

// Stand-alone self test with mock data (no model): one function, a peak
// between 100 and 300 (f: 0 -> 50 -> 0). Returns the number of
// failures; used by par/d22a/bench/tdt_harness.cc.
inline int FastIlsTdtSelfTest() {
  FastIlsTdtData d;
  FastIlsTdtPool pool(&d);
  d.on = true;
  d.n = 2;
  const FloatSlopePiecewiseLinearFunction f({-10, 100, 200, 300, 1000},
                                            {0, 0, 50, 0, 0});
  d.arc.resize(4);
  d.fmax.assign(4, 0);
  d.arc[1] = pool.Add(&f, &d.fmax[1]);
  int bad = 0;
  if (d.Eval(1, 150) != 25 || d.Eval(1, 200) != 50 || d.Eval(1, 5000) != 0 ||
      d.Eval(0, 150) != 0) {
    ++bad;
  }
  for (int64_t L = 0; L < 1200; ++L) {
    const int64_t t = d.LatestDep(1, 7, L);
    if (d.Arr(1, 7, t) > L || d.Arr(1, 7, t + 1) <= L) ++bad;
  }
  return bad;
}

}  // namespace
