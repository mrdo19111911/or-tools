// Fragment of routing_ils.cc (textual include): [dot19] convex piecewise
// linear function of one time t ("slope trick"), for the route schedule
// dynamic program of routing_ils_fast_tcost19.inc.
//
// f(t) = m + sum over L of w x max(0, p - t) + sum over R of w x max(0, t - p)
// with every p of L <= every p of R (L: slopes left of the minimum, R: right
// of it; m the minimum). Weighted breakpoints (p, w) in two heaps with lazy
// offsets (shifts in O(1)). Hard bounds are breakpoints of weight kHard:
// moving a part of one is a cost at the bound, removing one entirely means
// no feasible t (bad). Every operation is O(log size) amortized.
namespace {

class FastIlsSlope {
 public:
  using Piece = std::pair<int64_t, int64_t>;  // (raw position, weight)
  static constexpr int64_t kHard = int64_t{1} << 56;
  void Reset() {
    l_.clear();
    r_.clear();
    off_l_ = off_r_ = 0;
    m_ = 0;
    bad_ = false;
  }
  int64_t Min() const { return m_; }
  bool Bad() const { return bad_; }
  // [d25j] The minimum is reached on [ArgLo(), ArgHi()] (both bounds clamped).
  int64_t ArgLo() const { return l_.front().first + off_l_; }
  int64_t ArgHi() const { return r_.front().first + off_r_; }
  // t >= lo.
  void ClampLo(int64_t lo) {
    int64_t moved = 0;
    while (!r_.empty() && r_.front().first + off_r_ < lo) {
      const Piece q = PopR();
      if (q.second >= kHard / 2) {
        bad_ = true;
        continue;
      }
      m_ += q.second * (lo - (q.first + off_r_));
      moved += q.second;
    }
    if (moved > 0) PushR(lo, moved);
    PushL(lo, kHard);
  }
  // t <= hi.
  void ClampHi(int64_t hi) {
    int64_t moved = 0;
    while (!l_.empty() && l_.front().first + off_l_ > hi) {
      const Piece q = PopL();
      if (q.second >= kHard / 2) {
        bad_ = true;
        continue;
      }
      m_ += q.second * ((q.first + off_l_) - hi);
      moved += q.second;
    }
    if (moved > 0) PushL(hi, moved);
    PushR(hi, kHard);
  }
  // + w x max(0, t - u).
  void AddLate(int64_t u, int64_t w) {
    int64_t moved = 0;
    while (moved < w && !l_.empty() && l_.front().first + off_l_ > u) {
      const int64_t p = l_.front().first + off_l_;
      const int64_t amt = TakeL(w - moved);
      m_ += amt * (p - u);
      PushR(p, amt);
      moved += amt;
    }
    if (moved > 0) PushL(u, moved);
    if (w > moved) PushR(u, w - moved);
  }
  // + w x max(0, u - t).
  void AddEarly(int64_t u, int64_t w) {
    int64_t moved = 0;
    while (moved < w && !r_.empty() && r_.front().first + off_r_ < u) {
      const int64_t p = r_.front().first + off_r_;
      const int64_t amt = TakeR(w - moved);
      m_ += amt * (u - p);
      PushL(p, amt);
      moved += amt;
    }
    if (moved > 0) PushR(u, moved);
    if (w > moved) PushL(u, w - moved);
  }
  // + a x t (a > 0: needs a hard lower bound; a < 0: a hard upper bound).
  void AddLinear(int64_t a) {
    for (int64_t moved = 0; a > 0 && moved < a;) {
      if (l_.empty()) return void(bad_ = true);
      const int64_t p = l_.front().first + off_l_;
      const int64_t amt = TakeL(a - moved);
      m_ += amt * p;
      PushR(p, amt);
      moved += amt;
    }
    for (int64_t moved = 0; a < 0 && moved < -a;) {
      if (r_.empty()) return void(bad_ = true);
      const int64_t p = r_.front().first + off_r_;
      const int64_t amt = TakeR(-a - moved);
      m_ -= amt * p;
      PushL(p, amt);
      moved += amt;
    }
  }
  // g(t) = min over s in [t - d - wmax, t - d] of f(s) (wmax >= kInf: s
  // <= t - d only).
  void Shift(int64_t d, int64_t wmax, int64_t inf) {
    off_l_ += d;
    if (wmax >= inf) {
      r_.clear();
      off_r_ = 0;
    } else {
      off_r_ += d + wmax;
    }
  }

 private:
  static bool LessL(const Piece& a, const Piece& b) { return a.first < b.first; }
  static bool LessR(const Piece& a, const Piece& b) { return a.first > b.first; }
  void PushL(int64_t p, int64_t w) {
    l_.emplace_back(p - off_l_, w);
    std::push_heap(l_.begin(), l_.end(), LessL);
  }
  void PushR(int64_t p, int64_t w) {
    r_.emplace_back(p - off_r_, w);
    std::push_heap(r_.begin(), r_.end(), LessR);
  }
  Piece PopL() {
    std::pop_heap(l_.begin(), l_.end(), LessL);
    const Piece q = l_.back();
    l_.pop_back();
    return q;
  }
  Piece PopR() {
    std::pop_heap(r_.begin(), r_.end(), LessR);
    const Piece q = r_.back();
    r_.pop_back();
    return q;
  }
  // Takes up to `want` of the weight of the top piece (pops it if all).
  int64_t TakeL(int64_t want) {
    if (l_.front().second > want) {
      l_.front().second -= want;
      return want;
    }
    return PopL().second;
  }
  int64_t TakeR(int64_t want) {
    if (r_.front().second > want) {
      r_.front().second -= want;
      return want;
    }
    return PopR().second;
  }
  std::vector<Piece> l_, r_;
  int64_t off_l_ = 0, off_r_ = 0;
  int64_t m_ = 0;
  bool bad_ = false;
};

}  // namespace
