// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d25p]
// segment swaps inside long routes with asymmetric arc costs.
//
// The ruin takes one string per route and puts its visits back one by one. With
// one long route (a TSP) and arc costs that differ by direction, that hardly
// ever finds the moves such routes need: two consecutive segments swapped, both
// keeping their direction (or-3opt). So between two ruins, SgSteps tries some:
//   a [sa..pb] [b..c] sc  ->  a [b..c] [sa..pb] sc
// a: any place of the route; b: one of the cheapest successors of a; c: the
// best one after b (O(route) scan); same acceptance as the ruins.
// Only for models where a route costs the sum of its arcs and its order is free
// (SgOn), asymmetric, with at least kSgLen visits per route: the others are
// searched as before.
  static constexpr int kSgNear = 10;    // cheapest successors looked at
  static constexpr int kSgLen = 40;     // visits per route
  static constexpr int kSgSteps = 16;   // per ruin
  bool sg_on_ = false;
  std::vector<int> sg_near_;  // [a * kSgNear + k], -1: none
  std::vector<int> sg_buf_;

  bool SgOn() const {
    return !symmetric_ && !hetero_ && !ext_ && !locks_ && !dj_any_ && !pa_any_ &&
           !res_on_ && !rl_on_ && !xc_on_ && !rg_on_ && !dep_on_ && !tdt_on_ &&
           !d_.dk.on && !d_.stock && active_.size() > 0 &&
           d_.m >= kSgLen * static_cast<int64_t>(active_.size());
  }

  // At the start of Run.
  void SgBegin() {
    sg_on_ = SgOn();
    if (!sg_on_ || !sg_near_.empty()) return;
    const int n = d_.m + 1;
    sg_near_.assign(static_cast<size_t>(n) * kSgNear, -1);
    std::vector<std::pair<int64_t, int>> x;
    for (int a = 0; a < n; ++a) {
      x.clear();
      for (int b = 0; b < n; ++b) {
        if (b != a) x.push_back({d_.D(a, b), b});
      }
      const int k = std::min<int>(kSgNear, x.size());
      std::partial_sort(x.begin(), x.begin() + k, x.end());
      for (int i = 0; i < k; ++i) sg_near_[a * kSgNear + i] = x[i].second;
    }
  }

  void SgSteps(double temperature) {
    for (int k = 0; k < kSgSteps; ++k) SgStep(temperature);
  }

  void SgStep(double temperature) {
    const int v = route_of_[1 + RandInt(d_.m)];
    const std::vector<int>& s = seq_[v];
    const int len = static_cast<int>(s.size()) + 1;  // the depot is place 0
    if (len < 4) return;
    const auto at = [&](int p) { return p == 0 ? 0 : s[p - 1]; };
    const int i = RandInt(len);
    const int a = at(i);
    const int b = sg_near_[a * kSgNear + RandInt(1 + RandInt(kSgNear))];
    if (b < 0 || (b > 0 && route_of_[b] != v)) return;
    const int pb = b == 0 ? 0 : pos_[b] + 1;  // place of b
    if (pb == i || pb == (i + 1) % len) return;
    const int n = d_.m + 1;
    const int sa = at((i + 1) % len);
    const int q = pb == 0 ? len - 1 : pb - 1;  // place before b
    const int e = at(q);
    const int64_t* const arc = arc_[v].data();  // arc[p]: from place p on
    const int64_t* const to_sa = dt_base_[0] + static_cast<size_t>(sa) * n;
    const int64_t* const from_e = d_.dist.data() + static_cast<size_t>(e) * n;
    int64_t best = std::numeric_limits<int64_t>::max();
    int end = -1;  // place of c
    for (int p = pb;;) {
      if (p == i) break;
      const int next = p + 1 == len ? 0 : p + 1;
      const int64_t x = to_sa[at(p)] + from_e[at(next)] - arc[p];
      if (x < best) {
        best = x;
        end = p;
      }
      p = next;
    }
    const int64_t delta = best + d_.D(a, b) - arc[i] - arc[q];
    if (static_cast<double>(delta) >= -temperature * std::log(Uniform())) return;
    // The route from a on, then turned until the depot comes first.
    sg_buf_.clear();
    const auto put = [&](int from, int to) {  // places from..to, cyclic
      for (int p = from;; p = p + 1 == len ? 0 : p + 1) {
        sg_buf_.push_back(at(p));
        if (p == to) break;
      }
    };
    put(pb, end);
    put((i + 1) % len, q);
    if (end != (i + len - 1) % len) put((end + 1) % len, i == 0 ? len - 1 : i - 1);
    sg_buf_.push_back(a);
    std::rotate(sg_buf_.begin(), std::find(sg_buf_.begin(), sg_buf_.end(), 0), sg_buf_.end());
    seq_[v].assign(sg_buf_.begin() + 1, sg_buf_.end());
    RebuildArcs(v);
    UpdatePositions(v);
    rcost_[v] += delta;
    cost_ += delta;
    if (cost_ < best_cost_) {
      best_cost_ = cost_;
      best_seq_ = seq_;
    }
  }
