// Cheapest times for a system x[b] >= x[a] + w: pay by the hour and overtime.
// The dual is a flow of least cost, found by longest augmenting paths; all
// data being whole numbers, so are the times.
#ifndef TC_LP_H_
#define TC_LP_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_prep.h"

namespace operations_research::ils_tc {

struct TcLink {
  int a, b;
  int64_t w;
};
struct TcShift {  // min pay * (x[to] - x[from]) + over * max(0, x[to] - end)
  int from, to;
  int64_t pay, end, over;
};

class TcLp {
 public:
  // lo, hi: ranges of the variables; the system must have a solution. False if
  // `stop()` said so, or by overflow of the work limit.
  template <class Stop>
  bool Solve(const std::vector<int64_t>& lo, const std::vector<int64_t>& hi,
             const std::vector<TcLink>& links,
             const std::vector<TcShift>& shifts, const Stop& stop,
             std::vector<int64_t>* x) {
    const int n = lo.size(), root = n;
    arcs_ = links;
    for (int i = 0; i < n; ++i) {
      arcs_.push_back({root, i, lo[i]}), arcs_.push_back({i, root, -hi[i]});
    }
    need_.assign(n + 1, 0);
    for (const TcShift& s : shifts) {
      need_[s.from] -= s.pay, need_[s.to] += s.pay;
      if (s.over == 0) continue;
      const int late = need_.size();
      need_.push_back(s.over), need_[root] -= s.over;
      arcs_.push_back({s.to, late, 0}), arcs_.push_back({root, late, s.end});
    }
    N_ = need_.size();
    flow_.assign(arcs_.size(), 0);
    Index();
    while (true) {
      int to = -1;
      from_.clear();
      for (int i = 0; i < N_; ++i) {
        if (need_[i] < 0) from_.push_back(i);
      }
      if (from_.empty()) break;
      if (stop() || !Longest()) return false;
      for (int i = 0; i < N_; ++i) {
        if (need_[i] > 0 && far_[i] > -kTcInf && (to < 0 || far_[i] > far_[to])) {
          to = i;
        }
      }
      if (to < 0) return false;
      int64_t f = need_[to];
      int i = to;
      for (int e; (e = in_[i]) >= 0;) {
        if (e & 1) f = std::min(f, flow_[e >> 1]);
        i = e & 1 ? arcs_[e >> 1].b : arcs_[e >> 1].a;
      }
      f = std::min(f, -need_[i]);
      need_[i] += f, need_[to] -= f;
      for (i = to; in_[i] >= 0;) {
        const int e = in_[i];
        flow_[e >> 1] += e & 1 ? -f : f;
        i = e & 1 ? arcs_[e >> 1].b : arcs_[e >> 1].a;
      }
    }
    from_.assign(1, root);
    if (!Longest()) return false;
    x->assign(far_.begin(), far_.begin() + n);
    return true;
  }

 private:
  void Index() {  // arcs by end point, 2 * arc + (1: against its direction)
    begin_.assign(N_ + 2, 0);
    for (const TcLink& e : arcs_) ++begin_[e.a + 2], ++begin_[e.b + 2];
    for (int i = 2; i < N_ + 2; ++i) begin_[i] += begin_[i - 1];
    out_.resize(2 * arcs_.size());
    for (size_t e = 0; e < arcs_.size(); ++e) {
      out_[begin_[arcs_[e].a + 1]++] = 2 * e;
      out_[begin_[arcs_[e].b + 1]++] = 2 * e + 1;
    }
  }

  // Longest paths from from_ in the residual graph, which has no circle of
  // positive length.
  bool Longest() {
    far_.assign(N_, -kTcInf), in_.assign(N_, -1), on_.assign(N_, 0);
    queue_ = from_;
    for (const int i : from_) far_[i] = 0, on_[i] = 1;
    const size_t most = size_t{200} * N_ + 10000;
    for (size_t h = 0; h < queue_.size(); ++h) {
      if (h > most) return false;
      const int i = queue_[h];
      on_[i] = 0;
      for (int k = begin_[i]; k < begin_[i + 1]; ++k) {
        const int e = out_[k];
        const TcLink& l = arcs_[e >> 1];
        if ((e & 1) && flow_[e >> 1] == 0) continue;
        const int j = e & 1 ? l.a : l.b;
        const int64_t t = far_[i] + (e & 1 ? -l.w : l.w);
        if (t <= far_[j]) continue;
        far_[j] = t, in_[j] = e;
        if (!on_[j]) on_[j] = 1, queue_.push_back(j);
      }
    }
    return true;
  }

  int N_ = 0;
  std::vector<TcLink> arcs_;
  std::vector<int64_t> need_, flow_, far_;
  std::vector<int> begin_, out_, in_, from_, queue_;
  std::vector<uint8_t> on_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_LP_H_
