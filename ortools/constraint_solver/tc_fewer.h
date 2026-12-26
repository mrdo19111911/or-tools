// Moves with a purpose: do without one of the routes. Its orders are left out
// and, no vehicle being opened, a short search of its own tries to get them all
// back in. Orders that stay out weigh more and more, so that it is not always
// the same awkward one that is left (after Nagata and Braysy).
#ifndef TC_FEWER_H_
#define TC_FEWER_H_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "tc_search.h"

namespace operations_research::ils_tc {

class TcFewer {
 public:
  int longest = 1;  // the most a try may be prolonged, up to 8 times

  explicit TcFewer(const TcPrep& p, uint64_t seed)
      : p_(p), rng_(seed + 12345), weight_(p.N, 0) {}

  int64_t tried = 0, won = 0;

  // True if the plan of *s changed: it has got cheaper, or dearer by an amount
  // allowed at temperature t. `step()` is called before every step; false:
  // stop.
  template <class Step>
  bool Try(TcSearch* s, double t, const Step& step) {
    TcState& st = s->state;
    int used = 0;
    for (const int k : st.nact) used += k > 0;
    if (used < 2) return false;
    const int two = s->rng.Int(3) > 0 ? Pick(*s, -1) : -1, v = Pick(*s, two);
    // Another vehicle instead of the two, or of the one, if it is cheaper.
    const int64_t fixed = Fixed(v) + (two >= 0 ? Fixed(two) : 0);
    const int extra = two >= 0 || s->rng.Int(3) == 0 ? Other(*s, v, two, fixed) : -1;
    if (two >= 0 && extra < 0) return false;
    ++tried;
    s->Save(&old_);
    const int64_t before = s->Total(), cost = st.cost;
    out_.clear();
    for (const int u : {v, two}) {
      if (u < 0) continue;
      for (int x = st.n[st.S0 + u].next; x < st.S0; x = st.n[x].next) {
        if (std::find(out_.begin(), out_.end(), x >> 2) == out_.end()) {
          out_.push_back(x >> 2);
        }
      }
    }
    const size_t aim = s->absent.size(), num = out_.size();
    bool ok = s->TakeOut(out_);
    // What an order out of the plan counts for: its part of what is saved.
    const int64_t unit = std::max<int64_t>(
        1, (cost - st.cost - (extra >= 0 ? Fixed(extra) : 0)) / static_cast<int64_t>(num) + 1);
    if (ok) {
      std::fill(weight_.begin(), weight_.end(), unit);
      int longer = 1;  // now and then, where there are steps enough
      while (longer < longest && s->rng.Int(2)) longer *= 2;
      const int most = longer * (kSteps + kSteps * static_cast<int>(num));
      size_t least = s->absent.size();
      for (int i = 0, idle = 0; i < most && idle < 60 * longer && step(); ++i) {
        const int o = s->absent[s->rng.Int(s->absent.size())];
        s->Squeeze(o, weight_, extra, 0.1 * static_cast<double>(unit));
        if (s->absent.size() <= aim) break;
        for (const int u : s->absent) weight_[u] += unit / 4 + 1;
        ++idle;
        if (s->absent.size() < least) least = s->absent.size(), idle = 0;
      }
      s->Refill();  // what is left may open a vehicle, or stay out
      const double worse = static_cast<double>(s->Total() - before);
      if (worse < 0) {
        ++won;
        return true;
      }
      if (worse > 0 && worse < -t * std::log(s->rng.Unit() + 1e-300)) {
        return true;
      }
    }
    s->Load(old_);
    return false;
  }

 private:
  static constexpr int kSteps = 15;

  int64_t Fixed(int v) const { return p_.d->vehicles[v].fixed_cost; }
  // An empty vehicle cheaper than `most`, of a class not given up; -1: none.
  int Other(const TcSearch& s, int v, int two, int64_t most) {
    int found = -1, num = 0;
    for (int c = 0; c < p_.num_cls; ++c) {
      if (s.place.most[c] < p_.V || c == p_.cls[v] || (two >= 0 && c == p_.cls[two])) continue;
      for (const int u : p_.cls_veh[c]) {
        if (s.state.nact[u] > 0 || Fixed(u) >= most) continue;
        if (rng_.Int(++num) == 0) found = u;
        break;
      }
    }
    return found;
  }
  // One of the used vehicles but `not_this`, the emptier ones more often.
  int Pick(const TcSearch& s, int not_this) {
    int best = -1;
    for (int i = 0; i < 3; ++i) {
      int v;
      do v = rng_.Int(p_.V);
      while (s.state.nact[v] == 0 || v == not_this);
      if (best < 0 || s.state.nact[v] < s.state.nact[best]) best = v;
    }
    return best;
  }

  const TcPrep& p_;
  TcRng rng_;
  TcPlan old_;
  std::vector<int> out_;
  std::vector<int64_t> weight_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_FEWER_H_
