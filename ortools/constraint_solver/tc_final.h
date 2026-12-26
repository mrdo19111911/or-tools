// The true cost of the plans the search comes by, with doors, floor space or
// pay by the hour. The search itself gives works their turns by simple rules
// and guesses the pay. For small data every plan is timed exactly instead, for
// large data only the last ones.
#ifndef TC_FINAL_H_
#define TC_FINAL_H_

#include <algorithm>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "tc_exact.h"
#include "tc_polish.h"
#include "tc_search.h"

namespace operations_research::ils_tc {

class TcFinal {
 public:
  explicit TcFinal(const TcPrep& p) : exact_(p) {
    if (p.N > kSmall) return;
    active = p.slack.any || p.starts;
    for (int l = 0; l < p.L; ++l) active |= p.d->docks[l] > 0;
    for (const TcHub& h : p.d->hubs) active |= h.has_cap;
    for (const TcVehicle& v : p.d->vehicles) active |= v.time_cost != 0;
  }

  bool active = false;  // small data with such limits: use Value

  // Cost of the present plan with the best times for its routes, penalties
  // included. Remembers the best plan seen.
  int64_t Value(TcSearch& s) {
    if (known_.size() > (size_t{1} << 20)) known_.clear();
    const auto [it, fresh] = known_.try_emplace(Hash(s.state), 0);
    if (fresh || it->second + s.missing < best_.total) {
      if (!exact_.Solve(s.state, s.limits, kTcInf / 2, &times_, &it->second)) {
        if (!s.limits.Clear()) {  // no way, or none found
          it->second = s.state.cost + 2 * s.p.big;
          return it->second + s.missing;
        }
        polish_.Solve(s.state, s.limits, [] { return false; }, &times_,
                      &it->second);
      }
      if (it->second + s.missing < best_.total) {
        s.Save(&best_);
        best_.total = it->second + s.missing;
        best_.times = times_;
      }
    }
    return it->second + s.missing;
  }
  const TcPlan& best() const { return best_; }
  void Forget() { best_ = TcPlan(); }  // a new search

  // Large data with pay: the cheapest of the plans once timed well, the most
  // promising one last in *plans. At least that one is looked at.
  template <class Stop>
  TcPlan End(TcSearch* s, std::vector<TcPlan>* plans, const Stop& stop) {
    int best = -1;
    for (int i = plans->size() - 1; i >= 0 && (best < 0 || !stop()); --i) {
      TcPlan& a = (*plans)[i];
      s->Load(a);
      int64_t cost;
      polish_.Solve(s->state, s->limits, stop, &a.times, &cost);
      a.total = cost + s->missing;
      if (best < 0 || a.total < (*plans)[best].total) best = i;
    }
    return (*plans)[best];
  }

 private:
  static constexpr int kSmall = 12;

  static uint64_t Hash(const TcState& s) {
    uint64_t h = 0;
    for (int v = 0; v < s.p.V; ++v) {
      if (s.nact[v] == 0) continue;
      for (int x = s.S0 + v; x >= 0; x = s.n[x].next) {
        h = (h ^ static_cast<uint64_t>(x + 1) * 0x9E3779B97F4A7C15ull) *
            0xD6E8FEB86659FD93ull;
        h ^= h >> 32;
        if (x < s.S0) h += s.n[x].loc;
      }
    }
    return h;
  }

  TcExact exact_;
  TcPolish polish_;
  TcPlan best_;
  TcTimes times_;
  std::unordered_map<uint64_t, int64_t> known_;  // routes -> cost
};

}  // namespace operations_research::ils_tc

#endif  // TC_FINAL_H_
