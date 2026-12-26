// Other fleets worth a search of their own. Which vehicles a plan uses hardly
// changes step by step: with one route less, or another kind of vehicle, a plan
// is dear until all its orders have found their new places.
#ifndef TC_FLEET_H_
#define TC_FLEET_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_prep.h"
#include "tc_scan.h"

namespace operations_research::ils_tc {

using TcFleet = std::vector<int>;  // [class] most vehicles that may be used

// Up to `num` fleets near the one of a plan, the most promising ones first:
// one vehicle less, then one instead of two, then one instead of another, if
// that makes them cheaper.
inline std::vector<TcFleet> TcFleets(const TcPrep& p, const std::vector<int>& nact,
                                     size_t num, TcRng* rng) {
  struct Cand {
    double rank;
    TcFleet f;
  };
  TcFleet now(p.num_cls, 0);
  std::vector<int> least(p.num_cls, 1 << 30);  // [class] actions of a route
  for (int v = 0; v < p.V; ++v) {
    if (nact[v] == 0) continue;
    ++now[p.cls[v]];
    least[p.cls[v]] = std::min(least[p.cls[v]], nact[v]);
  }
  int used = 0;
  for (const int k : now) used += k;
  auto fixed = [&](int c) { return p.d->vehicles[p.cls_veh[c][0]].fixed_cost; };
  std::vector<Cand> all;
  auto add = [&](int a, int b, int d) {  // a and b go, d comes
    TcFleet f = now;
    --f[a];
    if (b >= 0) --f[b];
    if (f[a] < 0 || (b >= 0 && f[b] < 0)) return;
    if (d >= 0 && ++f[d] > static_cast<int>(p.cls_veh[d].size())) return;
    const int64_t save =
        fixed(a) + (b >= 0 ? fixed(b) : 0) - (d >= 0 ? fixed(d) : 0);
    if (save <= 0) return;
    const double group = d < 0 ? 0 : b >= 0 ? 1 : 1.5;
    all.push_back({group + 2 * rng->Unit(), std::move(f)});
    if (d < 0) all.back().rank = least[a] * 1e-6;
  };
  for (int a = 0; a < p.num_cls; ++a) {
    if (now[a] == 0) continue;
    if (used > 1) add(a, -1, -1);
    for (int d = 0; d < p.num_cls; ++d) {
      if (d == a) continue;
      add(a, -1, d);
      for (int b = a; b < p.num_cls; ++b) {
        if (b != d) add(a, b, d);
      }
    }
  }
  std::sort(all.begin(), all.end(),
            [](const Cand& a, const Cand& b) { return a.rank < b.rank; });
  std::vector<TcFleet> out;
  for (Cand& c : all) {
    if (out.size() < num) out.push_back(std::move(c.f));
  }
  return out;
}

}  // namespace operations_research::ils_tc

#endif  // TC_FLEET_H_
