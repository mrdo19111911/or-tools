// Candidates of TcPlacer, and those where one vehicle does both halves of a trip
// through a hub, one right after the other.
#ifndef TC_LONE_H_
#define TC_LONE_H_

#include <cstdint>
#include <vector>

#include "tc_half.h"

namespace operations_research::ils_tc {

struct TcCand {
  int64_t cost = 0;
  int hub = -1;  // index in TcOrder::hubs, -1: direct
  int pick = -1, unload = -1;
  bool alone = false;  // the take right after the drop; b.unload < 0: and the
                       // delivery right after that
  TcHalf a, b;
};

// Adds candidates for a first half: with the delivery next, and at the
// cheapest place later on.
inline void TcLone(const TcState& s, const TcStops& r, const TcDetour& d, int o,
                   int hub, const TcHalf& a, int64_t limit,
                   std::vector<TcCand>* out) {
  const TcPrep& p = s.p;
  const TcOrder& x = p.d->orders[o];
  const int32_t* c = p.cost[a.veh];
  const size_t W = p.W, h = p.d->hubs[x.hubs[hub].hub].loc, to = x.customer;
  TcCand z;
  z.a = a, z.b = a, z.hub = hub, z.alone = true;
  const size_t next = r.loc[a.at + 1];
  z.b.unload = -1;
  z.cost = a.cost + c[h * W + to] + c[to * W + next] - c[h * W + next];
  if (z.cost < limit) out->push_back(z);
  int best = -1;
  for (int g = a.at + 1; g + 1 < r.m; ++g) {
    if (best < 0 || d.det[g] < d.det[best]) best = g;
  }
  if (best < 0) return;
  z.b.unload = r.last[best], z.cost = a.cost + d.det[best];
  if (z.cost < limit) out->push_back(z);
}

}  // namespace operations_research::ils_tc

#endif  // TC_LONE_H_
