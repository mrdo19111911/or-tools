// TcState <-> TcSolution.
#ifndef TC_CONVERT_H_
#define TC_CONVERT_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_data.h"
#include "tc_search.h"
#include "tc_time.h"

namespace operations_research::ils_tc {

// The times of the plan if it has them; else every action at its earliest
// moment, and the vehicle leaves as late as that allows.
inline TcSolution TcExport(const TcPrep& p, const TcPlan& plan) {
  TcSolution s;
  s.cost = plan.total;
  s.dropped = plan.absent;
  std::sort(s.dropped.begin(), s.dropped.end());
  const int S0 = 4 * p.N, E0 = S0 + p.V;
  const TcSpan span(p, {});
  const std::vector<int64_t>& at = plan.times.at;
  auto when = [&](int x) { return at.empty() ? plan.n[x].E : at[x]; };
  for (int v = 0; v < p.V; ++v) {
    if (plan.nact[v] == 0) continue;
    const TcVehicle& veh = p.d->vehicles[v];
    TcRoute r;
    r.vehicle = v;
    r.arrive = when(E0 + v);
    r.has_break = veh.has_break;
    if (!at.empty()) r.brk = plan.times.brk[v];
    for (int x = plan.n[S0 + v].next; x < S0; x = plan.n[x].next) {
      const TcNode& a = plan.n[x];
      r.acts.push_back({x & 3, x >> 2, a.loc, when(x)});
      if (at.empty() ? plan.n[S0 + v].mate == x
                     : veh.has_break && at[x] + a.var <= r.brk) {
        r.brk_pos = r.acts.size();
      }
    }
    if (veh.has_break && r.brk_pos < 0) r.brk_pos = 0;
    if (!at.empty()) {
      r.leave = at[S0 + v];
      if (veh.time_cost == 0 && !(veh.has_break && r.brk_pos == 0)) {
        const TcNode& one = plan.n[plan.n[S0 + v].next];
        r.leave = r.acts[0].t -
                  p.time[v][static_cast<size_t>(p.start_loc[v]) * p.W + one.loc];
        r.leave = std::min(r.leave, veh.leave_hi);
      }
      s.routes.push_back(std::move(r));
      continue;
    }
    r.leave = span.Early(plan.n, v, nullptr, &r.brk);
    s.routes.push_back(std::move(r));
  }
  return s;
}

// Links the actions of `s` into the empty state of the search. timed: with the
// turns at doors and floors and the places of the breaks that its times give.
// *all: the nodes of the routes, in order.
inline void TcLinkRoutes(const TcSolution& s, bool timed, TcSearch* search,
                         std::vector<int>* all) {
  TcState& st = search->state;
  const TcPrep& p = search->p;
  std::vector<uint8_t> in(p.N, 0);
  for (const TcRoute& r : s.routes) {
    int after = st.S0 + r.vehicle;
    std::vector<int64_t> l(p.D, 0);
    for (size_t i = 0; i < r.acts.size(); ++i) {
      const TcAct& a = r.acts[i];
      const TcOrder& o = p.d->orders[a.order];
      const int x = 4 * a.order + a.kind;
      in[a.order] = 1;
      st.Touch(x);
      TcNode& n = st.n[x];
      n.loc = a.loc;
      // Keeps its turn at a door or floor.
      if (timed && search->limits.rooms() && search->limits.Holds(x, a.loc)) {
        n.floor = a.t;
      }
      if (a.kind == kTcLoad) n.var = o.var_load;
      if (a.kind == kTcDeliver) n.var = o.var_deliver;
      if (a.kind == kTcDrop || a.kind == kTcTake) {
        for (const TcOrderHub& oh : o.hubs) {
          const TcHub& h = p.d->hubs[oh.hub];
          if (h.loc != a.loc) continue;
          n.var = a.kind == kTcDrop ? oh.var_drop : oh.var_take;
          n.mate = 4 * a.order + (a.kind == kTcDrop ? kTcTake : kTcDrop);
          n.sync = !h.storage, n.lag = oh.buffer;
        }
      }
      st.Link(x, after);
      // From the times: the caller need not fill brk_pos.
      if (timed && r.has_break && a.t + n.var <= r.brk) st.n[st.S0 + r.vehicle].mate = x;
      const bool in_truck = a.kind == kTcLoad || a.kind == kTcTake;
      for (int d = 0; d < p.D; ++d) {
        l[d] += in_truck ? p.Q(a.order)[d] : -p.Q(a.order)[d];
        st.load[static_cast<size_t>(x) * p.D + d] = l[d];
      }
      all->push_back(x), after = x;
    }
    all->push_back(st.E0 + r.vehicle);
  }
  search->absent.clear();
  for (int o = 0; o < p.N; ++o) {
    if (!in[o]) search->absent.push_back(o);
  }
  search->missing = 0;
  for (const int o : search->absent) search->missing += p.miss[o];
}

// Rebuilds the search state from a plan that passed the check. False: not
// possible, the state must be thrown away.
inline bool TcImport(const TcSolution& s, TcSearch* search) {
  TcState& st = search->state;
  std::vector<int> all, back;
  TcLinkRoutes(s, true, search, &all);
  // Links between routes read E of the other side: start from zero there.
  for (const int x : all) st.n[x].E = std::max<int64_t>(st.n[x].E, 0);
  search->limits.Begin();
  if (!search->time.Forward(all, false)) return false;
  back.assign(all.rbegin(), all.rend());
  back.erase(std::remove_if(back.begin(), back.end(),
                            [&](int x) { return x >= st.S0; }),
             back.end());
  search->time.Backward(back);
  if (search->limits.any && !search->limits.Settle(all)) return false;
  st.Commit();
  return true;
}

}  // namespace operations_research::ils_tc

#endif  // TC_CONVERT_H_
