// What the routes outside a group leave of doors and hub stock.
#include <algorithm>
#include <utility>

#include "big_sub.h"

namespace operations_research::ils_tc {

namespace {
// Most used at one time by half open intervals {from, to, amount}.
struct Use {
  int64_t from, to, q;
};
int64_t Peak(const std::vector<Use>& uses) {
  std::vector<std::pair<int64_t, int64_t>> ev;
  for (const Use& u : uses) {
    if (u.from < u.to) ev.push_back({u.from, u.q}), ev.push_back({u.to, -u.q});
  }
  std::sort(ev.begin(), ev.end());
  int64_t sum = 0, most = 0;
  for (const auto& e : ev) most = std::max(most, sum += e.second);
  return most;
}

}  // namespace

bool BigSub::Limits(const BigPlan& plan) {
  const int L = real_.size(), D = f_.num_dims;
  data.docks.assign(L, 0);
  std::vector<Use> in, out;
  for (int i = 0; i < L; ++i) {
    const int l = real_[i];
    if (!dock_binds_[l]) continue;
    in.clear(), out.clear();
    for (const TcRoute& r : plan.routes) {
      for (const TcAct& a : r.acts) {
        if (a.loc != l) continue;
        const TcOrder& o = f_.orders[a.order];
        int64_t var = a.kind == kTcLoad ? o.var_load : o.var_deliver;
        for (const TcOrderHub& h : o.hubs) {
          if (f_.hubs[h.hub].loc != l) continue;
          if (a.kind == kTcDrop) var = h.var_drop;
          if (a.kind == kTcTake) var = h.var_take;
        }
        (inside_[r.vehicle] ? in : out).push_back({a.t, a.t + var, 1});
      }
    }
    const int64_t room = f_.docks[l] - Peak(out);
    if (Peak(in) > room) return false;
    data.docks[i] = static_cast<int>(room);
    if (room > 0) continue;
    if (!in.empty()) return false;
    for (size_t k = 0; k < types_.size(); ++k) data.allowed[k * L + i] = 0;
  }
  for (size_t j = 0; j < hubs_.size(); ++j) {
    const int h = hubs_[j];
    if (!hub_binds_[h]) continue;
    for (int d = 0; d < D; ++d) {
      in.clear(), out.clear();
      for (size_t o = 0; o < f_.orders.size(); ++o) {
        const BigAt &p = plan.at[4 * o + kTcDrop], &q = plan.at[4 * o + kTcTake];
        if (p.veh < 0) continue;
        for (const TcOrderHub& w : f_.orders[o].hubs) {
          if (w.hub != h) continue;
          bool here = false;
          for (const TcAct& a : plan.routes[p.veh].acts) {
            here |= a.order == static_cast<int>(o) && a.kind == kTcDrop &&
                    a.loc == f_.hubs[h].loc;
          }
          if (!here) continue;
          (order_[o] >= 0 ? in : out)
              .push_back({p.t, q.t + w.var_take, f_.quantity[o * D + d]});
        }
      }
      const int64_t room = f_.hub_cap[h * D + d] - Peak(out);
      if (Peak(in) > room) return false;
      data.hub_cap[j * D + d] = room;
    }
  }
  return true;
}
}  // namespace operations_research::ils_tc
