// The current plan of the whole problem, and a group of its routes.
#ifndef BIG_PLAN_H_
#define BIG_PLAN_H_

#include <cstdint>
#include <vector>

#include "tc_data.h"

namespace operations_research::ils_tc {

struct BigAt {  // where an action is
  int veh = -1;
  int64_t t = 0;
};

struct BigPlan {
  std::vector<TcRoute> routes;  // [vehicle]; acts empty: not used
  std::vector<uint8_t> absent;  // [order]
  std::vector<BigAt> at;        // [4 * order + kind]
  std::vector<int> load;        // [vehicle] number of actions / 2
  int64_t cost = 0;
  int left = 0;  // absent mandatory orders, not in `cost`

  void Init(const TcData& d) {
    routes.assign(d.vehicles.size(), {});
    absent.assign(d.orders.size(), 1);
    at.assign(4 * d.orders.size(), {});
    load.assign(d.vehicles.size(), 0);
    cost = 0, left = 0;
  }
  void Clear(int v) {
    for (const TcAct& a : routes[v].acts) at[4 * a.order + a.kind] = {};
    routes[v].acts.clear(), load[v] = 0;
  }
  void Set(TcRoute r) {
    const int v = r.vehicle;
    for (const TcAct& a : r.acts) at[4 * a.order + a.kind] = {v, a.t};
    load[v] = static_cast<int>(r.acts.size() / 2);
    routes[v] = std::move(r);
  }
  TcSolution Export() const {
    TcSolution s;
    s.cost = cost;
    for (const TcRoute& r : routes) {
      if (!r.acts.empty()) s.routes.push_back(r);
    }
    for (size_t o = 0; o < absent.size(); ++o) {
      if (absent[o]) s.dropped.push_back(static_cast<int>(o));
    }
    return s;
  }
  void Import(const TcData& d, const TcSolution& s) {
    Init(d);
    for (const TcRoute& r : s.routes) Set(r);
    for (const TcRoute& r : s.routes) {
      for (const TcAct& a : r.acts) absent[a.order] = 0;
    }
    for (size_t o = 0; o < absent.size(); ++o) {
      left += absent[o] && d.orders[o].mandatory;
    }
    cost = s.cost;
  }
};

struct BigGroup {
  std::vector<int> used, empty;  // vehicles
  std::vector<int> absent;       // orders left out that may come in
  int method = 0;
  int orders = 0;
};

}  // namespace operations_research::ils_tc

#endif  // BIG_PLAN_H_
