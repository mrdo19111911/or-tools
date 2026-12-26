// Independent check of a solution against TcData: shares no code or table with
// the search.
#include <algorithm>
#include <string>
#include <tuple>
#include <vector>

#include "tc_solve.h"

namespace operations_research::ils_tc {

namespace {

using Str = std::string;

struct Seen {
  int veh = -1, pos = -1, loc = -1;
  int64_t t = 0, var = 0;
};
struct Use {  // quantity held during [from, to)
  int64_t from, to, q;
};

bool Over(const std::vector<Use>& uses, int64_t most) {
  std::vector<std::pair<int64_t, int64_t>> ev;
  for (const Use& u : uses) {
    if (u.from < u.to) ev.push_back({u.from, u.q}), ev.push_back({u.to, -u.q});
  }
  std::sort(ev.begin(), ev.end());  // releases first at equal times
  int64_t sum = 0;
  for (const auto& [t, q] : ev) {
    if ((sum += q) > most) return true;
  }
  return false;
}

const TcOrderHub* HubAt(const TcData& d, int order, int loc) {
  for (const TcOrderHub& h : d.orders[order].hubs) {
    if (d.hubs[h.hub].loc == loc) return &h;
  }
  return nullptr;
}

Str CheckRoute(const TcData& d, const TcRoute& r, std::vector<Seen>* seen,
               int64_t* cost) {
  const size_t L = d.num_locs, D = d.num_dims;
  const TcVehicle& v = d.vehicles[r.vehicle];
  const TcType& k = d.types[v.type];
  const Str name = "vehicle " + std::to_string(r.vehicle);
  if (r.has_break != v.has_break) return "BREAK: " + name;
  if (v.has_break && (r.brk < v.brk_lo || r.brk > v.brk_hi)) {
    return "BREAK: " + name + " out of range";
  }
  constexpr int64_t kLast = int64_t{1} << 41;  // no sum below can overflow
  for (const TcAct& a : r.acts) {
    if (a.t < 0 || a.t > kLast) return "TIME: " + name;
  }
  if (r.leave < v.shift_lo || r.leave > v.leave_hi || r.arrive > v.shift_hi + v.ot_max) {
    return "SHIFT: " + name;
  }
  *cost += v.fixed_cost + v.time_cost * (r.arrive - r.leave) +
           v.ot_cost * std::max<int64_t>(0, r.arrive - v.shift_hi);
  std::vector<int64_t> load(D, 0);
  const int64_t brk_end = r.brk + v.brk_dur;
  bool rested = !v.has_break || brk_end <= r.leave || r.brk >= r.arrive;
  int64_t done = r.leave, wait = v.slack_start;  // allowed after the last action
  int at = -1;
  for (size_t i = 0; i <= r.acts.size(); ++i) {
    int64_t need, arc, t, var = 0, next_wait = kTcNoLimit;
    const Str where = name + " action " + std::to_string(i);
    if (i == r.acts.size()) {
      need = d.rows[v.last_time][at], arc = d.rows[v.last_cost][at];
      t = r.arrive;
    } else {
      const TcAct& a = r.acts[i];
      if (a.order < 0 || a.order >= static_cast<int>(d.orders.size()) ||
          a.kind < 0 || a.kind > 3) {
        return "FORM: " + where;
      }
      const TcOrder& o = d.orders[a.order];
      const TcOrderHub* h = nullptr;
      if (a.kind == kTcLoad || a.kind == kTcDeliver) {
        var = a.kind == kTcLoad ? o.var_load : o.var_deliver;
        next_wait = a.kind == kTcLoad ? o.slack_load : o.slack_deliver;
        if (a.loc != (a.kind == kTcLoad ? o.depot : o.customer)) {
          return "ORDER: " + where;
        }
      } else {
        h = HubAt(d, a.order, a.loc);
        if (h == nullptr) return "ORDER: " + where + " hub not allowed";
        var = a.kind == kTcDrop ? h->var_drop : h->var_take;
        next_wait = a.kind == kTcDrop ? h->slack_drop : h->slack_take;
      }
      const size_t key = v.type * L + a.loc;
      if (!d.allowed[key]) return "TYPE: " + where;
      need = at < 0 ? d.rows[v.first_time][a.loc]
                    : d.mats[k.time_mat][at * L + a.loc];
      arc = at < 0 ? d.rows[v.first_cost][a.loc]
                   : d.mats[k.cost_mat][at * L + a.loc];
      t = a.t;
      bool open = false;
      for (int w = d.win_begin[key]; w < d.win_begin[key + 1]; ++w) {
        open |= d.win[w].lo <= t && t + var <= d.win[w].hi;
      }
      if (!open) return "WINDOW: " + where;
      const int sign = a.kind == kTcLoad || a.kind == kTcTake ? 1 : -1;
      for (size_t j = 0; j < D; ++j) {
        load[j] += sign * d.quantity[a.order * D + j];
        if (load[j] < 0 || load[j] > d.capacity[r.vehicle * D + j]) {
          return "LOAD: " + where;
        }
      }
      Seen& s = (*seen)[4 * a.order + a.kind];
      if (s.veh >= 0) return "ORDER: " + where + " twice";
      s = {r.vehicle, static_cast<int>(i), a.loc, t, var};
      at = a.loc;
    }
    *cost += arc;
    const int64_t way = need;
    if (v.has_break && done <= r.brk && brk_end <= t) {
      rested = true, need += v.brk_dur;
    }
    if (t < done + need) return "TIME: " + where;
    if (t - done - way > wait) return "WAIT: " + where;
    done = t + var, wait = next_wait;
  }
  return rested ? "" : "BREAK: " + name + " during work";
}

Str CheckOrder(const TcData& d, int o, const Seen* s) {
  const Str name = " order " + std::to_string(o);
  const Seen &p = s[kTcLoad], &u = s[kTcDrop], &l = s[kTcTake],
             &q = s[kTcDeliver];
  if (p.veh < 0 || q.veh < 0 || (u.veh < 0) != (l.veh < 0)) return "ORDER:" + name;
  if (u.veh < 0) {
    if (!d.orders[o].direct) return "DIRECT:" + name + " must use a hub";
    return p.veh == q.veh && p.pos < q.pos ? "" : "PAIR:" + name;
  }
  if (p.veh != u.veh || p.pos > u.pos || l.veh != q.veh || l.pos > q.pos ||
      u.loc != l.loc) {
    return "PAIR:" + name;
  }
  const TcHub& h = d.hubs[HubAt(d, o, u.loc)->hub];
  if (!h.storage) {
    return u.t == l.t && u.veh != l.veh ? "" : "SYNC:" + name;
  }
  if (l.t < u.t + u.var + HubAt(d, o, u.loc)->buffer) return "BUFFER:" + name;
  return u.veh == l.veh && u.pos > l.pos ? "SEQUENCE:" + name : "";
}

// The first of the group i belongs to, or i.
int Leader(const std::vector<int>& group, int i) {
  if (group.empty() || group[i] < 0) return i;
  return std::find(group.begin(), group.end(), group[i]) - group.begin();
}

// Adds the uses of doors by one route: [leader] of the location.
void Doors(const TcData& d, const TcRoute& r, std::vector<std::vector<Use>>* out) {
  int last = -1;  // leader where the route holds a door
  for (const TcAct& a : r.acts) {
    const TcOrder& o = d.orders[a.order];
    int64_t var = a.kind == kTcLoad ? o.var_load : o.var_deliver;
    if (a.kind == kTcDrop) var = HubAt(d, a.order, a.loc)->var_drop;
    if (a.kind == kTcTake) var = HubAt(d, a.order, a.loc)->var_take;
    const int at = Leader(d.dock_group, a.loc);
    const bool hold = !d.dock_hold.empty() && d.dock_hold[a.loc];
    if (hold && last == at) {
      (*out)[at].back().to = a.t + var;
    } else {
      (*out)[at].push_back({a.t, a.t + var, 1});
    }
    last = hold ? at : -1;
  }
}

}  // namespace

std::string TcVerify(const TcData& d, const TcSolution& s) {
  const size_t N = d.orders.size(), D = d.num_dims;
  std::vector<Seen> seen(4 * N);
  std::vector<uint8_t> used(d.vehicles.size(), 0), out(N, 0);
  int64_t cost = 0;
  for (const TcRoute& r : s.routes) {
    if (r.vehicle < 0 || r.vehicle >= static_cast<int>(used.size()) ||
        used[r.vehicle]++ || r.acts.empty()) {
      return "FORM: vehicle " + std::to_string(r.vehicle);
    }
    const Str e = CheckRoute(d, r, &seen, &cost);
    if (!e.empty()) return e;
  }
  for (const int o : s.dropped) {
    if (o < 0 || o >= static_cast<int>(N) || out[o]++) return "DROPPED: list";
  }
  std::vector<std::vector<Use>> stock(d.hubs.size() * D), docks(d.num_locs);
  for (const TcRoute& r : s.routes) Doors(d, r, &docks);
  for (size_t o = 0; o < N; ++o) {
    const Seen* a = &seen[4 * o];
    const bool gone = a[0].veh < 0 && a[1].veh < 0 && a[2].veh < 0 && a[3].veh < 0;
    if (gone != (out[o] != 0)) return "DROPPED: order " + std::to_string(o);
    if (gone) {
      if (d.orders[o].mandatory) return "DROPPED: mandatory " + std::to_string(o);
      cost += d.orders[o].penalty;
      continue;
    }
    const Str e = CheckOrder(d, o, a);
    if (!e.empty()) return e;
    if (a[kTcDrop].veh < 0) continue;
    const int h = Leader(d.stock_group, HubAt(d, o, a[kTcDrop].loc)->hub);
    for (size_t j = 0; j < D && d.hubs[h].has_cap; ++j) {
      stock[h * D + j].push_back({a[kTcDrop].t, a[kTcTake].t + a[kTcTake].var,
                                  d.quantity[o * D + j]});
    }
  }
  for (size_t i = 0; i < stock.size(); ++i) {
    if (!stock[i].empty() && Over(stock[i], d.hub_cap[i])) return "STORAGE: hub";
  }
  for (int l = 0; l < d.num_locs; ++l) {
    if (d.docks[l] > 0 && Over(docks[l], d.docks[l])) return "DOORS: location";
  }
  if (cost != s.cost) {
    return "COST: stated " + std::to_string(s.cost) + ", should be " +
           std::to_string(cost);
  }
  return "";
}
}  // namespace operations_research::ils_tc
