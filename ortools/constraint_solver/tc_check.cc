// Is the data well formed, and does the search know all of it?
#include <algorithm>
#include <map>
#include <string>
#include <vector>

#include "tc_solve.h"

namespace operations_research::ils_tc {

constexpr int64_t kArc = int64_t{1} << 30, kTime = int64_t{1} << 40;
constexpr int64_t kCost = int64_t{1} << 42;

static bool In(int64_t x, size_t n) { return x >= 0 && x < static_cast<int64_t>(n); }
static bool Small(int64_t x, int64_t most) { return x >= 0 && x <= most; }

std::string TcUnsupported(const TcData&) {
  return "";  // everything TcData can say is handled
}

// Could the cost of a plan that leaves all orders out come near 2^60? See
// TcPrep::big for what a mandatory order counts.
static bool TooDear(const TcData& d) {
  double big = 1, out = 0, arc = 0;
  for (const TcVehicle& v : d.vehicles) {
    const double day = static_cast<double>(v.shift_hi + v.ot_max - v.shift_lo);
    big += static_cast<double>(v.fixed_cost) + static_cast<double>(v.ot_cost) * v.ot_max +
           static_cast<double>(v.time_cost) * day;
  }
  for (const auto* all : {&d.mats, &d.rows}) {
    for (const auto& m : *all) {
      for (const int64_t x : m) arc = std::max(arc, static_cast<double>(x));
    }
  }
  for (const TcVehicle& v : d.vehicles) {
    if (v.time_cost > 0) arc = 0x1p30;
  }
  big += arc * (4.0 * d.orders.size() + 2.0 * d.vehicles.size() + 2);
  double num = 0;
  for (const TcOrder& o : d.orders) {
    o.mandatory ? num += 1 : out += static_cast<double>(o.penalty);
  }
  return (big + out) * num + out + big > 0x1p59;
}

// Locations that share doors, hubs that share room.
static std::string Groups(const TcData& d) {
  const size_t L = d.num_locs, H = d.hubs.size(), D = d.num_dims;
  if ((!d.dock_group.empty() && d.dock_group.size() != L) ||
      (!d.dock_hold.empty() && d.dock_hold.size() != L) ||
      (!d.stock_group.empty() && d.stock_group.size() != H)) {
    return "dock_group, dock_hold or stock_group: size";
  }
  std::map<int, size_t> first;
  for (size_t l = 0; l < d.dock_group.size(); ++l) {
    if (d.dock_group[l] < 0) continue;
    const size_t a = first.try_emplace(d.dock_group[l], l).first->second;
    if (d.docks[a] != d.docks[l]) return "dock_group: docks differ";
  }
  first.clear();
  for (size_t h = 0; h < d.stock_group.size(); ++h) {
    if (d.stock_group[h] < 0) continue;
    if (!d.hubs[h].storage || !d.hubs[h].has_cap) return "stock_group: hub without a limit";
    const size_t a = first.try_emplace(d.stock_group[h], h).first->second;
    if (!std::equal(d.hub_cap.data() + a * D, d.hub_cap.data() + (a + 1) * D,
                    d.hub_cap.data() + h * D)) {
      return "stock_group: hub_cap differs";
    }
  }
  return "";
}

static std::string Sizes(const TcData& d) {
  const size_t L = d.num_locs, D = d.num_dims, K = d.types.size();
  const size_t V = d.vehicles.size(), N = d.orders.size(), H = d.hubs.size();
  if (d.capacity.size() != V * D || d.quantity.size() != N * D) return "loads: size";
  if (d.hub_cap.size() != H * D) return "hub_cap: size";
  if (d.win_begin.size() != K * L + 1 || d.win_begin[0] != 0 ||
      d.win_begin.back() != static_cast<int>(d.win.size())) {
    return "time windows";
  }
  if (d.allowed.size() != K * L || d.docks.size() != L) return "allowed or docks: size";
  return Groups(d);
}

static std::string Windows(const TcData& d) {
  for (size_t i = 0; i + 1 < d.win_begin.size(); ++i) {
    if (d.win_begin[i] > d.win_begin[i + 1]) return "time windows";
    for (int w = d.win_begin[i]; w < d.win_begin[i + 1]; ++w) {
      if (!Small(d.win[w].lo, kTime) || !Small(d.win[w].hi, kTime) ||
          (w > d.win_begin[i] && d.win[w].lo < d.win[w - 1].lo)) {
        return "time windows";
      }
    }
  }
  return "";
}

static std::string Arcs(const TcData& d) {
  const size_t L = d.num_locs;
  for (const auto& m : d.mats) {
    if (m.size() != L * L) return "matrix: size";
    for (size_t i = 0; i < m.size(); ++i) {
      if (!Small(m[i], kArc) || (i % (L + 1) == 0 && m[i] != 0)) {
        return "matrix: negative, too large, or diagonal not 0";
      }
    }
  }
  for (const auto& r : d.rows) {
    if (r.size() != L) return "rows: size";
    for (const int64_t x : r) {
      if (!Small(x, kArc)) return "rows: negative or too large";
    }
  }
  for (const TcType& k : d.types) {
    if (!In(k.cost_mat, d.mats.size()) || !In(k.time_mat, d.mats.size())) {
      return "vehicle type: matrix";
    }
  }
  return "";
}

// Cost arcs that hold the pay by the hour must stay small.
static bool BadPay(const TcData& d, const TcVehicle& v) {
  const int64_t day = v.shift_hi + v.ot_max - v.shift_lo;
  if (day > kCost / v.time_cost) return true;
  auto dear = [&](const std::vector<int64_t>& c,
                  const std::vector<int64_t>& t) {
    for (size_t i = 0; i < c.size(); ++i) {
      if (t[i] > (kArc - c[i]) / v.time_cost) return true;
    }
    return false;
  };
  const TcType& k = d.types[v.type];
  const bool old = &v != d.vehicles.data() && (&v)[-1].type == v.type &&
                   (&v)[-1].time_cost == v.time_cost;  // seen already
  return (!old && dear(d.mats[k.cost_mat], d.mats[k.time_mat])) ||
         dear(d.rows[v.first_cost], d.rows[v.first_time]) ||
         dear(d.rows[v.last_cost], d.rows[v.last_time]);
}

static std::string Vehicles(const TcData& d) {
  for (const TcVehicle& v : d.vehicles) {
    for (const int r : {v.first_cost, v.first_time, v.last_cost, v.last_time}) {
      if (!In(r, d.rows.size())) return "vehicle: row";
    }
    if (!In(v.type, d.types.size()) || !Small(v.fixed_cost, kCost) ||
        !Small(v.time_cost, kCost) || !Small(v.shift_lo, kTime) ||
        !Small(v.shift_hi, kTime) || !Small(v.ot_max, kTime) ||
        !Small(v.ot_cost, kArc) || !Small(v.brk_dur, kTime) ||
        !Small(v.brk_lo, kTime) || !Small(v.brk_hi, kTime)) {
      return "vehicle: value out of range";
    }
    if (v.shift_lo > v.shift_hi || v.leave_hi < v.shift_lo || v.slack_start < 0) {
      return "vehicle: shift";
    }
    if (v.has_break && v.brk_lo > v.brk_hi) return "vehicle: break";
    if (v.ot_cost > 0 && v.ot_max > kCost / v.ot_cost) return "vehicle: overtime cost";
    if (v.time_cost > 0 && BadPay(d, v)) return "vehicle: time cost";
  }
  return "";
}

static std::string HubsAndLoads(const TcData& d) {
  const size_t L = d.num_locs;
  std::vector<uint8_t> taken(L, 0);
  for (const TcHub& h : d.hubs) {
    if (!In(h.loc, L) || (h.has_cap && h.storage && taken[h.loc]++)) {
      return "hub: location, or a second limited storage there";
    }
  }
  for (const auto* q : {&d.capacity, &d.quantity, &d.hub_cap}) {
    for (const int64_t x : *q) {
      if (!Small(x, kTime)) return "loads: negative or too large";
    }
  }
  return "";
}

static std::string Orders(const TcData& d) {
  const size_t L = d.num_locs, H = d.hubs.size();
  for (const TcOrder& o : d.orders) {
    if (!In(o.depot, L) || !In(o.customer, L) || o.depot == o.customer ||
        !Small(o.penalty, kCost) || !Small(o.var_load, kArc) ||
        !Small(o.var_deliver, kArc) || o.slack_load < 0 || o.slack_deliver < 0) {
      return "order: value out of range";
    }
    for (const TcOrderHub& x : o.hubs) {
      if (!In(x.hub, H) || !Small(x.var_drop, kArc) ||
          !Small(x.var_take, kArc) || x.slack_drop < 0 || x.slack_take < 0 ||
          !Small(x.buffer, kTime)) {
        return "order: hub";
      }
      const TcHub& h = d.hubs[x.hub];
      if (h.loc == o.depot || h.loc == o.customer) return "order: hub";
      for (const TcOrderHub* y = o.hubs.data(); y != &x; ++y) {
        if (d.hubs[y->hub].loc == h.loc) return "order: two hubs at one location";
      }
      if (!h.storage && x.var_drop != x.var_take) {
        return "direct transfer: both works must be equally long";
      }
    }
  }
  return "";
}

std::string TcInvalid(const TcData& d) {
  for (auto* const check : {Sizes, Windows, Arcs, Vehicles, HubsAndLoads, Orders}) {
    if (std::string e = check(d); !e.empty()) return e;
  }
  return TooDear(d) ? "costs: the sum of all penalties is too large" : "";
}
}  // namespace operations_research::ils_tc
