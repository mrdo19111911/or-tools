// Data and solution of the two-echelon VRP with transfers at hubs (2E-VRP).
// Plain arrays, no OR-Tools dependency.
//
// Every order goes from its depot to its customer, either in one vehicle (load,
// deliver) or in two (load, drop at a hub; take there, deliver). At a hub with
// storage the take comes later than the drop; at one without, both vehicles
// work at the same moment. A vehicle leaves its start point, does its actions
// one after the other, and comes to its end point, all within its shift. Orders
// may be left out for a penalty. Capacities, windows, allowed vehicle types,
// doors, room at hubs, breaks, overtime: at the fields below.
//
// Reading guide for whoever fills TcData (JSON reader, RoutingModel matcher):
// - A *location* is a depot, hub or customer: 0..num_locs-1. Start and end
//   points of vehicles are NOT locations: they are rows (see TcVehicle).
// - `t` of an action is the moment the work itself begins, after the setup time
//   `fixed` of the stop. So `fixed` never appears on its own here:
//     time matrix [i][j] = travel(i, j) + fixed(j),  0 on the diagonal;
//     window [lo, hi]    = [open + fixed, close]:  lo <= t, t + var <= hi.
// - cost matrix [i][j] = arc cost(i, j) + stop_cost(j), 0 on the diagonal.
//   Two consecutive actions at one location are one stop: arc 0, time 0.
#ifndef TC_DATA_H_
#define TC_DATA_H_

#include <cstdint>
#include <string>
#include <vector>

namespace operations_research::ils_tc {

// No limit for the fields slack_*.
constexpr int64_t kTcNoLimit = int64_t{1} << 60;

constexpr int64_t kTcNever = int64_t{1} << 29;  // an arc nobody can use

struct TcWindow {
  int64_t lo = 0;  // first allowed t (open + fixed)
  int64_t hi = 0;  // last allowed t + var (close)
};

struct TcType {     // vehicle type: which matrices it uses
  int cost_mat = 0;  // index in TcData::mats, num_locs^2 values
  int time_mat = 0;
};

struct TcVehicle {
  int type = 0;
  // Rows of num_locs values, indices in TcData::rows.
  // first_*[j]: start -> j, WITH fixed(j) / stop_cost(j), also when the start is
  // at j. last_*[i]: i -> end, without any fixed or stop cost.
  int first_cost = 0, first_time = 0, last_cost = 0, last_time = 0;
  int64_t fixed_cost = 0;  // paid once if the vehicle is used
  int64_t time_cost = 0;   // per second of (arrive - leave)
  int64_t shift_lo = 0, shift_hi = 0;
  int64_t ot_max = 0;   // the vehicle may arrive until shift_hi + ot_max
  int64_t ot_cost = 0;  // per second after shift_hi
  bool has_break = false;
  int64_t brk_dur = 0, brk_lo = 0, brk_hi = 0;  // begin of the break in [lo, hi]
  int64_t leave_hi = kTcNoLimit;  // it must be on its way by then
  // Longest wait between leaving and the first action, as TcOrder::slack_load.
  int64_t slack_start = kTcNoLimit;
};

struct TcHub {
  int loc = 0;
  bool storage = false;  // false: direct transfer, t(take) == t(drop)
  bool has_cap = false;  // storage with a limited stock; one such per location
};

struct TcOrderHub {  // one hub an order may use
  int hub = 0;       // index in TcData::hubs; no two at one location
  int64_t var_drop = 0, var_take = 0;
  int64_t slack_drop = kTcNoLimit, slack_take = kTcNoLimit;  // see TcOrder
  int64_t buffer = 0;  // storage: t(take) >= t(drop) + var_drop + buffer
};

struct TcOrder {
  int depot = 0, customer = 0;  // locations
  int64_t penalty = 0;
  bool mandatory = false;
  int64_t var_load = 0, var_deliver = 0;
  std::vector<TcOrderHub> hubs;  // allowed hubs; empty: direct only
  // Longest wait after an action, as slack_max in OR-Tools:
  //   t(next) - (t + var) - time matrix(loc, next loc) <= slack,
  // next being the next action or the arrival at the end point. A break
  // between the two is part of the wait. 0 is a limit too.
  int64_t slack_load = kTcNoLimit, slack_deliver = kTcNoLimit;
  bool direct = true;  // false: only by way of a hub
};

struct TcData {
  int num_locs = 0;
  int num_dims = 0;
  std::vector<TcType> types;
  std::vector<TcVehicle> vehicles;
  std::vector<TcHub> hubs;
  std::vector<TcOrder> orders;

  std::vector<std::vector<int64_t>> mats;  // num_locs * num_locs each
  std::vector<std::vector<int64_t>> rows;  // num_locs each

  std::vector<int64_t> capacity;  // [vehicle * num_dims + d]
  std::vector<int64_t> quantity;  // [order * num_dims + d], >= 0
  std::vector<int64_t> hub_cap;   // [hub * num_dims + d], used if has_cap

  // Windows of location l for vehicle type k: win[win_begin[k * num_locs + l]
  // .. win_begin[k * num_locs + l + 1]), sorted, disjoint. Empty: never open.
  std::vector<int> win_begin;  // types * num_locs + 1 values
  std::vector<TcWindow> win;
  std::vector<uint8_t> allowed;  // [type * num_locs + loc]
  std::vector<int> docks;        // [loc], 0: no limit

  // For one real place that is several locations here. Each may stay empty.
  // Locations of one group >= 0 share their doors, of which each states the
  // same number; -1: on its own. Hubs of one group share their room likewise.
  std::vector<int> dock_group;   // [loc]
  std::vector<int> stock_group;  // [hub]
  // 1: a vehicle keeps its door from the begin of its first work of a stop to
  // the end of the last one, waiting included. 0: only while it works. A stop:
  // actions one after the other at one location, or at some of one dock group.
  std::vector<uint8_t> dock_hold;  // [loc]
};

enum TcKind : int { kTcLoad = 0, kTcDrop = 1, kTcTake = 2, kTcDeliver = 3 };

struct TcAct {
  int kind = 0;  // TcKind
  int order = 0;
  int loc = 0;
  int64_t t = 0;  // begin of the work
};

struct TcRoute {
  int vehicle = 0;
  int64_t leave = 0;   // from the start point
  int64_t arrive = 0;  // at the end point
  bool has_break = false;
  int64_t brk = 0;     // begin of the break
  // Number of actions before the break, -1 if none. 0: before the first action;
  // acts.size(): after the last one.
  // Output only; a start solution is read from `brk`.
  int brk_pos = -1;
  std::vector<TcAct> acts;
};

struct TcSolution {
  // "ok"; "unsupported: <names>"; "no solution: ..." (a mandatory order is
  // left over: routes hold the best partial plan, do not use as an answer);
  // "invalid data: ...". routes and cost are an answer only if status == "ok".
  std::string status;
  int64_t cost = 0;  // from the arrays above, penalties included
  int64_t iters = 0;
  double seconds = 0;
  std::vector<TcRoute> routes;  // used vehicles only
  std::vector<int> dropped;
};

}  // namespace operations_research::ils_tc

#endif  // TC_DATA_H_
