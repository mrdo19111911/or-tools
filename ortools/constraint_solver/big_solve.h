// Large 2E-VRP: improves one group of routes at a time as a small problem of
// its own and puts the result back. Same contract as TcSolve (tc_solve.h).
#ifndef BIG_SOLVE_H_
#define BIG_SOLVE_H_

#include <cstdint>
#include <functional>

#include "tc_data.h"
#include "tc_solve.h"

namespace operations_research::ils_tc {

struct BigOptions {
  int min_orders = 300;   // fewer: plain TcSolve
  int target = 60;        // orders in one group, about
  double first = 0.1;     // share of the budget spent on the whole problem
  double first_hub = 0.35; // the same if hubs may be used, or more: see FirstShare
  double heat = 0.05;     // first temperature, in mean steps uphill
  double sweep = 25;      // steps per order each time a group is taken
  double hub_try = 0.05;   // share of the work with hubs open while no plan has one
  double whole = 0.5;      // share of the work on the whole problem afterwards
  double whole_sweep = 4;  // steps per order each time it is taken
  double fewer = 0.1;      // share of the steps that try to save a vehicle; if
                           // hubs carry much it starts at 0.5 and adapts
  bool cut = true;        // may freeze a transfer with a route outside
  int threads = 1;        // > 1: that many disjoint groups at a time
};

TcSolution TcSolveBig(const TcData& data, const TcParams& params,
                      const TcSolution* start,
                      const std::function<bool(int64_t, int64_t)>& poll);
TcSolution TcSolveBig(const TcData& data, const TcParams& params,
                      const BigOptions& options, const TcSolution* start,
                      const std::function<bool(int64_t, int64_t)>& poll);

}  // namespace operations_research::ils_tc

#endif  // BIG_SOLVE_H_
