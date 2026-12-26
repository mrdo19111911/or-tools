// Entry point of the 2E-VRP search. See tc_data.h for the data.
#ifndef TC_SOLVE_H_
#define TC_SOLVE_H_

#include <chrono>
#include <cstdint>
#include <functional>
#include <string>

#include "tc_data.h"

namespace operations_research::ils_tc {

// Gets the better plans while the search runs, on its thread, at most one at a
// time. Their cost may be an estimate, as that given to `poll`; none leaves out
// a mandatory order.
struct TcSink {
  using Clock = std::chrono::steady_clock;
  std::function<bool(const TcSolution&)> take;  // false: stop the search
  int64_t below = INT64_MAX;                    // only plans that cost less
  Clock::time_point next{};                     // none before this
  bool ended = false;                           // take returned false

  // Returns false to stop. `plan()` makes the TcSolution.
  template <class Plan>
  bool Tell(int64_t cost, const Plan& plan) {
    if (cost >= below || Clock::now() < next) return true;
    below = cost;
    if (!take(plan())) ended = true;
    return !ended;
  }
};

struct TcParams {
  double seconds = 1.0;   // wall clock limit
  uint64_t seed = 1;
  // > 0: stop after this many iterations. The result then depends only on the
  // data, the seed and max_iters, provided `seconds` is not reached first.
  int64_t max_iters = 0;
  bool use_hubs = true;   // false: direct deliveries only
  TcSink* sink = nullptr;  // may be nullptr
  bool log = false;       // progress on stderr
};

// Names of the constraints present in `data` that the search does not handle,
// separated by ", "; empty if none. At present everything is handled.
std::string TcUnsupported(const TcData& data);

// Inconsistent sizes or indices, values too large; empty if fine.
std::string TcInvalid(const TcData& data);

// `start` may be nullptr or unusable: the search builds its own first solution.
// `poll(best cost, iterations)` is called about every 10 ms (may be empty);
// also while the first plan is built; returning false stops the search. best is
// INT64_MAX while no complete plan is known; with TcVehicle::time_cost and more
// than 12 orders it is an estimate of the pay, the returned cost is exact. The
// returned solution always satisfies TcVerify.
TcSolution TcSolve(const TcData& data, const TcParams& params,
                   const TcSolution* start,
                   const std::function<bool(int64_t best, int64_t iters)>& poll);

// Times for the routes of *s, of which only the order of the actions is used.
// False: none found within `seconds`, *s is as before.
bool TcRetime(const TcData& data, double seconds, TcSolution* s);

// Recomputes everything from the data: empty if `s` is feasible and `s.cost`
// is right, else the first error.
std::string TcVerify(const TcData& data, const TcSolution& s);

}  // namespace operations_research::ils_tc

#endif  // TC_SOLVE_H_
