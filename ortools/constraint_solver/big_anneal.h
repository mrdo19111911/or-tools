// Some steps of the search of TcSolve on one problem, at given temperatures.
// The only file (with big_anneal.cc) that knows the inside of the search.
#ifndef BIG_ANNEAL_H_
#define BIG_ANNEAL_H_

#include <cstdint>
#include <functional>
#include <memory>

#include "tc_data.h"

namespace operations_research::ils_tc {

struct BigLeg {
  double t0 = 0, t1 = 0;  // temperature, first and last step
  int64_t steps = 0;
  uint64_t seed = 1;
  bool hubs = false;
  double part = 0;     // share of the whole search that is over
  bool probe = false;  // hubs may be of use though no plan has one yet
  double fewer = 0.5;  // share of the steps that try to save a vehicle
  bool adapt = true;   // ... goes up and down with its success
};

struct BigLegResult {
  bool ok = false;         // false: the start could not be read
  TcSolution last, best;   // cost without the penalty of mandatory orders ...
  int left_last = 0, left_best = 0;  // ... of which so many are left out
  int64_t cost_in = 0;     // of the start, same rule
  int left_in = 0;
  int64_t iters = 0;
  double up = 0;           // sum and number of the changes uphill
  int64_t num_up = 0;
  double fewer = 0;        // the share after the leg
};

struct BigTables;

// `stop` is asked every few steps. `tables`: those of `data` if at hand.
BigLegResult BigAnneal(const TcData& data, const TcSolution& start,
                       const BigLeg& leg, const std::function<bool()>& stop,
                       BigTables* tables = nullptr);
// What is derived once from a problem that is searched many times.
std::shared_ptr<BigTables> BigMakeTables(const TcData& data);

}  // namespace operations_research::ils_tc

#endif  // BIG_ANNEAL_H_
