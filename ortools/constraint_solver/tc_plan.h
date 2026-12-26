#ifndef TC_PLAN_H_
#define TC_PLAN_H_

#include <cstdint>
#include <vector>

#include "tc_state.h"
#include "tc_limits.h"

namespace operations_research::ils_tc {

// A complete copy of a plan.
struct TcPlan {
  std::vector<TcNode> n;
  std::vector<int64_t> load;
  std::vector<int> nact, absent;
  int64_t cost = 0, total = kTcInf;
  TcTimes times;  // empty: every action as early as possible
};

}  // namespace operations_research::ils_tc

#endif  // TC_PLAN_H_
