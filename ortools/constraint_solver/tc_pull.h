// Limits on waiting (slack_max). An action whose vehicle would then wait too
// long begins later: a floor (TcNode::floor) pulls it towards the next one. The
// result is the least schedule with all limits kept, if there is one for the
// present routes and places of the breaks. F does not know the limits and stays
// an upper bound.
#ifndef TC_PULL_H_
#define TC_PULL_H_

#include <cstdint>
#include <vector>

#include "tc_state.h"
#include "tc_time.h"

namespace operations_research::ils_tc {

class TcPull {
 public:
  TcPull(TcState* state, TcTime* time)
      : s_(*state), t_(*time), slack_(state->p.slack) {}

  // Looks at the nodes of `moved` from *done on, to which TcTime::Forward adds
  // those it changes. False: no schedule; `stuck` is an action that cannot wait
  // long enough nor begin later.
  bool Run(std::vector<int>* moved, size_t* done) {
    const size_t most = 60 * s_.n.size() + moved->size();
    for (; *done < moved->size(); ++*done) {
      const int x = (*moved)[*done];
      if (s_.n[x].veh < 0 || s_.nact[s_.n[x].veh] == 0) continue;
      if (*done > most) return stuck = -1, false;
      if ((x < s_.S0 || x >= s_.E0) && !Check(s_.n[x].prev)) return false;
      if (!Check(x)) return false;
      if (x < s_.S0 && s_.n[x].sync &&  // Forward tells of one side only
          (!Check(s_.n[s_.n[x].mate].prev) || !Check(s_.n[x].mate))) {
        return false;
      }
    }
    return true;
  }

  // Are all limits kept at present?
  bool Fine() const {
    for (int x = 0; x < s_.S0; ++x) {
      if (s_.n[x].veh >= 0 && Least(x) > s_.n[x].E) return false;
    }
    return true;
  }

  int stuck = -1;

 private:
  // Earliest begin of x that keeps its wait within the limit.
  int64_t Least(int x) const {
    const TcNode& a = s_.n[x];
    const TcNode& b = s_.n[a.next];
    const int64_t hop =
        s_.p.time[a.veh][static_cast<size_t>(a.loc) * s_.p.W + b.loc];
    return b.E - hop - a.var - slack_.After(x, a.loc);
  }
  bool Check(int x) {
    if (x >= s_.S0) return true;  // from the start point it may wait
    const TcNode& a = s_.n[x];
    const int64_t least = Least(x);
    if (least <= a.E) return true;
    stuck = x;
    for (const int y : {x, a.sync ? a.mate : x}) {
      s_.Touch(y);
      s_.n[y].floor = least;
    }
    one_.assign(1, x);
    return t_.Forward(one_, true);
  }

  TcState& s_;
  TcTime& t_;
  const TcSlack& slack_;
  std::vector<int> one_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_PULL_H_
