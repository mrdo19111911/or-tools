// Where an action takes its turn among the others of a stop at a hub.
#ifndef TC_TURN_H_
#define TC_TURN_H_

#include <cstdint>

#include "tc_state.h"

namespace operations_research::ils_tc {

// Last node of the stop beginning at `first` with E <= t, or the node before
// the stop.
inline int TcBefore(const TcState& s, int first, int64_t t) {
  int x = first;
  const int loc = s.n[first].loc;
  while (s.n[x].loc == loc && s.n[x].E <= t) x = s.n[x].next;
  return s.n[x].prev;
}
// The last of the drops the stop begins with, or the node before the stop.
inline int TcLastDrop(const TcState& s, int first) {
  int x = first;
  const int loc = s.n[first].loc;
  while (s.n[x].loc == loc && (x & 3) == kTcDrop) x = s.n[x].next;
  return s.n[x].prev;
}
// Time of the last transfer between this stop and vehicle v, -1 if none.
inline int64_t TcLastMeeting(const TcState& s, int first, int v) {
  int64_t t = -1;
  const int loc = s.n[first].loc;
  for (int x = first; s.n[x].loc == loc; x = s.n[x].next) {
    const int m = s.n[x].mate;
    if (m >= 0 && s.n[m].veh == v) t = s.n[x].E;
  }
  return t;
}

}  // namespace operations_research::ils_tc

#endif  // TC_TURN_H_
