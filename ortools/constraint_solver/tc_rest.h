// Where in its route a vehicle takes its break.
#ifndef TC_REST_H_
#define TC_REST_H_

#include <algorithm>
#include <cstdint>

#include "tc_state.h"
#include "tc_time.h"

namespace operations_research::ils_tc {

class TcRest {
 public:
  explicit TcRest(TcState* state) : s_(*state), p_(state->p) {}

  // Best place for the break of v, the other routes standing still: the first
  // back among those that let the others go on in time, or else among all.
  bool Place(int v) { return Place(v, true) || Place(v, false); }

  // While E of action x is not known yet: its earliest begin given the present
  // place of the break. Other routes that wait for x are then placed better.
  void Expect(int x) {
    const int v = s_.n[x].veh, start = s_.S0 + v, k = p_.vtype[v];
    const TcVehicle& veh = p_.d->vehicles[v];
    int64_t r = veh.shift_lo;
    for (int a = start; a != x && r < kTcInf; a = s_.n[a].next) {
      const TcNode& y = s_.n[s_.n[a].next];
      const int64_t t =
          p_.time[v][static_cast<size_t>(s_.n[a].loc) * p_.W + y.loc];
      r = veh.has_break && s_.n[start].mate == a
              ? TcTime::BreakForward(veh, a == start, false, r, t)
              : r + t;
      if (r >= kTcInf) break;
      r = std::max({r, Other(s_.n[a].next), y.floor});
      r = p_.Up(k, y.loc, r, y.var) + (s_.n[a].next == x ? 0 : y.var);
    }
    expected_ = x, begin_ = r;
  }
  void Forget() { expected_ = -1; }

 private:
  bool Place(int v, bool limits) {
    const TcVehicle& veh = p_.d->vehicles[v];
    const int start = s_.S0 + v, cur = s_.n[start].mate, k = p_.vtype[v];
    int64_t no = veh.shift_lo, yes = kTcInf;
    int gap = -1;
    for (int a = start; a < s_.E0; a = s_.n[a].next) {
      const TcNode& x = s_.n[a];
      const int b = x.next;
      const TcNode& y = s_.n[b];
      const int64_t t =
          p_.time[v][static_cast<size_t>(x.loc) * p_.W + y.loc];
      const bool end = b >= s_.E0;
      int64_t here =
          no < kTcInf ? TcTime::BreakForward(veh, a == start, end, no, t)
                      : kTcInf;
      if (p_.slack.any && a < s_.S0 && here < kTcInf &&
          p_.slack.After(a, x.loc) < veh.brk_dur) {
        here = end && no + t <= veh.brk_hi ? no + t : kTcInf;
      }
      int64_t before = yes < kTcInf ? yes + t : kTcInf;
      no = no < kTcInf ? no + t : kTcInf;
      if (!end) {
        const int64_t other = std::max(Other(b), y.floor);
        const int64_t last = limits ? Limit(b) : kTcInf;
        for (int64_t* z : {&here, &before, &no}) {
          if (*z < kTcInf) *z = p_.Up(k, y.loc, std::max(*z, other), y.var);
          *z = *z < kTcInf && *z <= last ? *z + y.var : kTcInf;
        }
      }
      if (here < before || (here == before && a == cur)) before = here, gap = a;
      yes = before;
    }
    if (yes >= kTcInf || yes > s_.EndLimit(v)) return false;
    if (gap != cur) {
      s_.Touch(start);
      s_.n[start].mate = gap;
    }
    return true;
  }
  // Earliest begin of x as far as the other route is concerned.
  int64_t Other(int x) const {
    const TcNode& a = s_.n[x];
    if (a.mate < 0) return -kTcInf;
    const TcNode& m = s_.n[a.mate];
    if (a.mate == expected_ && begin_ < kTcInf) {
      return a.sync ? begin_ : begin_ + m.var + a.lag;
    }
    if (a.sync) {
      const TcNode& b = s_.n[m.prev];
      if (b.E < 0) return -kTcInf;
      // Without a break just before the meeting: it may move as well.
      return b.E + b.var +
             p_.time[m.veh][static_cast<size_t>(b.loc) * p_.W + m.loc];
    }
    return (x & 3) == kTcTake && m.E >= 0 ? m.E + m.var + a.lag
                                              : -kTcInf;
  }

  // Latest begin of x as far as the other route is concerned.
  int64_t Limit(int x) const {
    const TcNode& a = s_.n[x];
    if (a.mate < 0) return kTcInf;
    const TcNode& m = s_.n[a.mate];
    if (!a.sync) return (x & 3) == kTcDrop ? m.F - a.lag - a.var : kTcInf;
    const TcNode& b = s_.n[m.next];
    return b.F - m.var -
           p_.time[m.veh][static_cast<size_t>(m.loc) * p_.W + b.loc];
  }

  int expected_ = -1;
  int64_t begin_ = 0;
  TcState& s_;
  const TcPrep& p_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_REST_H_
