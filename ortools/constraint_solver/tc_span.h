// Vehicles paid by the hour. The part of the pay that every arc costs is in
// the arc costs (TcPrep); here: the rest, for work, waiting and the break, when
// the vehicle leaves as late as it can and comes back as early as it can.
#ifndef TC_SPAN_H_
#define TC_SPAN_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_state.h"
#include "tc_time.h"

namespace operations_research::ils_tc {

class TcSpan {
 public:
  // pinned[4 * loc + kind]: these begin at E, since others count on it.
  TcSpan(const TcPrep& p, std::vector<uint8_t> pinned)
      : p_(p), S0_(4 * p.N), E0_(S0_ + p.V), pinned_(std::move(pinned)) {}

  // Latest moment vehicle v can leave and still come back at E(end), all other
  // vehicles keeping to E. Works moved later never hurt them: a take only gets
  // later, and a drop stays ahead of E(take). So all vehicles can do it at once.
  // `at` (optional, by node) gets the begins, `brk` that of the break.
  int64_t Leave(const std::vector<TcNode>& n, int v, int64_t* at,
                int64_t* brk) const {
    const TcVehicle& veh = p_.d->vehicles[v];
    const int gap = veh.has_break ? n[S0_ + v].mate : -1;
    const int32_t* time = p_.time[v];
    const size_t W = p_.W;
    const int64_t R = n[E0_ + v].E;
    int64_t next = R;
    const bool limits = p_.slack.any;
    int to = E0_ + v;
    for (int x = n[to].prev;; x = n[x].prev) {
      const TcNode& a = n[x];
      const int64_t t = time[a.loc * W + n[to].loc];
      int64_t dep = next - t;
      if (x == gap && x < S0_) {
        dep = -kTcInf;
        if (veh.brk_lo + veh.brk_dur <= next) {
          dep = std::min(next - t - veh.brk_dur, veh.brk_hi);
        }
        bool after = false;
        if (to >= E0_ && R <= veh.brk_hi && R - t > dep) dep = R - t, after = true;
        if (brk) *brk = after ? std::max(R, veh.brk_lo) : dep;  // fixed below
      }
      if (x >= S0_) {
        int64_t rest = 0;
        if (!Start(v, next, t, x == gap, &dep, &rest)) return Early(n, v, at, brk);
        if (x == gap && brk) *brk = rest;
        return dep;
      }
      const int k = p_.vtype[v];
      const int64_t least =
          limits ? next - t - a.var - p_.slack.After(x, a.loc) : -kTcInf;
      if (a.sync || pinned_[4 * a.loc + (x & 3)]) {
        next = a.E;
      } else {
        int64_t late = dep - a.var;
        if ((x & 3) == kTcDrop) {
          late = std::min(late, n[a.mate].E - a.lag - a.var);
        }
        next = p_.Down(k, a.loc, late, a.var);
      }
      if (next < least) return Early(n, v, at, brk);  // it would wait too long
      if (at) at[x] = next;
      if (x == gap && brk && *brk < R) {
        *brk = std::max(veh.brk_lo, next + a.var);
      }
      to = x;
    }
  }

  // Latest moment v can leave if its first action, `hop` away, begins at t.
  // `gap`: the break comes before that action. False: no way, by the limits on
  // leaving.
  bool Start(int v, int64_t t, int64_t hop, bool gap, int64_t* leave,
             int64_t* rest) const {
    const TcVehicle& x = p_.d->vehicles[v];
    const int64_t way = t - hop;
    *leave = std::min(way, x.leave_hi);
    if (gap && *leave >= std::max(x.shift_lo, x.brk_lo + x.brk_dur) &&
        way - *leave <= x.slack_start) {
      *rest = x.brk_lo;  // over before the vehicle leaves
      return true;
    }
    if (gap) {
      *leave = std::min({*leave, way - x.brk_dur, x.brk_hi});
      *rest = std::max(x.brk_lo, *leave);
      if (*rest + x.brk_dur > t) return false;
    }
    return *leave >= x.shift_lo && way - *leave <= x.slack_start;
  }
  // The same for the present plan.
  bool Starts(const std::vector<TcNode>& n, int v) const {
    const int S = S0_ + v;
    const TcNode& one = n[n[S].next];
    const bool gap = p_.d->vehicles[v].has_break && n[S].mate == S;
    int64_t leave, rest;
    return Start(v, one.E,
                 p_.time[v][static_cast<size_t>(n[S].loc) * p_.W + one.loc], gap,
                 &leave, &rest);
  }

  // As Leave, but with every action at E and only leaving later.
  int64_t Early(const std::vector<TcNode>& n, int v, int64_t* at,
                int64_t* brk) const {
    const TcVehicle& veh = p_.d->vehicles[v];
    const int S = S0_ + v, one = n[S].next;
    auto hop = [&](int a, int b) {
      return int64_t{p_.time[v][static_cast<size_t>(n[a].loc) * p_.W + n[b].loc]};
    };
    if (at) {
      for (int x = one; x < S0_; x = n[x].next) at[x] = n[x].E;
    }
    int64_t leave = 0, rest = 0;
    const int gap = veh.has_break ? n[S].mate : -1;
    Start(v, n[one].E, hop(S, one), gap == S, &leave, &rest);
    if (!veh.has_break) return leave;
    if (gap != S) {
      const TcNode& a = n[gap];
      const int64_t back = n[E0_ + v].E;
      rest = std::max(veh.brk_lo, a.E + a.var);
      if (a.next >= E0_ && back <= veh.brk_hi &&
          back == a.E + a.var + hop(gap, E0_ + v)) {
        rest = std::max(veh.brk_lo, back);  // after coming back
      }
    }
    if (brk) *brk = rest;
    return leave;
  }

  // Pay for the time not spent on arcs.
  int64_t Wait(const std::vector<TcNode>& n, int v) const {
    const int64_t pay = p_.d->vehicles[v].time_cost;
    if (pay == 0) return 0;
    int64_t idle = n[E0_ + v].E - Leave(n, v, nullptr, nullptr);
    for (int x = n[S0_ + v].next, a = n[S0_ + v].loc;; x = n[x].next) {
      idle -= p_.time[v][static_cast<size_t>(a) * p_.W + n[x].loc];
      if (x >= E0_) break;
      a = n[x].loc;
    }
    return idle * pay;
  }

 private:
  const TcPrep& p_;
  const int S0_, E0_;
  std::vector<uint8_t> pinned_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_SPAN_H_
