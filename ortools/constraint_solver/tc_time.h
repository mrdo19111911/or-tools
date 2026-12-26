// Times across routes: earliest (E) and latest (F) begin of every action on the
// graph made of the arcs of the routes and the links drop -> take. Both are
// kept exact by pushing changes only where they reach.
#ifndef TC_TIME_H_
#define TC_TIME_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_state.h"

namespace operations_research::ils_tc {

class TcTime {
 public:
  explicit TcTime(TcState* state)
      : s_(*state), p_(state->p), count_(state->n.size(), 0),
        stamp_(state->n.size(), 0) {}

  // Arrival after an arc of `t` seconds left at `r`, the break being taken
  // somewhere on the way: from the start point, to the end point, or between
  // two actions. kTcInf if the break cannot start in its range.
  static int64_t BreakForward(const TcVehicle& x, bool from_start, bool to_end,
                              int64_t r, int64_t t) {
    int64_t best = kTcInf;
    if (r <= x.brk_hi) best = std::max(r + t, x.brk_lo) + x.brk_dur;
    if (r <= x.brk_hi && !from_start && !to_end) return best;
    // Before leaving the start point, or after reaching the end point.
    if (from_start) best = std::min(best, std::max(r, x.brk_lo + x.brk_dur) + t);
    if (to_end && r + t <= x.brk_hi) best = std::min(best, r + t);
    return best;
  }
  // Latest departure that arrives by `f`; -kTcInf if none. Not for the arc
  // from a start point.
  static int64_t BreakBackward(const TcVehicle& x, bool to_end, int64_t f,
                               int64_t t) {
    int64_t best = -kTcInf;
    if (x.brk_lo + x.brk_dur <= f) best = std::min(f - t - x.brk_dur, x.brk_hi);
    if (to_end) best = std::max(best, std::min(f, x.brk_hi) - t);
    return best;
  }

  // Earliest arrival at x through its route.
  int64_t Arrive(int x) const {
    const TcNode& b = s_.n[x];
    const TcNode& a = s_.n[b.prev];
    const int64_t r = a.E + a.var;
    const int64_t t = p_.time[b.veh][static_cast<size_t>(a.loc) * p_.W + b.loc];
    const TcVehicle& v = p_.d->vehicles[b.veh];
    if (v.has_break && s_.n[s_.S0 + b.veh].mate == b.prev) {
      return BreakForward(v, b.prev >= s_.S0, x >= s_.E0, r, t);
    }
    return r + t;
  }
  // Latest end of the work of x that its route allows.
  int64_t Depart(int x) const {
    const TcNode& a = s_.n[x];
    const TcNode& b = s_.n[a.next];
    const int64_t t = p_.time[a.veh][static_cast<size_t>(a.loc) * p_.W + b.loc];
    const TcVehicle& v = p_.d->vehicles[a.veh];
    if (v.has_break && s_.n[s_.S0 + a.veh].mate == x) {
      return BreakBackward(v, a.next >= s_.E0, b.F, t);
    }
    return b.F - t;
  }

  int64_t Earliest(int x) const {
    const TcNode& a = s_.n[x];
    int64_t t = Arrive(x);
    if (x >= s_.E0) return t;
    if (a.mate >= 0) {
      const TcNode& m = s_.n[a.mate];
      if (a.sync) return Meet(x, std::max({t, Arrive(a.mate), a.floor}));
      if ((x & 3) == kTcTake) t = std::max(t, m.E + m.var + a.lag);
    }
    return p_.Up(p_.vtype[a.veh], a.loc, std::max(t, a.floor), a.var);
  }
  // First begin of x from t on that its windows allow, on both sides of a
  // direct transfer.
  int64_t Fit(int x, int64_t t) const {
    const TcNode& a = s_.n[x];
    return a.sync ? Meet(x, t) : p_.Up(p_.vtype[a.veh], a.loc, t, a.var);
  }
  int64_t Latest(int x) const {
    const TcNode& a = s_.n[x];
    int64_t t = Depart(x) - a.var;
    if (a.mate >= 0) {
      const TcNode& m = s_.n[a.mate];
      if (a.sync) return MeetLate(x, std::min(t, Depart(a.mate) - m.var));
      if ((x & 3) == kTcDrop) t = std::min(t, m.F - a.lag - a.var);
    }
    return p_.Down(p_.vtype[a.veh], a.loc, t, a.var);
  }

  // Recomputes E from the seeds on. False if some action has no time left; the
  // caller rolls back. `tighter`: links were only added since F was exact, so
  // passing F is a proof of infeasibility.
  bool Forward(const std::vector<int>& seeds, bool tighter) {
    ++epoch_;
    queue_.assign(seeds.begin(), seeds.end());
    for (size_t head = 0; head < queue_.size(); ++head) {
      int x = queue_[head];
      while (true) {
        TcNode& a = s_.n[x];
        if (a.veh < 0 || s_.nact[a.veh] == 0) break;  // left the routes
        const int64_t t = Earliest(x);
        if (t == a.E) break;
        if (t >= kTcInf || (tighter && t > a.F)) return false;
        const bool end = x >= s_.E0;
        if (end && t > s_.EndLimit(a.veh)) return false;
        if (stamp_[x] != epoch_) stamp_[x] = epoch_, count_[x] = 0;
        if (++count_[x] > kMaxVisits) {
          ++num_capped;
          return false;
        }
        s_.Touch(x);
        if (moved != nullptr) moved->push_back(x);
        if (end) {
          s_.cost += s_.Overtime(a.veh, t) - s_.Overtime(a.veh, a.E);
          a.E = t;
          break;
        }
        a.E = t;
        if (a.mate >= 0) {
          if (a.sync) {
            s_.Touch(a.mate);
            s_.n[a.mate].E = t;
            queue_.push_back(s_.n[a.mate].next);
          } else if ((x & 3) == kTcDrop) {
            queue_.push_back(a.mate);
          }
        }
        x = a.next;
      }
    }
    return true;
  }

  // The same for F. The plan must be feasible.
  void Backward(const std::vector<int>& seeds) {
    queue_.assign(seeds.begin(), seeds.end());
    for (size_t head = 0; head < queue_.size(); ++head) {
      int x = queue_[head];
      while (x < s_.S0) {
        TcNode& a = s_.n[x];
        if (a.veh < 0) break;
        const int64_t t = Latest(x);
        if (t == a.F) break;
        s_.Touch(x);
        a.F = t;
        if (a.mate >= 0) {
          if (a.sync) {
            s_.Touch(a.mate);
            s_.n[a.mate].F = t;
            queue_.push_back(s_.n[a.mate].prev);
          } else if ((x & 3) == kTcTake) {
            queue_.push_back(a.mate);
          }
        }
        x = a.prev;
      }
    }
  }

  std::vector<int>* moved = nullptr;  // Forward adds the nodes whose E changed
  int64_t num_capped = 0;  // pushes given up, nearly always circular waits

 private:
  // Every pass around a circle of waits visits each of its actions once more.
  static constexpr int kMaxVisits = 40;

  int64_t Meet(int x, int64_t t) const {
    const TcNode& a = s_.n[x];
    const TcNode& m = s_.n[a.mate];
    while (t < kTcInf) {
      const int64_t u = p_.Up(p_.vtype[a.veh], a.loc, t, a.var);
      if (u >= kTcInf) return kTcInf;
      t = p_.Up(p_.vtype[m.veh], m.loc, u, m.var);
      if (t == u) break;
    }
    return t;
  }
  int64_t MeetLate(int x, int64_t t) const {
    const TcNode& a = s_.n[x];
    const TcNode& m = s_.n[a.mate];
    while (t > -kTcInf) {
      const int64_t u = p_.Down(p_.vtype[a.veh], a.loc, t, a.var);
      if (u <= -kTcInf) return -kTcInf;
      t = p_.Down(p_.vtype[m.veh], m.loc, u, m.var);
      if (t == u) break;
    }
    return t;
  }

  TcState& s_;
  const TcPrep& p_;
  std::vector<int> queue_;
  std::vector<int> count_;
  std::vector<int64_t> stamp_;
  int64_t epoch_ = 0;
};

}  // namespace operations_research::ils_tc

#endif  // TC_TIME_H_
