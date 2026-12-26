// Pay by the hour for the waits of the vehicles, kept up to date in the cost.
#ifndef TC_PAY_H_
#define TC_PAY_H_

#include <cstdint>
#include <vector>

#include "tc_span.h"
#include "tc_state.h"

namespace operations_research::ils_tc {

class TcPay {
 public:
  explicit TcPay(TcState* state)
      : s_(*state), guess_(state->p, std::vector<uint8_t>(4 * state->p.L, 0)),
        seen_(state->p.V, 0) {
    for (const TcVehicle& v : s_.p.d->vehicles) on |= v.time_cost != 0;
  }

  bool on = false;  // some vehicle is paid by the hour

  // After a change of the routes of `seeds` and of the times of `moved`.
  void Update(const std::vector<int>& seeds, const std::vector<int>& moved) {
    ++epoch_;
    for (const int x : seeds) Route(s_.n[x].veh);
    for (const int x : moved) {
      const TcNode& a = s_.n[x];
      if (a.veh < 0) continue;
      Route(a.veh);
      if (x < s_.S0 && a.mate >= 0) Route(s_.n[a.mate].veh);
    }
  }

 private:
  void Route(int v) {
    if (v < 0 || seen_[v] == epoch_ || s_.nact[v] == 0) return;
    seen_[v] = epoch_;
    TcNode& a = s_.n[s_.S0 + v];
    const int64_t now = guess_.Wait(s_.n, v);
    if (now == a.lag) return;
    s_.Touch(s_.S0 + v);
    s_.cost += now - a.lag;
    a.lag = now;
  }

  TcState& s_;
  // Works at doors and takes from floors move freely here: that is what the
  // search pays, or else no vehicle would load late at a depot with doors. The
  // true times come from TcFinal.
  TcSpan guess_;
  std::vector<int64_t> seen_;  // [veh] last epoch it was looked at
  int64_t epoch_ = 0;
};

}  // namespace operations_research::ils_tc

#endif  // TC_PAY_H_
