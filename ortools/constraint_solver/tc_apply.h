// Puts an order into the routes at a place found by TcPlacer: which visits of a
// hub it joins there, and at which side of the works already in them.
#ifndef TC_APPLY_H_
#define TC_APPLY_H_

#include <algorithm>
#include <cstdint>

#include "tc_edit.h"
#include "tc_half.h"
#include "tc_lone.h"
#include "tc_turn.h"

namespace operations_research::ils_tc {

class TcApply {
 public:
  TcApply(TcState* state, TcEdit* edit) : s_(*state), edit_(*edit), p_(state->p) {}

  // False: refused, nothing changed.
  bool operator()(int o, const TcCand& z, TcState::Mark* mark) {
    TcPlace w;
    w.hub = z.hub;
    if (z.hub < 0) {
      w.load = z.pick, w.unload = z.unload;
      return edit_.Insert(o, w, mark);
    }
    const TcOrderHub& oh = p_.d->orders[o].hubs[z.hub];
    const TcHub& h = p_.d->hubs[oh.hub];
    const TcHalf &a = z.a, &b = z.b;
    w.load = a.pick;
    if (z.alone) {
      w.unload = a.unload, w.take = 4 * o + kTcDrop;
      w.deliver = b.unload < 0 ? w.take : b.unload;
      return edit_.Insert(o, w, mark);
    }
    auto attempt = [&](int drop_after, int take_after) {
      w.unload = a.hub_stop < 0 ? a.unload : drop_after;
      w.take = b.hub_stop < 0 ? b.pick : take_after;
      // The delivery right after the take follows it if the take is linked
      // last in its stop; a take put earlier leaves it at the end of the stop.
      w.deliver = b.unload;
      return edit_.Insert(o, w, mark);
    };
    if (a.hub_stop < 0 && b.hub_stop < 0) return attempt(-1, -1);
    if (h.storage) {
      const int front = a.hub_stop < 0 ? -1 : TcLastDrop(s_, a.hub_stop);
      if (attempt(front, b.pick)) return true;
      const int64_t t = a.e + oh.var_drop + oh.buffer;
      return attempt(a.unload, b.hub_stop < 0 ? -1 : TcBefore(s_, b.hub_stop, t));
    }
    // Direct transfer: the same moment t on both sides, after everything that
    // begins up to t, can never close a circle of waits.
    int64_t t = std::max(a.e, b.e);
    if (a.hub_stop >= 0 && b.hub_stop >= 0) {
      const int64_t met = TcLastMeeting(s_, a.hub_stop, b.veh);
      if (met >= 0 && Both(a, b, met, attempt)) return true;
      if (met == t) t = -1;
    }
    if (t >= 0 && Both(a, b, t, attempt)) return true;
    return attempt(a.unload, b.pick);
  }

 private:
  template <class F>
  bool Both(const TcHalf& a, const TcHalf& b, int64_t t, const F& attempt) {
    return attempt(a.hub_stop < 0 ? -1 : TcBefore(s_, a.hub_stop, t),
                   b.hub_stop < 0 ? -1 : TcBefore(s_, b.hub_stop, t));
  }

  TcState& s_;
  TcEdit& edit_;
  const TcPrep& p_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_APPLY_H_
