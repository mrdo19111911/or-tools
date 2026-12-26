// Puts one order into the routes, or takes orders out, with all checks.
#ifndef TC_EDIT_H_
#define TC_EDIT_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_limits.h"
#include "tc_rest.h"
#include "tc_state.h"
#include "tc_time.h"

namespace operations_research::ils_tc {

// Where an order goes: nodes after which its actions are linked.
struct TcPlace {
  int hub = -1;  // index in TcOrder::hubs, -1: direct
  int load = -1, unload = -1;    // unload: deliver (direct) or drop
  int take = -1, deliver = -1;   // via a hub only
};

class TcEdit {
 public:
  TcEdit(TcState* state, TcTime* time, TcLimits* limits)
      : s_(*state), t_(*time), lim_(*limits), p_(state->p),
        rest_(state) {}

  // Inserts order o; on failure the state is as before. After success the
  // caller may still roll back to `mark`.
  bool Insert(int o, const TcPlace& w, TcState::Mark* mark) {
    if (TryInsert(o, w, mark, true)) return true;
    if (!moved_) return false;
    return TryInsert(o, w, mark, false);  // with the breaks where they were
  }

  // Takes the orders out. False (if travel times break the triangle inequality,
  // or by limits on waiting): the state is damaged, roll back. Such limits may
  // ask for more orders to go: they are added.
  bool Remove(std::vector<int>* orders) {
    if (!lim_.rooms() && !lim_.slack()) return TakeOut(*orders, false);
    const TcState::Mark mark = s_.Begin();
    for (int tries = lim_.slack() ? 8 : 1; tries > 0; --tries) {
      if (TakeOut(*orders, true)) return true;
      const int o = lim_.stuck() >> 2;  // -1: none
      s_.Rollback(mark);
      if (o < 0 || std::find(orders->begin(), orders->end(), o) != orders->end()) {
        break;
      }
      orders->push_back(o);
    }
    lim_.Freeze();
    return TakeOut(*orders, false);
  }

  // Moves the whole route of v to the empty vehicle u. False: rolled back.
  bool MoveRoute(int v, int u, TcState::Mark* mark) {
    for (int x = s_.n[s_.S0 + v].next; x < s_.S0; x = s_.n[x].next) {
      if (!p_.Allowed(u, s_.n[x].loc)) return *mark = s_.Begin(), false;
      for (int d = 0; d < s_.D; ++d) {
        if (Load(x)[d] > p_.Cap(u)[d]) return *mark = s_.Begin(), false;
      }
    }
    *mark = s_.Begin();
    lim_.Begin();
    fwd_.clear(), bwd_.clear();
    int after = s_.S0 + u;
    const int gap = s_.n[s_.S0 + v].mate;
    for (int x = s_.n[s_.S0 + v].next; x < s_.S0;) {
      const int next = s_.n[x].next;
      TcNode keep = s_.n[x];
      s_.Unlink(x);
      s_.n[x] = keep;
      s_.Link(x, after);
      fwd_.push_back(x), bwd_.push_back(x);
      after = x, x = next;
    }
    fwd_.push_back(s_.E0 + u);
    std::reverse(bwd_.begin(), bwd_.end());
    if (p_.d->vehicles[u].has_break) {
      s_.Touch(s_.S0 + u);
      s_.n[s_.S0 + u].mate = gap < s_.S0 ? gap : s_.S0 + u;
      if (!rest_.Place(u)) return s_.Rollback(*mark), false;
    }
    if (lim_.slack()) lim_.Loosen(u, &fwd_);
    if (!t_.Forward(fwd_, false)) return s_.Rollback(*mark), false;
    t_.Backward(bwd_);
    if (lim_.any && !lim_.Settle(fwd_)) return s_.Rollback(*mark), false;
    return true;
  }

 private:
  bool TakeOut(const std::vector<int>& orders, bool free) {
    lim_.Begin();
    fwd_.clear(), bwd_.clear();
    for (const int o : orders) {
      const int a = 4 * o;
      if (s_.ViaHub(o)) {
        Cut(o, a + kTcLoad, a + kTcDrop);
        Cut(o, a + kTcTake, a + kTcDeliver);
      } else {
        Cut(o, a + kTcLoad, a + kTcDeliver);
      }
    }
    if (free) lim_.Free(&fwd_);
    if (!t_.Forward(fwd_, false)) return false;
    t_.Backward(bwd_);
    return !lim_.any || lim_.Settle(fwd_);
  }

  bool TryInsert(int o, const TcPlace& w, TcState::Mark* mark, bool breaks) {
    *mark = s_.Begin();
    moved_ = false;
    lim_.Begin();
    fwd_.clear(), bwd_.clear();
    const int a = 4 * o;
    const TcOrder& x = p_.d->orders[o];
    bool ok;
    if (w.hub < 0) {
      ok = Put(o, a + kTcLoad, x.depot, x.var_load, w.load, a + kTcDeliver,
               x.customer, x.var_deliver, w.unload);
    } else {
      const TcOrderHub& oh = x.hubs[w.hub];
      const TcHub& h = p_.d->hubs[oh.hub];
      const int u = a + kTcDrop, l = a + kTcTake;
      ok = Put(o, a + kTcLoad, x.depot, x.var_load, w.load, u, h.loc,
               oh.var_drop, w.unload) &&
           Put(o, l, h.loc, oh.var_take, w.take, a + kTcDeliver, x.customer,
               x.var_deliver, w.deliver);
      if (ok) {
        s_.n[u].mate = l, s_.n[l].mate = u;
        s_.n[u].sync = s_.n[l].sync = !h.storage;
        s_.n[u].lag = s_.n[l].lag = oh.buffer;
        for (const int z : {a + kTcDeliver, l}) {  // for TcRest
          TcNode& n = s_.n[z];
          n.F = p_.Down(p_.vtype[n.veh], n.loc, t_.Depart(z) - n.var, n.var);
        }
      }
    }
    if (ok && lim_.slack()) {
      lim_.Loosen(s_.n[a].veh, &fwd_);
      if (w.hub >= 0) lim_.Loosen(s_.n[a + kTcTake].veh, &fwd_);
    }
    if (ok && breaks) {
      ok = BreakOf(s_.n[a].veh);
      if (ok && w.hub >= 0) {
        const int v = s_.n[a].veh, u = s_.n[a + kTcTake].veh;
        if (p_.d->vehicles[u].has_break) rest_.Expect(a + kTcDrop);
        ok = BreakOf(u);
        rest_.Forget();
        // The first choice did not know how long the other side makes it wait.
        ok = ok && BreakOf(v);
      }
    }
    if (!ok || !t_.Forward(fwd_, !moved_)) return s_.Rollback(*mark), false;
    std::reverse(bwd_.begin(), bwd_.end());
    t_.Backward(bwd_);
    if (lim_.any && !lim_.Settle(fwd_)) return s_.Rollback(*mark), false;
    return true;
  }

  // Links a pick and an unload on one route; updates and checks the loads.
  bool Put(int o, int x, int xloc, int64_t xvar, int xafter, int y, int yloc,
           int64_t yvar, int yafter) {
    s_.Touch(x), s_.Touch(y);
    s_.n[x].loc = xloc, s_.n[x].var = xvar;
    s_.n[y].loc = yloc, s_.n[y].var = yvar;
    s_.Link(x, xafter);
    s_.Link(y, yafter == xafter ? x : yafter);
    fwd_.push_back(x), fwd_.push_back(y);
    bwd_.push_back(xafter), bwd_.push_back(x), bwd_.push_back(yafter);
    bwd_.push_back(y);
    const int D = s_.D;
    const int64_t* q = p_.Q(o);
    const int64_t* cap = p_.Cap(s_.n[x].veh);
    const int before = s_.n[x].prev;
    for (int d = 0; d < D; ++d) {
      const int64_t l = Load(before)[d] + q[d];
      if (l > cap[d]) return false;
      Load(x)[d] = l;
    }
    int z = s_.n[x].next, last = x;
    for (; z != y; last = z, z = s_.n[z].next) {
      if (z >= s_.S0) return false;  // y is not after x
      s_.Touch(z);
      for (int d = 0; d < D; ++d) {
        if ((Load(z)[d] += q[d]) > cap[d]) return false;
      }
    }
    for (int d = 0; d < D; ++d) Load(y)[d] = Load(last)[d] - q[d];
    return true;
  }

  void Cut(int o, int x, int y) {
    const int64_t* q = p_.Q(o);
    for (int z = s_.n[x].next; z != y; z = s_.n[z].next) {
      s_.Touch(z);
      for (int d = 0; d < s_.D; ++d) Load(z)[d] -= q[d];
    }
    for (const int z : {x, y}) {
      fwd_.push_back(s_.n[z].next), bwd_.push_back(s_.n[z].prev);
      s_.Unlink(z);
    }
  }

  bool BreakOf(int v) {
    if (!p_.d->vehicles[v].has_break) return true;
    const int old = s_.n[s_.S0 + v].mate;
    if (!rest_.Place(v)) {
      moved_ = true;  // worth a second try with the old place
      return false;
    }
    const int now = s_.n[s_.S0 + v].mate;
    if (now != old) {
      moved_ = true;
      fwd_.push_back(s_.n[old].next), fwd_.push_back(s_.n[now].next);
      bwd_.push_back(old), bwd_.push_back(now);
    }
    return true;
  }

  int64_t* Load(int x) { return s_.load.data() + static_cast<size_t>(x) * s_.D; }

  TcState& s_;
  TcTime& t_;
  TcLimits& lim_;
  const TcPrep& p_;
  TcRest rest_;
  std::vector<int> fwd_, bwd_;
  bool moved_ = false;
};

}  // namespace operations_research::ils_tc

#endif  // TC_EDIT_H_
