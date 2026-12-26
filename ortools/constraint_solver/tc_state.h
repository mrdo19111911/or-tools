// The current solution: actions linked into routes, with an undo log.
#ifndef TC_STATE_H_
#define TC_STATE_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_prep.h"

namespace operations_research::ils_tc {

// Node 4 * order + TcKind is an action; then one start and one end node per
// vehicle.
struct TcNode {
  int next = -1, prev = -1;
  int veh = -1;       // -1: not in a route
  int loc = -1;       // expanded index
  int64_t E = -1;     // earliest begin given the order of all routes
  int64_t F = kTcInf;  // latest begin that keeps everything after it feasible
  int64_t var = 0;
  // Drop and take of one order at a hub point to each other. For a start node:
  // the node after which the vehicle takes its break.
  int mate = -1;
  bool sync = false;  // direct transfer: both begin together
  // Storage: E(take) >= E(drop) + var(drop) + lag. For a start node: the pay
  // for time not spent on arcs (TcSpan), part of the cost.
  int64_t lag = 0;
  int64_t floor = 0;  // it waits until then for a door or for room (TcLimits)
};

class TcState {
 public:
  explicit TcState(const TcPrep& prep)
      : p(prep), D(prep.D), S0(4 * prep.N), E0(4 * prep.N + prep.V) {
    n.resize(E0 + p.V);
    load.assign(n.size() * D, 0);
    stamp_.assign(n.size(), 0);
    dirty.assign(p.V, 1);
    nact.assign(p.V, 0);
    version.assign(p.V, 0);
    known_.assign(p.V, 0);
    for (int v = 0; v < p.V; ++v) {
      TcNode& s = n[S0 + v];
      TcNode& e = n[E0 + v];
      s.veh = e.veh = v;
      s.loc = p.start_loc[v], e.loc = p.end_loc[v];
      s.next = E0 + v, e.prev = S0 + v;
      s.E = e.E = p.d->vehicles[v].shift_lo;
      e.F = EndLimit(v);
      s.mate = S0 + v;
    }
  }

  const TcPrep& p;
  const int D, S0, E0;
  std::vector<TcNode> n;
  std::vector<int64_t> load;  // [node * D + d] after the action
  std::vector<uint8_t> dirty;  // [veh] stop cache out of date
  std::vector<int> nact;       // [veh] number of actions
  int64_t cost = 0;            // vehicles, arcs, overtime; no penalties

  int64_t EndLimit(int v) const {
    return p.d->vehicles[v].shift_hi + p.d->vehicles[v].ot_max;
  }
  bool InRoute(int o) const { return n[4 * o].veh >= 0; }
  bool ViaHub(int o) const { return n[4 * o + kTcDrop].veh >= 0; }
  int64_t Overtime(int v, int64_t e) const {
    const TcVehicle& x = p.d->vehicles[v];
    return e > x.shift_hi ? (e - x.shift_hi) * x.ot_cost : 0;
  }

  // --- Undo log. Marks nest: roll back to the last ones first.
  struct Mark {
    size_t log, dirt;
    uint64_t build;
    int64_t cost;
  };
  Mark Begin() {
    ++epoch_;
    return {log_.size(), dirt_.size(), builds_, cost};
  }
  void Rollback(const Mark& m) {
    while (log_.size() > m.log) {
      const Saved& s = log_.back();
      TcNode& x = n[s.id];
      if (x.veh != s.node.veh) {
        if (s.node.veh >= 0) ++nact[s.node.veh];
        if (x.veh >= 0) --nact[x.veh], Rebuilt(x.veh, m);
      }
      if (s.node.veh >= 0) Rebuilt(s.node.veh, m);
      x = s.node;
      for (int i = 0; i < D; ++i) {
        load[s.id * D + i] = load_log_[(log_.size() - 1) * D + i];
      }
      log_.pop_back();
    }
    load_log_.resize(log_.size() * D);
    while (dirt_.size() > m.dirt) {  // the route is what it was then
      const Dirt& x = dirt_.back();
      // Versions made after the mark may be of a route changed since.
      const bool old = x.version <= m.build;
      dirty[x.veh] = !old || version[x.veh] != x.version;
      known_[x.veh] = old && dirty[x.veh] ? x.version : 0;
      dirt_.pop_back();
    }
    cost = m.cost;
    ++epoch_;
  }
  void Commit() {  // forgets the log
    log_.clear(), load_log_.clear(), dirt_.clear();
  }

  void Touch(int x) {
    if (stamp_[x] == epoch_) return;
    stamp_[x] = epoch_;
    log_.push_back({x, n[x]});
    load_log_.insert(load_log_.end(), load.begin() + x * D,
                     load.begin() + x * D + D);
    if (n[x].veh >= 0) SetDirty(n[x].veh);
  }
  void SetDirty(int v) {
    if (dirty[v] && known_[v] == 0) return;
    dirt_.push_back({v, dirty[v] ? known_[v] : version[v]});
    dirty[v] = 1, known_[v] = 0;
  }

  // --- Links. Costs follow; times and loads are up to the caller.
  void Link(int x, int after) {
    const int b = n[after].next, v = n[after].veh;
    Touch(x), Touch(after), Touch(b);
    const int32_t* c = p.cost[v];
    const size_t W = p.W;
    if (nact[v]++ == 0) {
      cost += p.d->vehicles[v].fixed_cost;
    } else {
      cost -= c[n[after].loc * W + n[b].loc];
    }
    cost += int64_t{c[n[after].loc * W + n[x].loc]} +
            c[n[x].loc * W + n[b].loc];
    n[x].veh = v, n[x].prev = after, n[x].next = b;
    n[after].next = x, n[b].prev = x;
    SetDirty(v);
  }
  void Unlink(int x) {
    const int a = n[x].prev, b = n[x].next, v = n[x].veh;
    Touch(x), Touch(a), Touch(b);
    const int32_t* c = p.cost[v];
    const size_t W = p.W;
    cost -= int64_t{c[n[a].loc * W + n[x].loc]} + c[n[x].loc * W + n[b].loc];
    if (--nact[v] == 0) {
      cost -= p.d->vehicles[v].fixed_cost + Overtime(v, n[E0 + v].E) + n[S0 + v].lag;
      n[S0 + v].lag = 0;
      n[E0 + v].E = p.d->vehicles[v].shift_lo;
    } else {
      cost += c[n[a].loc * W + n[b].loc];
    }
    n[a].next = b, n[b].prev = a;
    if (n[S0 + v].mate == x) {
      Touch(S0 + v);
      n[S0 + v].mate = a;
    }
    n[x] = TcNode();
  }

  // The stop cache of vehicle v has just been rebuilt. Its version is a new
  // number unless a rollback brought back a route seen before.
  void Built(int v) {
    dirty[v] = 0;
    version[v] = known_[v] != 0 ? known_[v] : ++builds_;
    known_[v] = 0;
    ++epoch_;  // later changes must report the route again
  }

  void AllDirty() {
    std::fill(dirty.begin(), dirty.end(), 1);
    std::fill(known_.begin(), known_.end(), 0);
  }
  // [veh] equal numbers: equal route, times and loads, whenever seen.
  std::vector<uint64_t> version;

 private:
  void Rebuilt(int v, const Mark& m) {
    if (version[v] > m.build) dirty[v] = 1, known_[v] = 0;
  }
  struct Saved {
    int id;
    TcNode node;
  };
  struct Dirt {
    int veh;
    uint64_t version;
  };
  std::vector<uint64_t> known_;  // [veh] version of a dirty route, or 0
  std::vector<Saved> log_;
  std::vector<int64_t> load_log_;
  std::vector<Dirt> dirt_;
  std::vector<int64_t> stamp_;
  int64_t epoch_ = 1;
  uint64_t builds_ = 0;
};

}  // namespace operations_research::ils_tc

#endif  // TC_STATE_H_
