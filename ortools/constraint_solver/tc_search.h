// Ruin and recreate with simulated annealing.
#ifndef TC_SEARCH_H_
#define TC_SEARCH_H_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "tc_edit.h"
#include "tc_guide.h"
#include "tc_order.h"
#include "tc_place.h"
#include "tc_plan.h"
#include "tc_ruin.h"
#include "tc_scan.h"
#include "tc_state.h"
#include "tc_time.h"

namespace operations_research::ils_tc {

class TcSearch {
 public:
  TcSearch(const TcPrep& prep, uint64_t seed)
      : p(prep), rng(seed), state(prep), time(&state), limits(&state, &time, &rng),
        edit(&state, &time, &limits),
        scan(&state, &time, &rng), place(&state, &edit, &scan),
        ruin(&state, &rng), guide(prep), open_(prep.num_cls, 1), sort_(prep) {
    if (limits.docks.holds) place.tries = 40, guide.holds = true;
    for (int o = 0; o < p.N; ++o) absent.push_back(o);
    missing = Missing();
    UseHubs(false);
  }

  const TcPrep& p;
  TcRng rng;
  TcState state;
  TcTime time;
  TcLimits limits;
  TcEdit edit;
  TcScan scan;
  TcPlacer place;
  TcRuin ruin;
  TcGuide guide;
  std::vector<int> absent;
  double open_hub = 0.15;  // share of the steps that may open hubs freely
  int64_t soft = kTcInf;  // Step counts no more than this for an absent order
  int64_t missing = 0;  // sum of miss[] over absent

  int64_t Total() const { return state.cost + missing; }

  void UseHubs(bool on) { ruin.hubs = on; }
  // The best plan so far leaves out `left` orders.
  void Aim(size_t left) {
    guide.Set(left, state);
    ruin.absent = guide.on ? &absent : nullptr, ruin.docks = &limits.docks;
  }

  // Inserts as many absent orders as possible: the first plan.
  // `through`: by way of hubs wherever that is possible; `wild`: with some
  // kinds of vehicles and perhaps one hub only, by chance.
  template <class Stop>
  void Construct(const Stop& stop, bool through = false, bool wild = false) {
    todo_ = absent;
    std::sort(todo_.begin(), todo_.end(), [&](int a, int b) {
      return std::make_pair(-p.far[a], a) < std::make_pair(-p.far[b], b);
    });
    absent.clear();
    for (uint8_t& x : open_) x = !wild || rng.Int(2);
    place.SetVehicles(open_);
    TcRule rule;
    if (!ruin.hubs) rule.hub = -1;
    const int only = wild && rng.Int(2) ? rng.Int(p.H) : rule.hub;
    bool stopped = false;
    for (const int o : todo_) {
      stopped = stopped || stop();
      TcRule via = rule;
      via.direct = false, via.hub = only;
      if (stopped || !((through && Insert(o, via)) || Insert(o, rule))) {
        absent.push_back(o);
      }
    }
    missing = Missing();
    state.Commit();
    if (wild && !absent.empty()) Construct(stop);
  }

  // One step at temperature t; returns the change that was tried, whether or
  // not it was kept (kTcInf: nothing tried). `value()`: what the plan costs.
  int64_t Step(double t) {
    return Step(t, [this] {
      if (guide.on) return guide.Cost(state, absent, limits.docks);
      if (soft >= kTcInf || absent.empty()) return Total();
      int64_t c = state.cost;
      for (const int o : absent) c += std::min(p.miss[o], soft);
      return c;
    });
  }
  template <class Value>
  int64_t Step(double t, const Value& value) {
    const int64_t before = value();
    old_absent_ = absent;
    const int64_t old_missing = missing;
    const TcState::Mark mark = state.Begin();
    bool ok;
    if (rng.Unit() < 0.04) {
      ok = ChangeVehicle();
    } else {
      TcRule rule;
      ruin.Choose(&removed_, &rule);
      ok = edit.Remove(&removed_);
      if (ok) Recreate(rule);
    }
    const int64_t delta = ok ? value() - before : kTcInf;
    if (ok && (delta <= 0 || static_cast<double>(delta) < -t * std::log(rng.Unit() + 1e-300))) {
      state.Commit();
      return delta;
    }
    state.Rollback(mark);
    state.Commit();
    absent = old_absent_;
    missing = old_missing;
    return delta;
  }

  // --- For TcFewer.
  bool TakeOut(std::vector<int> orders) {
    if (!edit.Remove(&orders)) return false;
    absent.insert(absent.end(), orders.begin(), orders.end());
    missing = Missing();
    state.Commit();
    return true;
  }
  // One step around customer o that opens no vehicle but `extra`; orders left out cost
  // weight[] here.
  void Squeeze(int o, const std::vector<int64_t>& weight, int extra, double t) {
    auto value = [&] {
      int64_t c = state.cost;
      for (const int u : absent) c += weight[u];
      return c;
    };
    const int64_t before = value();
    old_absent_ = absent;
    const TcState::Mark mark = state.Begin();
    ruin.Near(o, &removed_);
    TcRule rule;
    rule.open = false, rule.closed = true, rule.extra = extra;
    rule.hub = ruin.hubs ? -3 : -1;
    bool ok = edit.Remove(&removed_);
    if (ok) Recreate(rule);
    if (!ok || static_cast<double>(value() - before) >= -t * std::log(rng.Unit() + 1e-300)) {
      state.Rollback(mark);
      absent = old_absent_;
      missing = Missing();
    }
    state.Commit();
  }
  void Refill() {
    if (absent.empty()) return;
    todo_ = absent;
    absent.clear();
    std::fill(open_.begin(), open_.end(), 1);
    place.SetVehicles(open_);
    TcRule rule;
    rule.hub = ruin.hubs ? -3 : -1;
    for (const int o : todo_) if (!Insert(o, rule)) absent.push_back(o);
    missing = Missing();
    state.Commit();
  }

  void Save(TcPlan* to) const {
    to->n = state.n, to->load = state.load, to->nact = state.nact;
    to->absent = absent, to->cost = state.cost, to->total = Total();
    to->times = TcTimes();
  }
  void Load(const TcPlan& from) {
    state.n = from.n, state.load = from.load, state.nact = from.nact;
    state.cost = from.cost;
    absent = from.absent;
    missing = Missing();
    state.AllDirty();
    state.Commit();
  }

 private:
  int64_t Missing() const {
    int64_t s = 0;
    for (const int o : absent) s += p.miss[o];
    return s;
  }

  bool Insert(int o, const TcRule& rule) {
    const int64_t limit = p.miss[o] * greed_;
    if (!place.Place(o, limit, rule)) return false;
    const int a = 4 * o;
    const bool hub = state.ViaHub(o);
    if (state.nact[state.n[a].veh] == 2 ||
        (hub && state.nact[state.n[a + kTcTake].veh] == 2)) {
      // A vehicle has just been opened.
      place.SetVehicles(rule.open ? open_ : none_, rule.extra);
    }
    return true;
  }

  void Recreate(const TcRule& rule) {
    // Orders left out before get their chance too, a few at a time.
    todo_ = removed_;
    const size_t group = todo_.size();
    const bool absent_before = !absent.empty();
    if (absent.size() > kRetry) {
      for (size_t i = 0; i < kRetry; ++i) {
        std::swap(absent[i], absent[i + rng.Int(absent.size() - i)]);
      }
      todo_.insert(todo_.end(), absent.begin(), absent.begin() + kRetry);
      absent.erase(absent.begin(), absent.begin() + kRetry);
    } else {
      todo_.insert(todo_.end(), absent.begin(), absent.end());
      absent.clear();
    }
    // Two orders may pay together for what neither can alone.
    greed_ = rng.Int(absent_before ? 8 : 64) == 0 ? 4 : 1;
    sort_(&rng, &todo_);
    // Not every kind of empty vehicle every time: otherwise the first order of
    // a route always picks the smallest vehicle.
    const bool all = p.num_cls == 1 || rng.Int(2) == 0;
    for (uint8_t& x : open_) x = all || rng.Int(3) == 0;
    none_.assign(p.num_cls, 0);
    place.SetVehicles(rule.open ? open_ : none_, rule.extra);
    TcRule free;
    free.open = rule.open, free.extra = rule.extra;
    // Opening a hub is nearly always the work of a group; asking for it at
    // every order triples the time of a step.
    if (!ruin.hubs) {
      free.hub = -1;
    } else if (rule.closed ||
               (rule.direct && rng.Unit() > open_hub * ruin.hub_share)) {
      free.hub = -3;
    }
    // The rule binds only the first orders; the others see the visit they
    // opened and choose by cost.
    const bool plain = rule.direct && rule.hub == -2;
    size_t bound = group;
    if (!rule.direct && rng.Int(2) == 0) bound = 1 + rng.Int(group);
    for (size_t i = 0; i < todo_.size(); ++i) {
      const int o = todo_[i];
      const bool bind = i < bound && !plain;
      if (!Insert(o, bind ? rule : free) && !(bind && Insert(o, free))) absent.push_back(o);
    }
    if (!rule.open && !rule.closed && !absent.empty()) {
      todo_ = absent;
      absent.clear();
      place.SetVehicles(open_);
      free.open = true;
      for (const int o : todo_) {
        if (!Insert(o, free)) absent.push_back(o);
      }
    }
    missing = Missing();
    greed_ = 1;
  }

  // Gives one route to an empty vehicle of another class.
  bool ChangeVehicle() {
    if (p.num_cls < 2) return false;
    const int o = rng.Int(p.N);
    if (!state.InRoute(o)) return false;
    const int v = state.n[4 * o + (rng.Int(2) ? kTcLoad : kTcDeliver)].veh;
    const int c = rng.Int(p.num_cls);
    int used = 0;
    for (const int u : p.cls_veh[c]) used += state.nact[u] > 0;
    if (c == p.cls[v] || used >= place.most[c]) return false;
    for (const int u : p.cls_veh[c]) {
      if (state.nact[u] > 0) continue;
      TcState::Mark mark;
      return edit.MoveRoute(v, u, &mark);
    }
    return false;
  }

  static constexpr size_t kRetry = 4;

  std::vector<uint8_t> open_, none_;
  std::vector<int> todo_, removed_, old_absent_;
  TcOrderSort sort_;
  int64_t greed_ = 1;
};

}  // namespace operations_research::ils_tc

#endif  // TC_SEARCH_H_
