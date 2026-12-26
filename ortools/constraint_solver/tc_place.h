// Puts one order at its best place: direct, or through a hub, joining visits
// that are already there or opening new ones.
#ifndef TC_PLACE_H_
#define TC_PLACE_H_

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

#include "tc_apply.h"
#include "tc_edit.h"
#include "tc_half.h"
#include "tc_lone.h"
#include "tc_scan.h"
#include "tc_turn.h"

namespace operations_research::ils_tc {

struct TcRule {      // what the present recreate step allows
  bool direct = true;
  int hub = -2;      // -2: any hub, -1: none, >= 0: this one only,
                     // -3: only hubs that some vehicle visits already
  bool open = true;  // false: a vehicle is opened only for what fits nowhere
  bool closed = false;  // and not even then, but for this one:
  int extra = -1;
};

class TcPlacer {
 public:
  TcPlacer(TcState* state, TcEdit* edit, TcScan* scan)
      : s_(*state), apply_(state, edit), p_(state->p), scan_(*scan),
        half_(state, scan) {
    int64_t lo = kTcInf, hi = 0;
    for (const TcVehicle& v : p_.d->vehicles) {
      pays_ |= v.time_cost != 0;
      lo = std::min(lo, v.time_cost), hi = std::max(hi, v.time_cost);
    }
    odds_ = hi - lo;
    most.assign(p_.num_cls, p_.V);
    odd_ = p_.N <= 12;
  }

  // Vehicles to consider: used ones, and one or two empty ones per class for
  // which open[class] is set. Refresh after a vehicle was opened or emptied.
  // `extra`: one more vehicle to consider, if empty.
  void SetVehicles(const std::vector<uint8_t>& open, int extra = -1) {
    used_.clear(), veh_.clear();
    left_ = most;
    for (int v = 0; v < p_.V; ++v) {
      if (s_.nact[v] > 0) used_.push_back(v), --left_[p_.cls[v]];
    }
    veh_ = used_;
    if (extra >= 0 && s_.nact[extra] == 0 && left_[p_.cls[extra]] > 0) {
      veh_.push_back(extra);
    }
    spare_.assign(p_.num_cls, -1);
    for (int c = 0; c < p_.num_cls; ++c) {
      if (!open[c] || left_[c] <= 0) continue;
      int found = 0;
      for (const int v : p_.cls_veh[c]) {
        if (s_.nact[v] > 0) continue;
        if (++found == 1) veh_.push_back(v);
        if (found == 2) {
          if (left_[c] > 1) spare_[c] = v;
          break;
        }
      }
    }
  }

  std::vector<int> most;  // [class] vehicles that may be used
  int tries = 10;    // places to check for one order; more if doors refuse many
  bool hubs = true;  // orders that must use a hub may do so whatever the rule

  // False if no place cheaper than `limit` was found.
  bool Place(int o, int64_t limit, const TcRule& rule) {
    const TcOrder& x = p_.d->orders[o];
    cands_.clear();
    scan_.SetOrder(o);
    int64_t best = limit;
    if (rule.direct && x.direct) Direct(&best);
    int hub = rule.hub;
    if (!x.direct && (hub == -3 || (hub == -1 && hubs))) hub = -2;
    const uint64_t seen = hub == -3 ? Visited() : 0;
    if (hub != -1 && (hub != -3 || seen != 0)) {
      for (int i = 0; i < static_cast<int>(x.hubs.size()); ++i) {
        if (hub >= 0 && x.hubs[i].hub != hub) continue;
        if (hub == -3 && !(seen >> (x.hubs[i].hub & 63) & 1)) continue;
        Through(o, i, best);
        if ((!x.direct || odd_) && p_.d->hubs[x.hubs[i].hub].storage) Alone(o, i, best);
      }
    }
    return Take(o, limit);
  }

 private:
  uint64_t Visited() {  // hubs where some vehicle stops
    uint64_t z = 0;
    for (const int v : used_) z |= scan_.stops().Of(v).visits;
    return z;
  }

  // Every place that improves on the ones before: the others stay as spares.
  void Direct(int64_t* best) {
    Rank(*best, [&](int v) { return scan_.Bound(v); });
    low_.clear();
    const TcOrder& x = p_.d->orders[scan_.order()];
    const int64_t margin = odds_ * (x.var_load + x.var_deliver) + 1;
    const size_t enough = tries;
    for (const auto& [low, v] : rank_) {
      if (low >= *best) break;
      const TcScan::Best& b = scan_.Direct(v, *best);
      if (b.num == 0 || b.at[0].cost >= *best || scan_.Blink()) continue;
      TcCand z;
      for (int i = 0; i < b.num && b.at[i].cost < *best; ++i) {
        z.cost = b.at[i].cost, z.pick = b.at[i].pick, z.unload = b.at[i].unload;
        cands_.push_back(z);
        // Take looks at no more than so many, by cost.
        low_.push_back(z.cost), std::push_heap(low_.begin(), low_.end());
        if (low_.size() > enough) std::pop_heap(low_.begin(), low_.end()), low_.pop_back();
      }
      // With doors held the cheapest place is often refused.
      if (scan_.Sure(v) && tries <= 10) *best = b.at[0].cost;
      if (low_.size() == enough) *best = std::min(*best, low_[0] + margin);
    }
  }

  // Vehicles by the least they can cost.
  template <class Bound>
  void Rank(int64_t limit, const Bound& bound) {
    rank_.clear();
    for (const int v : veh_) {
      const int64_t b = bound(v);
      if (b < limit) rank_.push_back({b, v});
    }
    std::sort(rank_.begin(), rank_.end());
  }

  void Through(int o, int i, int64_t limit) {
    const TcOrder& x = p_.d->orders[o];
    const TcOrderHub& oh = x.hubs[i];
    const TcHub& h = p_.d->hubs[oh.hub];
    Rank(limit, [&](int v) { return half_.FetchBound(o, oh.hub, v); });
    if (rank_.empty()) return;
    const int64_t least = rank_[0].first;
    fetch_rank_.swap(rank_);
    Rank(limit - least, [&](int v) { return half_.BringBound(o, oh.hub, v); });
    bring_.Start(limit - least);
    for (const auto& [b, v] : rank_) {
      if (b >= bring_.limit) break;
      half_.Bring(o, oh, v, &bring_);
    }
    if (bring_.all.empty()) return;
    int64_t ready = kTcInf;
    const int64_t wait = h.storage ? oh.var_drop + oh.buffer : 0;
    for (const TcHalf& a : bring_.all) ready = std::min(ready, a.e + wait);
    fetch_.Start(limit - bring_.all[0].cost);
    for (const auto& [b, v] : fetch_rank_) {
      if (b >= fetch_.limit) break;
      half_.Fetch(o, oh, v, ready, &fetch_);
    }
    for (const TcHalf& a : bring_.all) {
      for (const TcHalf& b : fetch_.all) {
        if (a.cost + b.cost >= limit) break;
        if (a.e + wait > b.f || (!h.storage && b.e > a.f)) continue;
        TcCand z;
        z.a = a, z.b = b, z.hub = i, z.cost = a.cost + b.cost;
        if (a.veh == b.veh) {
          if (s_.nact[a.veh] == 0) {  // two new vehicles of one class
            const int v = spare_[p_.cls[a.veh]];
            if (v < 0) continue;
            z.b.veh = v, z.b.pick = z.b.unload = s_.S0 + v;
          } else if (!h.storage || b.at <= a.at) {
            continue;
          }
        }
        cands_.push_back(z);
      }
    }
  }

  // The same vehicle drops the order at the hub and takes it again: for orders
  // that must not go directly. (With limits on waiting it may also pay for the
  // others, but hardly ever: only with small data.)
  void Alone(int o, int i, int64_t limit) {
    const TcOrderHub& oh = p_.d->orders[o].hubs[i];
    Rank(limit, [&](int v) { return half_.BringBound(o, oh.hub, v); });
    bring_.Start(limit);
    for (const auto& [b, v] : rank_) {
      if (b >= bring_.limit) break;
      if (p_.Allowed(v, p_.d->orders[o].customer)) half_.Bring(o, oh, v, &bring_);
    }
    for (const TcHalf& a : bring_.all) {
      TcLone(s_, scan_.stops().Of(a.veh), scan_.Detour(a.veh), o, i, a, limit,
             &cands_);
    }
  }

  // Tries the candidates by cost until one passes the exact check.
  bool Take(int o, int64_t limit) {
    auto worse = [](const TcCand& a, const TcCand& b) { return a.cost > b.cost; };
    if (pays_) {  // the work is paid too, unless the vehicle would only wait
      for (TcCand& z : cands_) z.cost += Work(o, z);
    }
    if (odd_) scan_.Shuffle(&cands_);  // places of one cost in any order
    std::make_heap(cands_.begin(), cands_.end(), worse);
    for (int i = 0; !cands_.empty() && i < tries; ++i) {
      std::pop_heap(cands_.begin(), cands_.end(), worse);
      TcCand z = cands_.back();
      cands_.pop_back();
      const int64_t before = s_.cost;
      TcState::Mark mark;
      if (!apply_(o, z, &mark)) continue;
      const int64_t real = s_.cost - before;  // with overtime
      if (real < limit && (real <= z.cost || cands_.empty() || real <= cands_.front().cost)) {
        return true;
      }
      s_.Rollback(mark);
      if (real >= limit) continue;
      z.cost = real;
      cands_.push_back(z);
      std::push_heap(cands_.begin(), cands_.end(), worse);
    }
    return false;
  }

  int64_t Work(int o, const TcCand& z) const {
    const TcOrder& x = p_.d->orders[o];
    if (z.hub < 0) {
      const int v = s_.n[z.pick].veh;
      return p_.d->vehicles[v].time_cost * (x.var_load + x.var_deliver);
    }
    const TcOrderHub& h = x.hubs[z.hub];
    return p_.d->vehicles[z.a.veh].time_cost * (x.var_load + h.var_drop) +
           p_.d->vehicles[z.b.veh].time_cost * (h.var_take + x.var_deliver);
  }

  TcState& s_;
  TcApply apply_;
  const TcPrep& p_;
  TcScan& scan_;
  TcHalfScan half_;
  bool pays_ = false, odd_ = false;
  std::vector<int> used_, veh_, spare_, left_;
  int64_t odds_ = 0;  // between the dearest and the cheapest second
  std::vector<int64_t> low_;  // costs of the cheapest candidates, a heap
  std::vector<TcCand> cands_;
  TcHalves bring_, fetch_;
  std::vector<std::pair<int64_t, int>> rank_, fetch_rank_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_PLACE_H_
