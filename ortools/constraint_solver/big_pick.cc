#include "big_pick.h"

#include <algorithm>
#include <cmath>
#include <map>

namespace operations_research::ils_tc {

BigPick::BigPick(const TcData& data, uint64_t seed)
    : d_(data), N_(data.orders.size()), V_(data.vehicles.size()),
      L_(data.num_locs),
      c_(data.mats[data.types[data.vehicles[0].type].cost_mat].data()),
      s_(seed * 0x9e3779b97f4a7c15ull + 1), in_(V_, 0) {
  std::map<std::vector<int64_t>, int> ids;
  for (int v = 0; v < V_; ++v) {
    const TcVehicle& x = d_.vehicles[v];
    std::vector<int64_t> key = {
        x.type,      x.first_cost, x.first_time, x.last_cost, x.last_time,
        x.fixed_cost, x.time_cost, x.shift_lo,   x.shift_hi,  x.ot_max,
        x.ot_cost,   x.has_break,  x.brk_dur,    x.brk_lo,    x.brk_hi};
    const int64_t* c = d_.capacity.data() + v * d_.num_dims;
    key.insert(key.end(), c, c + d_.num_dims);
    cls_.push_back(ids.try_emplace(key, ids.size()).first->second);
  }
  num_cls_ = ids.size();
  std::fill(gain_, gain_ + kNumMethods, 0.0);
  std::fill(spent_, spent_ + kNumMethods, 1e-3);
}

uint64_t BigPick::Next() {  // splitmix64
  uint64_t z = (s_ += 0x9e3779b97f4a7c15ull);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
}

void BigPick::Learn(int method, double gain, double cost) {
  gain_[method] = 0.95 * gain_[method] + gain;
  spent_[method] = 0.95 * spent_[method] + cost;
}

// Cost of the way through the customer of order o, over going straight on.
int64_t BigPick::Detour(const BigPlan& plan, int o) const {
  const int v = plan.at[4 * o + kTcDeliver].veh;
  if (v < 0) return d_.orders[o].penalty;
  const auto& a = plan.routes[v].acts;
  const int me = d_.orders[o].customer;
  size_t i = 0;
  while (a[i].order != o || a[i].kind != kTcDeliver) ++i;
  size_t j = i;
  while (i > 0 && a[i].loc == me) --i;
  while (j + 1 < a.size() && a[j].loc == me) ++j;
  const int p = a[i].loc, q = a[j].loc;
  if (q == me) return p == me ? 0 : 2 * C(p, me);
  return C(p, me) + C(me, q) - C(p, q);
}

int BigPick::Seed(const BigPlan& plan, int method,
                  const std::vector<uint8_t>& taken) {
  int best = -1;
  int64_t most = -1;
  int want = method == kDear ? 6 : 1;
  for (int i = 0; i < 40 && want > 0; ++i) {
    const int o = Int(N_);
    const int v = plan.at[4 * o + kTcDeliver].veh;
    if (v < 0 ? method != kDear : taken[v] != 0) continue;
    const int64_t x = method == kDear ? Detour(plan, o) : 0;
    if (x > most) most = x, best = o;
    --want;
  }
  return best;
}

// Orders sorted by nearness to the seed, as the method sees it.
void BigPick::Rank(const BigPlan& plan, int method, int seed) {
  rank_.clear();
  const int c = d_.orders[seed].customer;
  const int depot = d_.orders[seed].depot;
  int hub = -1;
  if (method == kHub) {
    const auto& hs = d_.orders[seed].hubs;
    if (!hs.empty()) hub = d_.hubs[hs[Int(hs.size())].hub].loc;
  }
  const int v = plan.at[4 * seed + kTcDeliver].veh;
  const double a = static_cast<double>(C(depot, c));
  for (int u = 0; u < N_; ++u) {
    const int x = d_.orders[u].customer;
    double key = static_cast<double>(C(c, x) + C(x, c));
    if (method == kAngle) {
      const double b = static_cast<double>(C(depot, x)), e = key / 2;
      if (a > 0 && b > 0) key = -(a * a + b * b - e * e) / (2 * a * b);
    } else if (hub >= 0) {
      key = static_cast<double>(C(hub, x) + C(x, hub));
    } else if (method == kRoute && v >= 0) {
      for (const TcAct& w : plan.routes[v].acts) {
        if (w.kind != kTcDeliver) continue;
        key = std::min(key, static_cast<double>(C(w.loc, x) + C(x, w.loc)));
      }
    }
    rank_.push_back({key, u});
  }
  std::sort(rank_.begin(), rank_.end());
}

// link_: v and every route reached from it over transfers.
void BigPick::Linked(const BigPlan& plan, int v) {
  link_.assign(1, v);
  for (size_t i = 0; i < link_.size(); ++i) {
    for (const TcAct& a : plan.routes[link_[i]].acts) {
      for (const int k : {kTcLoad, kTcDeliver}) {
        const int u = plan.at[4 * a.order + k].veh;
        if (std::find(link_.begin(), link_.end(), u) == link_.end()) {
          link_.push_back(u);
        }
      }
    }
  }
}

// Adds the vehicles that bring goods to the hubs for the group, those with
// most of its orders first.
void BigPick::Feeders(const BigPlan& plan, int most, std::vector<uint8_t>* taken,
                      BigGroup* g) {
  num_.assign(V_, 0);
  for (const int v : g->used) {
    for (const TcAct& a : plan.routes[v].acts) {
      const int u = plan.at[4 * a.order + kTcLoad].veh;
      if (a.kind == kTcTake && !in_[u]) ++num_[u];
    }
  }
  while (true) {
    const int v = std::max_element(num_.begin(), num_.end()) - num_.begin();
    if (num_[v] == 0) return;
    const int more = plan.load[v] - num_[v];
    num_[v] = 0;
    if ((*taken)[v] || g->orders + more > most) continue;
    in_[v] = 1, (*taken)[v] = 1;
    g->used.push_back(v), g->orders += more;
  }
}

bool BigPick::Choose(const BigPlan& plan, int target, bool cut, bool soft, int share,
                     std::vector<uint8_t>* taken, BigGroup* g) {
  g->used.clear(), g->empty.clear(), g->absent.clear(), g->orders = 0;
  constexpr double kEven = 1.0 / static_cast<int>(kNumMethods);
  // Every method keeps a floor of the choices.
  double sum = 0, w[kNumMethods];
  for (int m = 0; m < kNumMethods; ++m) sum += w[m] = weight(m);
  double r = Unit();
  g->method = kNumMethods - 1;
  for (int m = 0; m < kNumMethods; ++m) {
    r -= 0.5 * kEven + 0.5 * (sum > 0 ? w[m] / sum : kEven);
    if (r < 0) {
      g->method = m;
      break;
    }
  }
  const int seed = Seed(plan, g->method, *taken);
  if (seed < 0) return false;
  Rank(plan, g->method, seed);
  std::fill(in_.begin(), in_.end(), 0);
  for (const auto& [key, o] : rank_) {
    if (plan.absent[o]) {
      if (g->absent.size() < 20) g->absent.push_back(o);
      continue;
    }
    const int v = plan.at[4 * o + kTcDeliver].veh;
    if (in_[v]) continue;
    if (cut) {
      link_.assign(1, v);
    } else {
      Linked(plan, v);
    }
    int more = 0;
    bool free = true;
    for (const int u : link_) more += plan.load[u], free &= !(*taken)[u];
    if (soft && g->used.empty() && more > target * 3 / 2) {
      link_.assign(1, v), more = plan.load[v], cut = true;
    }
    const bool first = g->used.empty();
    if (!free || (!first && g->orders + more > target * 5 / 4)) {
      if (first) return false;
      in_[v] = 1;  // not again
      continue;
    }
    for (const int u : link_) {
      in_[u] = 1, (*taken)[u] = 1;
      g->used.push_back(u);
    }
    g->orders += more;
    if (g->orders >= target) break;
  }
  if (g->used.empty()) return false;
  if (cut && Int(2) == 0) Feeders(plan, target * 7 / 4, taken, g);
  cls_seen_.assign(num_cls_, 0);
  const int from = Int(V_);
  for (int i = 0; i < V_; ++i) {
    const int v = (from + i) % V_;
    if (plan.load[v] > 0 || (*taken)[v] || cls_seen_[cls_[v]]) continue;
    if (share > 1 && Int(share) != 0) continue;
    cls_seen_[cls_[v]] = 1, (*taken)[v] = 1;
    g->empty.push_back(v);
  }
  return true;
}
}  // namespace operations_research::ils_tc
