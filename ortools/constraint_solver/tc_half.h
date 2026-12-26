// The two halves of a trip through a hub, each scanned on its own: depot ->
// hub by one vehicle, hub -> customer by another. TcPlacer pairs them up.
#ifndef TC_HALF_H_
#define TC_HALF_H_

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

#include "tc_scan.h"

namespace operations_research::ils_tc {

// One half: load + drop, or take + deliver.
struct TcHalf {
  int64_t cost = 0;
  int veh = -1;
  int pick = -1, unload = -1;  // nodes after which to link
  int hub_stop = -1;           // first node of the hub stop joined, or -1
  int at = -1;                 // stop index of the action at the hub
  int64_t e = 0, f = 0;        // range of its begin
};

// The cheapest halves found, by cost.
struct TcHalves {
  static constexpr int kMax = 6;
  std::vector<TcHalf> all;
  int64_t limit = 0;  // costs of interest are below

  void Start(int64_t most) { all.clear(), limit = most; }
  void Keep(const TcHalf& h) {
    size_t i = all.size();
    if (i == kMax) {
      --i;
    } else {
      all.emplace_back();
    }
    for (; i > 0 && all[i - 1].cost > h.cost; --i) all[i] = all[i - 1];
    all[i] = h;
    if (all.size() == kMax) limit = std::min(limit, all.back().cost);
  }
};

class TcHalfScan {
 public:
  TcHalfScan(TcState* state, TcScan* scan)
      : s_(*state), p_(state->p), scan_(*scan),
        mask_(TcMask(static_cast<size_t>(p_.N) * p_.V * p_.H, kMost)),
        memo_(2 * std::min(static_cast<size_t>(p_.N) * p_.V * p_.H, kMost)),
        of_(~mask_ == 0 ? 0 : kMost, -1) {}

  int64_t Open(int v) const {
    return s_.nact[v] == 0 ? p_.d->vehicles[v].fixed_cost : 0;
  }
  // Lower bounds of the costs of the two halves in route v.
  int64_t BringBound(int o, int hub, int v) {
    const int depot = p_.d->orders[o].depot, i = p_.site_of[depot];
    const TcStops& r = scan_.stops().WithHubs(v);
    int64_t low = r.bring[static_cast<size_t>(i - p_.H) * p_.H + hub];
    if (low < kTcInf && scan_.stops().Full(r, o)) {
      const int32_t* c = p_.cost[v];
      const size_t at = p_.d->hubs[hub].loc, W = p_.W;
      low = std::max(low, std::min(r.trip[i], int64_t{c[depot * W + at]} +
                                                  c[at * W + depot]));
    }
    return low + Open(v);
  }
  int64_t FetchBound(int o, int hub, int v) {
    const TcStops& r = scan_.stops().WithHubs(v);
    const int64_t of = (static_cast<int64_t>(o) * p_.H + hub) * p_.V + v;
    const size_t at = of & mask_;
    Bound* two = &memo_[2 * at];
    if (!of_.empty() && of_[at] != of) of_[at] = of, two[0] = two[1] = Bound();
    if (two[0].version == s_.version[v]) return two[0].cost;
    std::swap(two[0], two[1]);
    if (two[0].version == s_.version[v]) return two[0].cost;
    Bound& b = two[0];
    b.version = s_.version[v];
    b.cost = kTcInf;
    const int c = p_.d->orders[o].customer;
    if (r.pass[hub] >= kTcInf || !p_.Allowed(v, c)) return b.cost;
    const TcDetour& d = scan_.Detour(v);
    const size_t hl = p_.d->hubs[hub].loc, W = p_.W;
    const int32_t *Cc = p_.cost[v] + c * W, *Cih = p_.cost_in[v] + hl * W;
    const int64_t* via = &r.via[static_cast<size_t>(hub) * r.m];
    const int64_t arc = p_.cost[v][hl * W + c];
    int64_t before = kTcInf, best = kTcInf;  // cheapest visit up to here
    for (int g = 0; g + 1 < r.m; ++g) {
      if (r.loc[g] == static_cast<int>(hl)) before = 0;
      best = std::min(
          {best, before + d.det[g],
           Cih[r.loc[g]] + arc + Cc[r.loc[g + 1]] - r.arc[g]});
      before = std::min(before, via[g]);
    }
    return b.cost = best + Open(v);
  }

  // Load at the depot and drop at the hub.
  void Bring(int o, const TcOrderHub& oh, int v, TcHalves* out) {
    const TcOrder& x = p_.d->orders[o];
    if (!p_.Allowed(v, x.depot)) return;
    const int64_t open = Open(v);
    const TcStops& r = scan_.stops().WithHubs(v);
    const int hl = p_.d->hubs[oh.hub].loc, w = x.depot;
    const int64_t* det = &r.via[static_cast<size_t>(oh.hub) * r.m];
    const int64_t* suf = &r.via_suf[static_cast<size_t>(oh.hub) * r.m];
    const int64_t* via = &r.via[static_cast<size_t>(p_.site_of[w]) * r.m];
    const size_t W = p_.W;
    const int32_t *Ch = p_.cost[v] + hl * W, *Th = p_.time[v] + hl * W;
    const int32_t *Cw = p_.cost[v] + w * W, *Tw = p_.time[v] + w * W;
    const int32_t *Ciw = p_.cost_in[v] + w * W, *Tiw = p_.time_in[v] + w * W;
    const int32_t* Tih = p_.time_in[v] + hl * W;
    const int k = p_.vtype[v], m = r.m;
    const int64_t *q = p_.Q(o), *cap = p_.Cap(v), var = oh.var_drop;
    TcHalf z;
    z.veh = v;
    // Drop at stop g (join), or between g and g + 1; reached at a.
    auto drop = [&](int g, bool join, int64_t a, int64_t cost) {
      if (!join && r.loc[g + 1] == hl) return;
      z.e = p_.Up(k, hl, a, var);
      z.f = p_.Down(
          k, hl, r.F[g + 1] - (join ? r.hop[g] : Th[r.loc[g + 1]]) - var, var);
      if (z.e > z.f || scan_.Blink()) return;
      z.cost = cost, z.unload = r.last[g], z.at = g;
      z.hub_stop = join ? r.first[g] : -1;
      out->Keep(z);
    };
    for (int g = 0; g + 1 < m; ++g) {
      const int i = r.loc[g], j = r.loc[g + 1];
      const bool at = i == w, front = !at && j == w;
      const int64_t pc = at ? open : open + via[g];
      const int64_t same = at ? open + det[g]
                              : open + Ciw[i] + Cw[hl] + Ch[j] - r.arc[g];
      const bool later = !front && g + 2 < m && pc + suf[g + 1] < out->limit;
      if (same >= out->limit && !later) continue;
      if (!scan_.Fits(r.left, g, q, cap)) continue;
      int64_t t = p_.Up(k, w, r.R[g] + (at ? 0 : Tiw[i]), x.var_load);
      if (t >= kTcInf) break;
      t += x.var_load;
      z.pick = r.last[g];
      if (same < out->limit) drop(g, false, t + Tw[hl], same);
      if (!later) continue;
      int64_t a = t + Tw[j];
      for (int h = g + 1; h + 1 < m; ++h) {
        if (pc + suf[h] >= out->limit || a > r.F[h]) break;
        if (r.loc[h] == hl) drop(h, true, a, pc);
        if (!scan_.Fits(r.peak, h, q, cap)) break;
        t = a <= r.E[h] ? r.R[h] : std::max(r.R[h], a + r.work[h]);
        if (pc + det[h] < out->limit && r.loc[h] != hl) {
          drop(h, false, t + Tih[r.loc[h]], pc + det[h]);
        }
        a = t + r.hop[h];
      }
    }
  }

  // Take at the hub, not before `ready`, and deliver to the customer.
  void Fetch(int o, const TcOrderHub& oh, int v, int64_t ready, TcHalves* out) {
    const TcOrder& x = p_.d->orders[o];
    const int64_t open = Open(v);
    const TcStops& r = scan_.stops().WithHubs(v);
    const TcDetour& d = scan_.Detour(v);
    const int64_t *det = d.det.data(), *suf = d.suf.data();
    const int hl = p_.d->hubs[oh.hub].loc, c = x.customer;
    const int64_t* via = &r.via[static_cast<size_t>(oh.hub) * r.m];
    const size_t W = p_.W;
    const int32_t *Cih = p_.cost_in[v] + hl * W, *Tih = p_.time_in[v] + hl * W;
    const int32_t *Cc = p_.cost[v] + c * W, *Tc = p_.time[v] + c * W;
    const int32_t *Th = p_.time[v] + hl * W, *Tic = p_.time_in[v] + c * W;
    const int64_t arc = p_.cost[v][hl * W + c], dur = x.var_deliver;
    const int k = p_.vtype[v], m = r.m;
    const int64_t *q = p_.Q(o), *cap = p_.Cap(v), var = oh.var_take;
    TcHalf z;
    z.veh = v;
    for (int g = 0; g + 1 < m; ++g) {
      const int i = r.loc[g], j = r.loc[g + 1];
      const bool at = i == hl, front = !at && j == hl;
      const int64_t pc = at ? open : open + via[g];
      const int64_t same =
          at ? open + det[g] : open + Cih[i] + arc + Cc[j] - r.arc[g];
      const bool later = !front && g + 2 < m && pc + suf[g + 1] < out->limit;
      if (same >= out->limit && !later) continue;
      if (!scan_.Fits(r.left, g, q, cap)) continue;
      const int64_t come = at ? r.R[g - 1] + r.hop[g - 1] : r.R[g] + Tih[i];
      z.e = p_.Up(k, hl, std::max(ready, come), var);
      if (z.e >= kTcInf) break;
      int64_t t = z.e + var;
      if (at) t = std::max(t, r.R[g]);
      z.pick = r.last[g], z.at = g, z.hub_stop = at ? r.first[g] : -1;
      if (same < out->limit) {
        const int64_t late = p_.Down(k, c, r.F[g + 1] - Tc[j] - dur, dur);
        if (p_.Up(k, c, t + Th[c], dur) <= late && !scan_.Blink()) {
          z.f = p_.Down(k, hl, late - Th[c] - var, var);
          z.cost = same, z.unload = r.last[g];
          if (z.e <= z.f) out->Keep(z);
        }
      }
      if (!later) continue;
      int64_t a = t + Th[j];
      z.f = p_.Down(k, hl, r.F[g + 1] - Th[j] - var, var);
      if (z.e > z.f) continue;
      for (int h = g + 1; h + 1 < m; ++h) {
        if (pc + suf[h] >= out->limit || a > r.F[h] ||
            !scan_.Fits(r.peak, h, q, cap)) {
          break;
        }
        t = a <= r.E[h] ? r.R[h] : std::max(r.R[h], a + r.work[h]);
        if (pc + det[h] < out->limit) {
          const int64_t u = p_.Up(k, c, t + Tic[r.loc[h]], dur);
          if (u + dur + Tc[r.loc[h + 1]] <= r.F[h + 1] && !scan_.Blink()) {
            z.cost = pc + det[h], z.unload = r.last[h];
            out->Keep(z);
          }
        }
        a = t + r.hop[h];
      }
    }
  }

 private:
  struct Bound {
    int64_t cost = 0;
    uint64_t version = 0;
  };
  static constexpr size_t kMost = size_t{1} << 21;
  TcState& s_;
  const TcPrep& p_;
  TcScan& scan_;
  size_t mask_;
  std::vector<Bound> memo_;  // [2 * place], two versions of the route
  std::vector<int64_t> of_;  // [place] whose it is, as in TcScan
};

}  // namespace operations_research::ils_tc

#endif  // TC_HALF_H_
