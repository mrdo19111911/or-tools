// Cheapest times for the routes of a large plan while works take their turns
// at doors and floors, and breaks and windows stay, as they are now. One
// linear program.
#ifndef TC_POLISH_H_
#define TC_POLISH_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_system.h"

namespace operations_research::ils_tc {

class TcPolish {
 public:
  // Times for the plan and its true cost without penalties. If `stop()` says
  // so, just the present times.
  template <class Stop>
  void Solve(const TcState& s, const TcLimits& lim, const Stop& stop,
             TcTimes* out, int64_t* cost) {
    const TcPrep& p = s.p;
    y_.Build(s, lim);
    std::vector<int64_t> at(s.n.size(), 0), brk(p.V, 0), now(y_.range.size());
    for (const auto& r : y_.routes) {
      at[s.S0 + r.v] = lim.span.Leave(s.n, r.v, at.data(), &brk[r.v]);
      at[s.E0 + r.v] = s.n[s.E0 + r.v].E;
    }
    for (size_t x = 0; x < s.n.size(); ++x) {
      if (y_.var_of[x] >= 0) now[y_.var_of[x]] = at[x];
    }
    std::vector<int64_t> lo, hi;
    for (size_t i = 0; i < y_.range.size(); ++i) {
      for (const auto& [a, b] : y_.range[i]) {
        if (a <= now[i] && now[i] <= b) lo.push_back(a), hi.push_back(b);
      }
    }
    out->at = at, out->brk = brk;
    *cost = y_.base + y_.Price(now);
    if (!y_.pay || lo.size() != y_.range.size()) return;
    std::vector<int> rest(p.V, -1);
    for (const auto& r : y_.routes) {
      const TcVehicle& v = p.d->vehicles[r.v];
      if (!v.has_break) continue;
      const int b = lo.size();
      const int64_t t = brk[r.v];
      rest[r.v] = b;
      lo.push_back(v.brk_lo), hi.push_back(v.brk_hi);
      if (t >= now[r.back]) {
        y_.links.push_back({r.back, b, 0});
      } else if (t + v.brk_dur <= now[r.leave]) {
        y_.links.push_back({b, r.leave, v.brk_dur});
      } else {
        for (const auto& g : r.gaps) {
          if (now[g.a] + g.var > t || t + v.brk_dur > now[g.b]) continue;
          y_.links.push_back({g.a, b, g.var});
          y_.links.push_back({b, g.b, v.brk_dur});
          y_.links.push_back({g.a, g.b, g.var + g.hop + v.brk_dur});
          break;
        }
      }
    }
    if (!Turns(lim, now)) return;
    std::vector<int64_t> x;
    if (!lp_.Solve(lo, hi, y_.links, y_.shifts, stop, &x)) return;
    if (y_.base + y_.Price(x) >= *cost) return;
    *cost = y_.base + y_.Price(x);
    for (size_t i = 0; i < s.n.size(); ++i) {
      if (y_.var_of[i] >= 0) out->at[i] = x[y_.var_of[i]];
    }
    for (int v = 0; v < p.V; ++v) {
      if (rest[v] >= 0) out->brk[v] = x[rest[v]];
    }
  }

 private:
  bool Turns(const TcLimits& lim, const std::vector<int64_t>& now) {
    for (size_t g = 0; g < y_.doors.size(); ++g) {  // each door has its row
      auto& w = y_.doors[g];
      std::sort(w.begin(), w.end(), [&](const auto& a, const auto& b) {
        return now[a.i] != now[b.i] ? now[a.i] < now[b.i] : a.i < b.i;
      });
      std::vector<TcSystem::Work> last(lim.docks.cap[g], {-1, -1, 0});
      for (const auto& x : w) {
        bool in = false;
        for (auto& l : last) {
          if (l.Same(x) || (l.i >= 0 && now[l.last] + l.var > now[x.i])) continue;
          if (l.i >= 0) y_.links.push_back({l.last, x.i, l.var});
          l = x, in = true;
          break;
        }
        if (!in) return false;  // a stop that takes no time now, but may later
      }
    }
    for (auto& w : y_.floors) {
      // Drops keep their order; what has left before a drop still does.
      std::sort(w.begin(), w.end(), [&](const auto& a, const auto& b) {
        return now[a.drop] != now[b.drop] ? now[a.drop] < now[b.drop]
                                          : a.drop < b.drop;
      });
      for (size_t i = 0; i + 1 < w.size(); ++i) {
        y_.links.push_back({w[i].drop, w[i + 1].drop, 0});
      }
      for (const auto& x : w) {
        const int64_t end = now[x.take] + x.var;
        for (const auto& z : w) {
          if (now[z.drop] < end) continue;
          y_.links.push_back({x.take, z.drop, x.var});
          break;
        }
      }
    }
    return true;
  }

  TcSystem y_;
  TcLp lp_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_POLISH_H_
