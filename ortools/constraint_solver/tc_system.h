// The times of a plan as unknowns: ranges and links x[b] >= x[a] + w, for the
// routes as they are. Doors, floor space and breaks are up to the user
// (TcExact tries all ways, TcPolish keeps the present one).
#ifndef TC_SYSTEM_H_
#define TC_SYSTEM_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_limits.h"
#include "tc_lp.h"
#include "tc_state.h"

namespace operations_research::ils_tc {

struct TcSystem {
  using Range = std::pair<int64_t, int64_t>;
  struct Gap {
    int a, b;          // unknowns
    int64_t var, hop;  // work of a, then the arc
  };
  struct Route {
    int v, leave, back;
    std::vector<Gap> gaps;
  };
  struct Work {  // at a door
    int i, last;  // the same but for a stop of several works that holds it
    int64_t var;  // of the last one
    bool Same(const Work& w) const { return i == w.i && last == w.last; }
  };
  struct Stay {  // on a floor
    int drop, take;
    int64_t var;  // of the take
    const int64_t* q;
  };

  std::vector<std::vector<Range>> range;  // [unknown] sorted; none: no way
  std::vector<TcLink> links;
  std::vector<Route> routes;
  std::vector<TcShift> shifts;
  std::vector<std::vector<Work>> doors;  // [dock group]
  std::vector<std::vector<Stay>> floors;  // [stock group]
  std::vector<int> var_of;  // [node]
  int64_t base = 0;  // cost apart from pay by the hour and overtime
  bool pay = false, possible = true;

  void Build(const TcState& s, const TcLimits& lim) {
    const TcPrep& p = s.p;
    range.clear(), links.clear(), routes.clear(), shifts.clear();
    doors.assign(lim.docks.who.size(), {});
    floors.assign(lim.stocks.who.size(), {});
    var_of.assign(s.n.size(), -1);
    base = s.cost, pay = false, possible = true;
    for (int v = 0; v < p.V; ++v) {
      if (s.nact[v] == 0) continue;
      const TcVehicle& veh = p.d->vehicles[v];
      Route r;
      r.v = v, r.leave = New(veh.shift_lo, std::min(veh.leave_hi, s.EndLimit(v)));
      int a = r.leave, from = s.S0 + v;
      int64_t var = 0, hops = 0;
      for (int x = s.n[from].next;; x = s.n[x].next) {
        const TcNode& n = s.n[x];
        const int64_t hop =
            p.time[v][static_cast<size_t>(s.n[from].loc) * p.W + n.loc];
        const int b = x >= s.E0 ? New(veh.shift_lo, s.EndLimit(v)) : Of(s, x);
        links.push_back({a, b, var + hop});
        if (p.starts || p.slack.any) {
          const int64_t most = from >= s.S0     ? veh.slack_start
                               : !p.slack.any ? kTcNoLimit
                                              : p.slack.After(from, s.n[from].loc);
          if (most < kTcNoLimit) links.push_back({b, a, -(var + hop + most)});
        }
        r.gaps.push_back({a, b, var, hop});
        hops += hop;
        if (x >= s.E0) {
          r.back = b;
          break;
        }
        const int k = x & 3;
        if (k == kTcTake && !n.sync) {
          links.push_back({Of(s, n.mate), b, s.n[n.mate].var + n.lag});
        }
        const int l = n.loc;
        if (lim.docks.at[l] >= 0) {
          std::vector<Work>& all = doors[lim.docks.at[l]];
          if (lim.docks.Joined(s, from, x)) {
            all.back().last = b, all.back().var = n.var;
          } else if (n.var > 0 || lim.docks.Joined(s, x, n.next)) {
            all.push_back({b, b, n.var});
          }
        }
        if (k == kTcDrop && lim.stocks.at[l] >= 0) {
          floors[lim.stocks.at[l]].push_back(
              {b, Of(s, n.mate), s.n[n.mate].var, p.Q(x >> 2)});
        }
        a = b, var = n.var, from = x;
      }
      shifts.push_back({r.leave, r.back, veh.time_cost, veh.shift_hi, veh.ot_cost});
      pay |= veh.time_cost != 0;
      base -= s.n[s.S0 + v].lag + s.Overtime(v, s.n[s.E0 + v].E) +
              hops * veh.time_cost;
      var_of[s.S0 + v] = r.leave, var_of[s.E0 + v] = r.back;
      routes.push_back(std::move(r));
    }
  }

  int New(int64_t lo, int64_t hi) {
    range.push_back({{lo, hi}});
    return range.size() - 1;
  }

  // Pay by the hour and overtime at x.
  int64_t Price(const std::vector<int64_t>& x) const {
    int64_t c = 0;
    for (const TcShift& s : shifts) {
      c += s.pay * (x[s.to] - x[s.from]) +
           s.over * std::max<int64_t>(0, x[s.to] - s.end);
    }
    return c;
  }

  // The least solution; false if there is none.
  bool Least(std::vector<int64_t>* out) const {
    std::vector<int64_t>& x = *out;
    x.clear();
    size_t rounds = 1;
    for (const auto& r : range) {
      if (r.empty()) return false;
      x.push_back(r[0].first), rounds += r.size() - 1;
    }
    for (rounds *= range.size() + 1; rounds-- > 0;) {
      bool moved = false;
      for (const TcLink& l : links) {
        const int64_t t = x[l.a] + l.w;
        if (t <= x[l.b]) continue;
        moved = true;
        const auto& r = range[l.b];
        size_t i = 0;
        while (i < r.size() && r[i].second < t) ++i;
        if (i == r.size()) return false;
        x[l.b] = std::max(t, r[i].first);
      }
      if (!moved) return true;
    }
    return false;  // a circle of waits
  }

 private:
  // The unknown of action x; a direct transfer has one for both sides.
  int Of(const TcState& s, int x) {
    if (var_of[x] >= 0) return var_of[x];
    const TcNode& a = s.n[x];
    std::vector<Range> r = Open(s, x);
    if (a.sync) {
      std::vector<Range> both;
      for (const Range& i : r) {
        for (const Range& j : Open(s, a.mate)) {
          const Range k = {std::max(i.first, j.first),
                           std::min(i.second, j.second)};
          if (k.first <= k.second) both.push_back(k);
        }
      }
      r.swap(both);
      var_of[a.mate] = range.size();
    }
    possible &= !r.empty();
    range.push_back(r);
    return var_of[x] = range.size() - 1;
  }
  std::vector<Range> Open(const TcState& s, int x) const {
    const TcData& d = *s.p.d;
    const TcNode& a = s.n[x];
    const int k = s.p.vtype[a.veh] * s.p.L + a.loc;
    std::vector<Range> r;
    for (int w = d.win_begin[k]; w < d.win_begin[k + 1]; ++w) {
      if (d.win[w].lo + a.var <= d.win[w].hi) {
        r.push_back({d.win[w].lo, d.win[w].hi - a.var});
      }
    }
    return r;
  }
};

}  // namespace operations_research::ils_tc

#endif  // TC_SYSTEM_H_
