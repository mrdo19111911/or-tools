// Doors: at a location with docks > 0 at most so many works at a time. The two
// sides of a direct transfer take a door each. Locations of one dock group count
// together. With dock_hold a whole stop is one use of a door.
#ifndef TC_DOCK_H_
#define TC_DOCK_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_level.h"

namespace operations_research::ils_tc {

class TcDocks {
 public:
  explicit TcDocks(const TcPrep& p) : at(p.L, -1), p_(p), hold_(p.L, 0) {
    std::vector<int> first;  // [group] its first location
    for (int l = 0; l < p.L; ++l) {
      // A vehicle does one thing at a time: more doors than vehicles are free.
      if (p.d->docks[l] <= 0 || p.d->docks[l] >= p.V) continue;
      const int k = p.d->dock_group.empty() ? -1 : p.d->dock_group[l];
      for (size_t i = 0; k >= 0 && i < first.size(); ++i) {
        if (p.d->dock_group[first[i]] == k) at[l] = i;
      }
      if (at[l] < 0) {
        at[l] = who.size(), first.push_back(l);
        who.emplace_back(), cap.push_back(p.d->docks[l]);
      }
      if (!p.d->dock_hold.empty()) hold_[l] = p.d->dock_hold[l] != 0;
      holds |= hold_[l] != 0;
    }
    if (who.empty()) return;
    for (int o = 0; o < p.N; ++o) {
      const TcOrder& x = p.d->orders[o];
      Add(x.depot, 4 * o + kTcLoad);
      Add(x.customer, 4 * o + kTcDeliver);
      for (const TcOrderHub& h : x.hubs) {
        Add(p.d->hubs[h.hub].loc, 4 * o + kTcDrop);
        Add(p.d->hubs[h.hub].loc, 4 * o + kTcTake);
      }
    }
    for (std::vector<int>& w : who) {  // two hubs may be in one group
      std::sort(w.begin(), w.end());
      w.erase(std::unique(w.begin(), w.end()), w.end());
    }
  }

  // The uses of group i in the present plan, only those under way between lo
  // and hi.
  void Collect(const TcState& s, int i, int64_t lo, int64_t hi,
               std::vector<TcJob>* out) const {
    static constexpr int64_t kNeed[3] = {0, 1, 2};
    out->clear();
    for (const int x : who[i]) {
      const TcNode& a = s.n[x];
      if (a.veh < 0 || at[a.loc] != i) continue;
      TcJob j;
      j.x = x, j.t = a.E;
      if (hold_[a.loc]) {
        if (Joined(s, a.prev, x)) continue;  // not the first of its stop
        const int z = Last(s, x);
        j.need = &kNeed[1], j.release = s.n[z].E + s.n[z].var;
        if (j.release == j.t) continue;
        j.min_len = Length(s, x, z);
      } else {
        if (a.var == 0 || (a.sync && (x & 3) == kTcTake)) continue;
        j.min_len = a.var, j.need = &kNeed[a.sync ? 2 : 1];
      }
      if (j.t < hi && j.End() > lo) out->push_back(j);
    }
  }

  // --- Stops, where doors are held.
  bool Holds(int loc) const { return hold_[loc] != 0; }
  // Are x and y, one after the other in a route, one stop?
  bool Joined(const TcState& s, int x, int y) const {
    if (x >= s.S0 || y >= s.S0) return false;
    const int a = s.n[x].loc, b = s.n[y].loc;
    return at[a] >= 0 && at[a] == at[b] && hold_[a] && hold_[b];
  }
  int First(const TcState& s, int x) const {
    while (Joined(s, s.n[x].prev, x)) x = s.n[x].prev;
    return x;
  }
  int Last(const TcState& s, int x) const {
    while (Joined(s, x, s.n[x].next)) x = s.n[x].next;
    return x;
  }
  // Stops that wait between two works take their doors as late as their last
  // work allows: a floor for the first one.
  void Late(const TcState& s, std::vector<TcJob>* jobs) const {
    for (TcJob& j : *jobs) {
      if (!hold_[s.n[j.x].loc] || j.release <= j.t + j.min_len) continue;
      int x = Last(s, j.x);
      int64_t t = s.n[x].E;
      while (x != j.x && t > -kTcInf) {
        const int y = s.n[x].prev;
        const TcNode& a = s.n[y];
        t = std::min(t - Hop(s, y, x) - a.var, a.F);  // F knows breaks and hubs
        t = p_.Down(p_.vtype[a.veh], a.loc, t, a.var);
        x = y;
      }
      if (t > j.t) j.t = j.floor = t;
    }
  }

  // Seconds that doors are in use, all groups together.
  int64_t Held(const TcState& s, std::vector<TcJob>* jobs) const {
    int64_t sum = 0;
    for (size_t i = 0; i < who.size(); ++i) {
      Collect(s, i, -kTcInf, kTcInf, jobs);
      for (const TcJob& j : *jobs) sum += j.End() - j.t;
    }
    return sum;
  }

  std::vector<int> at;                // [loc] group or -1
  std::vector<std::vector<int>> who;  // [group] nodes that may work there
  std::vector<int64_t> cap;           // [group]
  bool holds = false;                 // any location with dock_hold

 private:
  void Add(int loc, int x) {
    if (at[loc] >= 0) who[at[loc]].push_back(x);
  }
  int64_t Hop(const TcState& s, int x, int y) const {
    return p_.time[s.n[x].veh][static_cast<size_t>(s.n[x].loc) * p_.W + s.n[y].loc];
  }
  int64_t Length(const TcState& s, int x, int z) const {
    int64_t sum = s.n[z].var;
    for (; x != z; x = s.n[x].next) sum += s.n[x].var + Hop(s, x, s.n[x].next);
    return sum;
  }
  const TcPrep& p_;
  std::vector<uint8_t> hold_;  // [loc]
};

}  // namespace operations_research::ils_tc

#endif  // TC_DOCK_H_
