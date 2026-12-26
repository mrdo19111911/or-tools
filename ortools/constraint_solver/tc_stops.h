// Routes as sequences of stops: a flat copy of what the insertion scan reads,
// rebuilt when a route has changed.
#ifndef TC_STOPS_H_
#define TC_STOPS_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_state.h"
#include "tc_time.h"

namespace operations_research::ils_tc {

struct TcStops {
  int m = 0;  // stop 0 is the start point, stop m - 1 the end point
  std::vector<int> first, last;  // nodes
  std::vector<int> loc;
  std::vector<int64_t> arc;    // cost from this stop to the next
  std::vector<int64_t> hop;    // time from this stop to the next
  std::vector<int64_t> E, R;   // first begin, end of the last work
  std::vector<int64_t> F;      // latest begin of the first action
  std::vector<int64_t> work;   // total length of the work
  std::vector<int64_t> peak, left;  // [stop * D + d] load during, after it
  // Extra cost of a stop at a site (TcPrep::site_loc) between stops g and g + 1:
  // via[site * m + g]; via_suf: the least of via[g..]; pass[site]: of all.
  std::vector<int64_t> via, via_suf, pass;
  // [(site - hubs) * hubs + hub] least cost of a stop at a depot, then one at
  // the hub.
  std::vector<int64_t> bring;
  bool hub_part = false;  // via, via_suf, pass of hubs and bring are filled
  uint64_t visits = 0;    // bit h: a stop at hub h (all bits if h > 63)
  // [d] most room in the vehicle when it leaves a depot; without room there an
  // order needs a visit to the depot of its own, which costs at least
  // trip[site], or a round trip from it.
  std::vector<int64_t> room, trip;

  void Clear() {
    m = 0;
    for (auto* x : {&first, &last, &loc}) x->clear();
    for (auto* x : {&arc, &hop, &E, &R, &F, &work, &peak, &left}) x->clear();
  }
};

class TcStopCache {
 public:
  TcStopCache(TcState* state, TcTime* time)
      : s_(*state), t_(*time), p_(state->p), stops_(state->p.V) {
    for (TcStops& x : stops_) x.pass.assign(p_.site_loc.size(), 0);
  }

  // Fills det[g], the extra cost of a stop between stops g and g + 1, and
  // suf[g], the least of det[g..]. Returns suf[0]. `out`, `in`: arcs from and to
  // the new stop.
  static int64_t Detours(const TcStops& r, const int32_t* out,
                         const int32_t* in, int64_t* det, int64_t* suf) {
    int64_t low = kTcInf;
    for (int g = r.m - 2; g >= 0; --g) {
      const int64_t x = int64_t{in[r.loc[g]]} + out[r.loc[g + 1]] - r.arc[g];
      det[g] = x;
      suf[g] = low = x < low ? x : low;
    }
    return low;
  }

  // suf[0] of Detours alone.
  static int64_t Least(const TcStops& r, const int32_t* out,
                       const int32_t* in) {
    int64_t low = kTcInf;
    const int* loc = r.loc.data();
    const int64_t* arc = r.arc.data();
    for (int g = r.m - 2; g >= 0; --g) {
      const int64_t x = int64_t{in[loc[g]]} + out[loc[g + 1]] - arc[g];
      low = x < low ? x : low;
    }
    return low;
  }

  // True if order o cannot join a load at a depot in this route.
  bool Full(const TcStops& r, int o) const {
    for (int d = 0; d < s_.D; ++d) {
      if (p_.Q(o)[d] > r.room[d]) return true;
    }
    return false;
  }

  const TcStops& Of(int v) {
    if (s_.dirty[v]) Build(v);
    return stops_[v];
  }
  // The same with all that is there about hubs, which costs as much again.
  const TcStops& WithHubs(int v) {
    if (s_.dirty[v]) Build(v);
    TcStops& r = stops_[v];
    if (!r.hub_part) {
      for (int h = 0; h < p_.H; ++h) Site(v, h, &r);
      Bring(v, &r);
      r.hub_part = true;
    }
    return r;
  }

 private:
  void Site(int v, int i, TcStops* r) const {
    const size_t at = p_.site_loc[i], W = p_.W;
    r->pass[i] = p_.Allowed(v, at)
                     ? Detours(*r, p_.cost[v] + at * W, p_.cost_in[v] + at * W,
                               &r->via[static_cast<size_t>(i) * r->m],
                               &r->via_suf[static_cast<size_t>(i) * r->m])
                     : kTcInf;
  }

  void Build(int v) {
    TcStops& r = stops_[v];
    r.Clear();
    const int D = s_.D;
    const bool loose = p_.d->vehicles[v].has_break || p_.slack.any;
    if (loose) BuildLoose(v);
    for (int x = s_.S0 + v; x >= 0;) {
      const TcNode* a = &s_.n[x];
      r.first.push_back(x), r.loc.push_back(a->loc);
      r.E.push_back(loose ? e_[r_index_] : a->E);
      r.F.push_back(loose ? f_[r_index_] : a->F);
      int64_t work = a->var;
      const size_t base = r.peak.size();
      const int64_t* l = s_.load.data() + static_cast<size_t>(x) * D;
      const bool real = x < s_.S0;
      for (int d = 0; d < D; ++d) r.peak.push_back(real ? l[d] : 0);
      while (real && s_.n[a->next].loc == a->loc) {
        x = a->next, a = &s_.n[x];
        l = s_.load.data() + static_cast<size_t>(x) * D;
        work += a->var;
        ++r_index_;
        for (int d = 0; d < D; ++d) {
          r.peak[base + d] = std::max(r.peak[base + d], l[d]);
        }
      }
      for (int d = 0; d < D; ++d) r.left.push_back(real ? l[d] : 0);
      r.R.push_back((loose ? e_[r_index_] : a->E) + a->var);
      r.last.push_back(x), r.work.push_back(work);
      ++r.m, ++r_index_;
      x = a->next;
    }
    r_index_ = 0;
    const int32_t* c = p_.cost[v];
    const int32_t* t = p_.time[v];
    const size_t W = p_.W;
    const bool empty = s_.nact[v] == 0;
    for (int g = 0; g + 1 < r.m; ++g) {
      r.arc.push_back(empty ? 0 : c[r.loc[g] * W + r.loc[g + 1]]);
      r.hop.push_back(t[r.loc[g] * W + r.loc[g + 1]]);
    }
    const int num_sites = p_.site_loc.size();
    r.via.assign(static_cast<size_t>(num_sites) * r.m, kTcInf);
    r.via_suf.assign(r.via.size(), kTcInf);
    r.trip.assign(num_sites, kTcInf), r.room.assign(D, -1);
    r.hub_part = false, r.visits = 0;
    for (const int l : r.loc) {
      if (l < p_.L) r.visits |= p_.hubs_at[l];
    }
    for (int i = p_.H; i < num_sites; ++i) {
      Site(v, i, &r);
      if (r.pass[i] >= kTcInf) continue;
      const size_t at = p_.site_loc[i];
      const int64_t* via = &r.via[static_cast<size_t>(i) * r.m];
      for (int g = 0; g + 1 < r.m; ++g) {
        if (r.loc[g] == static_cast<int>(at)) {
          for (int d = 0; d < D; ++d) {
            r.room[d] = std::max(r.room[d], p_.Cap(v)[d] - r.left[g * D + d]);
          }
        } else if (r.loc[g + 1] != static_cast<int>(at)) {
          r.trip[i] = std::min(r.trip[i], via[g]);
        }
      }
    }
    s_.Built(v);
  }

  void Bring(int v, TcStops* r) const {
    const int H = p_.H, num = p_.site_loc.size(), m = r->m;
    r->bring.assign(static_cast<size_t>(num - H) * H, kTcInf);
    for (int i = H; i < num; ++i) {
      for (int h = 0; h < H; ++h) {
        if (r->pass[i] >= kTcInf || r->pass[h] >= kTcInf) continue;
        const int depot = p_.site_loc[i], hub = p_.site_loc[h];
        const int64_t* a = &r->via[static_cast<size_t>(i) * m];
        const int64_t* b = &r->via[static_cast<size_t>(h) * m];
        const int32_t* c = p_.cost_in[v] + static_cast<size_t>(depot) * p_.W;
        const int32_t* d = p_.cost[v] + static_cast<size_t>(hub) * p_.W;
        const int64_t arc = p_.cost[v][static_cast<size_t>(depot) * p_.W + hub];
        int64_t before = kTcInf, best = kTcInf;
        for (int g = 0; g + 1 < m; ++g) {
          if (r->loc[g] == depot) before = 0;
          best = std::min({best, before + b[g],
                           c[r->loc[g]] + arc + d[r->loc[g + 1]] - r->arc[g]});
          before = std::min(before, a[g]);
        }
        r->bring[static_cast<size_t>(i - H) * H + h] = best;
      }
    }
  }

  // Times as if the vehicle had no break and could wait as long as it liked:
  // bounds that hold wherever the break moves. The exact check comes with the insertion itself.
  void BuildLoose(int v) {
    e_.clear(), at_.clear();
    const int k = p_.vtype[v];
    const int32_t* t = p_.time[v];
    int64_t r = p_.d->vehicles[v].shift_lo;
    for (int x = s_.S0 + v; x >= 0; x = s_.n[x].next) {
      const TcNode& a = s_.n[x];
      if (x < s_.S0) {
        r += t[static_cast<size_t>(s_.n[a.prev].loc) * p_.W + a.loc];
        if (a.mate >= 0) {
          const TcNode& m = s_.n[a.mate];
          if (a.sync) {
            r = std::max(r, t_.Arrive(a.mate));
          } else if ((x & 3) == kTcTake && m.veh != v) {
            r = std::max(r, m.E + m.var + a.lag);
          }
        }
        r = std::min(a.E, p_.Up(k, a.loc, std::max(r, p_.slack.any ? 0 : a.floor), a.var));
      } else if (x >= s_.E0) {
        r += t[static_cast<size_t>(s_.n[a.prev].loc) * p_.W + a.loc];
      }
      at_.push_back(x), e_.push_back(r);
      r += a.var;
    }
    f_.assign(at_.size(), kTcInf);
    int64_t f = s_.EndLimit(v);
    f_.back() = f;
    for (int i = static_cast<int>(at_.size()) - 2; i > 0; --i) {
      const TcNode& a = s_.n[at_[i]];
      f -= t[static_cast<size_t>(a.loc) * p_.W + s_.n[a.next].loc] + a.var;
      if (a.mate >= 0) {
        const TcNode& m = s_.n[a.mate];
        if (a.sync) {
          f = std::min(f, t_.Depart(a.mate) - m.var);
        } else if ((at_[i] & 3) == kTcDrop && m.veh != v) {
          f = std::min(f, m.F - a.lag - a.var);
        }
      }
      f = std::max(a.F, p_.Down(k, a.loc, f, a.var));
      f_[i] = f;
    }
  }

  TcState& s_;
  TcTime& t_;
  const TcPrep& p_;
  std::vector<TcStops> stops_;
  std::vector<int> at_;
  std::vector<int64_t> e_, f_;
  int r_index_ = 0;
};

}  // namespace operations_research::ils_tc

#endif  // TC_STOPS_H_
