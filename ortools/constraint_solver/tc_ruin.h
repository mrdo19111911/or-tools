// Chooses which orders to take out of the routes, and how they may come back.
#ifndef TC_RUIN_H_
#define TC_RUIN_H_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "tc_dock.h"
#include "tc_place.h"
#include "tc_scan.h"
#include "tc_state.h"

namespace operations_research::ils_tc {

class TcRuin {
 public:
  TcRuin(TcState* state, TcRng* rng)
      : s_(*state), p_(state->p), rng_(*rng), out_mark_(state->p.N, 0),
        route_mark_(state->p.V, 0) {}

  double avg_removed = 10;
  int max_string = 10;
  double route_share = 0.05;
  bool hubs = false;  // moves around hubs allowed
  double hub_share = 1.0;  // how many of them, 1: most
  // Set while many orders are left out: aim at those, and at crowded doors.
  const std::vector<int>* absent = nullptr;
  const TcDocks* docks = nullptr;

  // Fills *out with orders in routes; sets the rule for the whole recreate
  // step (`group`: the rule holds only for the orders in *out).
  void Choose(std::vector<int>* out, TcRule* rule) {
    out->clear();
    ++epoch_;
    *rule = TcRule();
    if (!hubs) rule->hub = -1;
    const double r = rng_.Unit();
    const double a = hubs ? 0.14 * hub_share : 0, b = a + (hubs ? 0.08 * hub_share : 0);
    if (r < a) {
      Cluster(out, rule);
    } else if (r < b) {
      HubStop(out, rule);
    } else if (r < b + route_share) {
      Route(out, rule);
    }
    if (out->empty() && absent != nullptr && !absent->empty()) {
      const double z = rng_.Unit();
      if (z < 0.3) {
        Strings((*absent)[rng_.Int(absent->size())], out);
      } else if (z < 0.5) {
        Doors(out);
      }
    }
    if (out->empty()) Strings(rng_.Int(p_.N), out);
  }

  // Orders around customer o, which itself may be in no route.
  void Near(int o, std::vector<int>* out) {
    out->clear();
    ++epoch_;
    Strings(o, out);
  }

 private:
  void Add(int o, std::vector<int>* out) {
    if (out_mark_[o] == epoch_ || !s_.InRoute(o)) return;
    out_mark_[o] = epoch_;
    out->push_back(o);
  }

  // Loads at the doors of one depot (or of its group) within half an hour.
  void Doors(std::vector<int>* out) {
    if (docks->who.empty()) return;
    const std::vector<int>& w = docks->who[rng_.Int(docks->who.size())];
    int x = -1;
    for (int i = 0; i < 20 && x < 0; ++i) {
      const int y = w[rng_.Int(w.size())];
      if ((y & 3) == kTcLoad && s_.n[y].veh >= 0) x = y;
    }
    if (x < 0) return;
    const int64_t t = s_.n[x].E;
    const size_t most = 1 + rng_.Int(static_cast<int>(2 * avg_removed));
    const double part = 0.3 + 0.7 * rng_.Unit();
    const size_t from = rng_.Int(w.size());
    for (size_t i = 0; i < w.size() && out->size() < most; ++i) {
      const int y = w[(from + i) % w.size()];
      if ((y & 3) != kTcLoad || s_.n[y].veh < 0) continue;
      if (std::abs(s_.n[y].E - t) <= 1800 && rng_.Unit() < part) Add(y >> 2, out);
    }
  }

  // Adjacent string removal (SISR), on the deliveries of each route.
  void Strings(int seed, std::vector<int>* out) {
    const int N = p_.N;
    const int used = std::max<int>(1, p_.V - std::count(s_.nact.begin(),
                                                        s_.nact.end(), 0));
    const double per_route = static_cast<double>(N) / used;
    const double ls = std::min<double>(max_string, per_route);
    const double ks = 4.0 * avg_removed / (1.0 + ls) - 1.0;
    int routes = static_cast<int>(rng_.Unit() * ks + 1.0);
    if (routes < 1) routes = 1;
    for (int i = p_.nb_begin[seed] - 1; i < p_.nb_begin[seed + 1]; ++i) {
      const int o = i < p_.nb_begin[seed] ? seed : p_.nb[i];
      if (!s_.InRoute(o) || out_mark_[o] == epoch_) continue;
      const int v = s_.n[4 * o + kTcDeliver].veh;
      if (route_mark_[v] == epoch_) continue;
      route_mark_[v] = epoch_;
      String(v, o, ls, out);
      if (--routes == 0) break;
    }
  }

  void String(int v, int o, double ls, std::vector<int>* out) {
    seq_.clear();
    int at = 0;
    for (int x = s_.n[s_.S0 + v].next; x < s_.S0; x = s_.n[x].next) {
      if ((x & 3) != kTcDeliver) continue;
      if ((x >> 2) == o) at = seq_.size();
      seq_.push_back(x >> 2);
    }
    const int size = seq_.size();
    const int len = std::min(
        size, static_cast<int>(rng_.Unit() * std::min<double>(ls, size) + 1.0));
    int keep = 0;  // split string: orders kept in the middle
    if (len > 1 && rng_.Unit() < 0.5) {
      while (len + keep < size && rng_.Unit() > 0.01) ++keep;
      if (len + keep > size) keep = size - len;
      if (keep > len) keep = len;
    }
    const int span = len + keep;
    const int lo = std::max(0, at - span + 1), hi = std::min(at, size - span);
    const int from = lo + rng_.Int(hi - lo + 1);
    const int hole = keep > 0 ? 1 + rng_.Int(len - 1) : len;
    for (int i = 0; i < span; ++i) {
      if (i < hole || i >= hole + keep) Add(seq_[from + i], out);
    }
  }

  // A group of near customers that must come back through one hub: one order
  // alone can rarely pay for the visit of two vehicles.
  void Cluster(std::vector<int>* out, TcRule* rule) {
    const int seed = rng_.Int(p_.N);
    const auto& hs = p_.d->orders[seed].hubs;
    if (hs.empty()) return;
    const int hub = hs[rng_.Int(hs.size())].hub;
    const int most = std::min(p_.N, 2 + static_cast<int>(2.0 * avg_removed));
    int want = 1 + rng_.Int(most);
    for (int i = p_.nb_begin[seed] - 1;
         i < p_.nb_begin[seed + 1] && want > 0; ++i) {
      const int o = i < p_.nb_begin[seed] ? seed : p_.nb[i];
      if (rng_.Unit() < 0.1) continue;
      Add(o, out), --want;
    }
    rule->hub = hub;
    // Either all through the hub, or the first ones open the way and the rest
    // choose freely (see TcSearch::Recreate).
    rule->direct = false;
  }

  // Everything that changes vehicles at one visit to a hub.
  void HubStop(std::vector<int>* out, TcRule* rule) {
    const int from = rng_.Int(p_.N);
    for (int i = 0; i < p_.N; ++i) {
      const int o = (from + i) % p_.N;
      if (!s_.InRoute(o) || !s_.ViaHub(o)) continue;
      const int x = 4 * o + (rng_.Int(2) ? kTcDrop : kTcTake);
      const int loc = s_.n[x].loc;
      int a = x;
      while (s_.n[s_.n[a].prev].loc == loc) a = s_.n[a].prev;
      for (; s_.n[a].loc == loc; a = s_.n[a].next) Add(a >> 2, out);
      if (rng_.Int(2)) rule->hub = -1;
      return;
    }
  }

  // A whole route, with some orders near it to make room for it elsewhere: how
  // the number of vehicles goes down.
  void Route(std::vector<int>* out, TcRule* rule) {
    const int from = rng_.Int(p_.V);
    int v = -1;
    for (int i = 0; i < p_.V && v < 0; ++i) {
      if (s_.nact[(from + i) % p_.V] > 0) v = (from + i) % p_.V;
    }
    if (v < 0 || s_.nact[v] > 2 * 3 * avg_removed) return;
    for (int x = s_.n[s_.S0 + v].next; x < s_.S0; x = s_.n[x].next) {
      Add(x >> 2, out);
    }
    if (rng_.Int(4)) Strings((*out)[rng_.Int(out->size())], out);
    rule->open = rng_.Int(4) == 0;
  }

  TcState& s_;
  const TcPrep& p_;
  TcRng& rng_;
  std::vector<int64_t> out_mark_, route_mark_;
  int64_t epoch_ = 0;
  std::vector<int> seq_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_RUIN_H_
