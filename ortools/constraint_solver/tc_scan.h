// Finds the cheapest direct delivery of one order. Costs are exact (but for
// overtime); times are checked against E and F of the present routes, which is
// necessary, and sufficient unless the change comes back through a hub.
//
// The best places of order o in route v are remembered for the two latest
// versions of route v, the kept one and the one on trial, so that most orders
// cost one lookup per vehicle.
#ifndef TC_SCAN_H_
#define TC_SCAN_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_stops.h"

namespace operations_research::ils_tc {

struct TcRng {  // xorshift64*
  uint64_t s;
  explicit TcRng(uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ull + 0x1234567) {
    if (s == 0) s = 1;
  }
  uint64_t Next() {
    s ^= s >> 12, s ^= s << 25, s ^= s >> 27;
    return s * 0x2545F4914F6CDD1Dull;
  }
  int Int(int n) {  // [0, n)
    return static_cast<int>(((Next() >> 32) * static_cast<uint64_t>(n)) >> 32);
  }
  double Unit() { return (Next() >> 11) * 0x1.0p-53; }
};

// For a table of `need` places that may have `most` (a power of two) at most.
inline size_t TcMask(size_t need, size_t most) {
  return need <= most ? ~size_t{0} : most - 1;
}

// Extra costs of the customer of the present order in one route.
struct TcDetour {
  int64_t order_stamp = 0;
  std::vector<int64_t> det, suf;
};

class TcScan {
 public:
  TcScan(TcState* state, TcTime* time, TcRng* rng)
      : s_(*state), p_(state->p), rng_(*rng),
        stops_(state, time),
        mask_(TcMask(static_cast<size_t>(p_.N) * p_.V, kMost)),
        key_(std::min(static_cast<size_t>(p_.N) * p_.V, kMost)),
        of_(~mask_ == 0 ? 0 : kMost, -1), best_(2 * key_.size()),
        detour_(p_.V) {}

  double blink = 0.01;

  int order() const { return o_; }
  void SetOrder(int o) { o_ = o, ++stamp_; }

  struct Place {
    int64_t cost = 0;
    int pick = -1, unload = -1;
  };
  static constexpr int kPlaces = 4;
  struct Best {
    int num = 0;  // places found, by cost
    Place at[kPlaces];
  };
  // With a break or limits on waiting the check of the times is only a necessary condition, and
  // overtime and pay for waiting are not in the costs: more than one place is worth trying.
  bool Sure(int v) const {
    const TcVehicle& x = p_.d->vehicles[v];
    return !x.has_break && x.ot_cost == 0 && x.time_cost == 0 && !p_.slack.any &&
           !p_.starts;
  }

  // Cheapest places in route v below `limit`.
  const Best& Direct(int v, int64_t limit) {
    const TcStops& r = stops_.Of(v);
    const size_t of = static_cast<size_t>(o_) * p_.V + v, at = of & mask_;
    Key& key = key_[at];
    const int i = Slot(&key, of, at, s_.version[v]);
    Best& b = best_[2 * at + i];
    if (key.found[i]) return b.at[0].cost < limit ? b : nothing_;
    if (key.known[i] && key.cost[i] >= limit) return nothing_;
    key.known[i] = true;
    key.cost[i] = Fill(r, v, limit, &b);
    key.found[i] = b.num > 0;
    return b;
  }

  // A lower bound of the cost in route v without looking for places; tight if
  // they are remembered.
  int64_t Bound(int v) {
    const TcStops& r = stops_.Of(v);
    const size_t of = static_cast<size_t>(o_) * p_.V + v, at = of & mask_;
    Key& key = key_[at];
    const int i = Slot(&key, of, at, s_.version[v]);
    if (key.known[i]) return key.cost[i];
    key.known[i] = true;
    if (!p_.Allowed(v, p_.d->orders[o_].customer) ||
        !p_.Allowed(v, p_.d->orders[o_].depot)) {
      return key.cost[i] = kTcInf;
    }
    const int c = p_.d->orders[o_].customer, w = p_.d->orders[o_].depot;
    const size_t to = static_cast<size_t>(c) * p_.W;
    int64_t low = TcStopCache::Least(r, p_.cost[v] + to, p_.cost_in[v] + to);
    if (stops_.Full(r, o_)) {
      const int64_t round = int64_t{p_.cost[v][to + w]} + p_.cost_in[v][to + w];
      low = std::max(low, std::min(round, r.trip[p_.site_of[w]]));
    }
    return key.cost[i] =
               low + (s_.nact[v] == 0 ? p_.d->vehicles[v].fixed_cost : 0);
  }

  const TcDetour& Detour(int v) {
    TcDetour& d = detour_[v];
    if (d.order_stamp == stamp_) return d;  // no route changes meanwhile
    d.order_stamp = stamp_;
    const TcStops& r = stops_.Of(v);
    if (static_cast<int>(d.det.size()) < r.m) {
      d.det.resize(2 * r.m), d.suf.resize(2 * r.m);
    }
    const size_t at = static_cast<size_t>(p_.d->orders[o_].customer) * p_.W;
    TcStopCache::Detours(r, p_.cost[v] + at, p_.cost_in[v] + at, d.det.data(),
                         d.suf.data());
    return d;
  }

  bool Fits(const std::vector<int64_t>& load, int stop, const int64_t* q,
            const int64_t* cap) const {
    const int64_t* l = load.data() + static_cast<size_t>(stop) * s_.D;
    for (int d = 0; d < s_.D; ++d) {
      if (l[d] + q[d] > cap[d]) return false;
    }
    return true;
  }
  bool Blink() { return rng_.Unit() < blink; }
  template <class T>
  void Shuffle(std::vector<T>* x) {
    for (size_t i = x->size(); i > 1; --i) std::swap((*x)[i - 1], (*x)[rng_.Int(i)]);
  }
  TcStopCache& stops() { return stops_; }

 private:
  // Small and side by side for all vehicles: read for each of them at every
  // order. Two versions, the older one is replaced.
  struct Key {
    uint64_t version[2] = {0, 0};
    int64_t cost[2] = {0, 0};  // of the best place, or a lower bound
    bool known[2] = {false, false}, found[2] = {false, false};
    uint8_t latest = 0;
  };
  int Slot(Key* key, int64_t of, size_t at, uint64_t version) {
    if (!of_.empty() && of_[at] != of) of_[at] = of, *key = Key();
    if (key->version[key->latest] == version) return key->latest;
    key->latest ^= 1;
    const int i = key->latest;
    if (key->version[i] != version) {
      key->version[i] = version;
      key->known[i] = key->found[i] = false;
    }
    return i;
  }

  // Returns the best cost, or a lower bound of at least `limit`.
  int64_t Fill(const TcStops& r, int v, int64_t limit, Best* b) {
    b->num = 0;
    const TcOrder& x = p_.d->orders[o_];
    if (!p_.Allowed(v, x.customer) || !p_.Allowed(v, x.depot)) return kTcInf;
    const int64_t open = s_.nact[v] == 0 ? p_.d->vehicles[v].fixed_cost : 0;
    const TcDetour& d = Detour(v);
    if (d.suf[0] + open >= limit) return d.suf[0] + open;
    keep_ = Sure(v) ? 1 : kPlaces;
    Scan(r, d, v, open, limit, b);
    return b->num > 0 ? b->at[0].cost : limit;
  }

  void Scan(const TcStops& r, const TcDetour& d, int v, int64_t open,
            int64_t limit, Best* b) {
    const TcOrder& x = p_.d->orders[o_];
    const size_t W = p_.W, w = x.depot, c = x.customer;
    const int32_t *Cc = p_.cost[v] + c * W, *Tc = p_.time[v] + c * W;
    const int32_t *Tw = p_.time[v] + w * W, *Cw = p_.cost[v] + w * W;
    const int32_t *Ciw = p_.cost_in[v] + w * W, *Tiw = p_.time_in[v] + w * W;
    const int32_t* Tic = p_.time_in[v] + c * W;
    const int64_t* via = &r.via[static_cast<size_t>(p_.site_of[w]) * r.m];
    const int64_t *det = d.det.data(), *suf = d.suf.data();
    const int k = p_.vtype[v], m = r.m, C = x.customer;
    const int64_t *q = p_.Q(o_), *cap = p_.Cap(v);
    const int64_t dur = x.var_deliver;
    auto found = [&](int g1, int g2, int64_t cost) {
      int i = b->num < keep_ ? b->num++ : keep_ - 1;
      for (; i > 0 && b->at[i - 1].cost > cost; --i) b->at[i] = b->at[i - 1];
      b->at[i] = {cost, r.last[g1], r.last[g2]};
      if (b->num == keep_) limit = b->at[keep_ - 1].cost;
    };
    for (int g = 0; g + 1 < m; ++g) {
      const int i = r.loc[g], j = r.loc[g + 1];
      const bool join = i == static_cast<int>(w);
      // Joined at the next stop, unless the unload comes before it.
      const bool front = !join && j == static_cast<int>(w);
      const int64_t pc = join ? open : open + via[g];
      const int64_t same = join ? open + det[g]
                                : open + Ciw[i] + Cw[c] + Cc[j] - r.arc[g];
      const bool later = !front && g + 2 < m && pc + suf[g + 1] < limit;
      if (same >= limit && !later) continue;
      if (!Fits(r.left, g, q, cap)) continue;
      int64_t t = p_.Up(k, x.depot, r.R[g] + (join ? 0 : Tiw[i]), x.var_load);
      if (t >= kTcInf) break;
      t += x.var_load;
      if (same < limit) {
        const int64_t u = p_.Up(k, C, t + Tw[c], dur);
        if (u + dur + Tc[j] <= r.F[g + 1]) found(g, g, same);
      }
      if (!later) continue;
      int64_t a = t + Tw[j];
      for (int h = g + 1; h + 1 < m; ++h) {
        if (pc + suf[h] >= limit || a > r.F[h] || !Fits(r.peak, h, q, cap)) {
          break;
        }
        t = a <= r.E[h] ? r.R[h] : std::max(r.R[h], a + r.work[h]);
        if (pc + det[h] < limit) {
          const int64_t u = p_.Up(k, C, t + Tic[r.loc[h]], dur);
          if (u + dur + Tc[r.loc[h + 1]] <= r.F[h + 1]) {
            found(g, h, pc + det[h]);
          }
        }
        a = t + r.hop[h];
      }
    }
  }

  TcState& s_;
  const TcPrep& p_;
  TcRng& rng_;
  TcStopCache stops_;
  // With very many orders and vehicles several share a place: then more has to
  // be worked out again.
  static constexpr size_t kMost = size_t{1} << 20;
  size_t mask_;
  std::vector<Key> key_;    // [(order * V + veh) & mask]
  std::vector<int64_t> of_;  // [place] whose it is, empty if nobody shares
  std::vector<Best> best_;  // [2 * place in key_ + slot]
  std::vector<TcDetour> detour_;
  const Best nothing_;
  int keep_ = 1;
  int o_ = 0;
  int64_t stamp_ = 0;
};

}  // namespace operations_research::ils_tc

#endif  // TC_SCAN_H_
