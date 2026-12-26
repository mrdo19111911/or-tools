// Floor space of storage hubs, per dimension: an order takes room from the
// begin of its drop to the end of its take. Hubs of one stock group count
// together.
#ifndef TC_STOCK_H_
#define TC_STOCK_H_

#include <cstdint>
#include <vector>

#include "tc_dock.h"

namespace operations_research::ils_tc {

class TcStocks {
 public:
  explicit TcStocks(const TcPrep& p) : at(p.L, -1), p_(p) {
    auto group = [&](int h) {
      return p.d->stock_group.empty() ? -1 : p.d->stock_group[h];
    };
    for (int h = 0; h < p.H; ++h) {
      const TcHub& hub = p.d->hubs[h];
      if (!hub.storage || !hub.has_cap || at[hub.loc] >= 0) continue;
      const int k = group(h);
      std::vector<int> all;
      std::vector<int64_t> sum(p.D, 0);
      for (int o = 0; o < p.N; ++o) {
        for (const TcOrderHub& x : p.d->orders[o].hubs) {
          if (x.hub != h && (k < 0 || group(x.hub) != k)) continue;
          all.push_back(4 * o + kTcDrop);
          for (int d = 0; d < p.D; ++d) sum[d] += p.Q(o)[d];
          break;
        }
      }
      const int64_t* c = p.d->hub_cap.data() + h * p.D;
      bool binds = false;
      for (int d = 0; d < p.D; ++d) binds |= sum[d] > c[d];
      if (!binds) continue;
      for (int i = h; i < p.H; ++i) {
        if (i == h || (k >= 0 && group(i) == k)) at[p.d->hubs[i].loc] = who.size();
      }
      who.push_back(all), cap.push_back(c);
    }
  }

  // Only those under way between lo and hi.
  void Collect(const TcState& s, int i, int64_t lo, int64_t hi,
               std::vector<TcJob>* out) const {
    out->clear();
    for (const int x : who[i]) {
      const TcNode& a = s.n[x];
      if (a.veh < 0 || at[a.loc] != i) continue;
      const TcNode& b = s.n[a.mate];
      TcJob j;
      j.x = x, j.t = a.E, j.min_len = a.var + a.lag + b.var;
      j.release = b.E + b.var, j.need = p_.Q(x >> 2);
      if (j.t < hi && j.End() > lo) out->push_back(j);
    }
  }

  std::vector<int> at;                // [loc] group or -1
  std::vector<std::vector<int>> who;  // [group] drops that may use it
  std::vector<const int64_t*> cap;    // [group] -> [d]

 private:
  const TcPrep& p_;
};

// [4 * loc + kind] works at doors and takes from floors.
inline std::vector<uint8_t> TcPinned(const TcPrep& p) {
  std::vector<uint8_t> z(4 * p.L, 0);
  const TcDocks docks(p);
  const TcStocks stocks(p);
  for (int l = 0; l < p.L; ++l) {
    for (int k = 0; k < 4; ++k) z[4 * l + k] = docks.at[l] >= 0;
    if (stocks.at[l] >= 0) z[4 * l + kTcTake] = 1;
  }
  return z;
}

}  // namespace operations_research::ils_tc

#endif  // TC_STOCK_H_
