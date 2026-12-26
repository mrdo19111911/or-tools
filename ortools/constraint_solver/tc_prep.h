// Tables derived from TcData once, laid out for the inner loops.
#ifndef TC_PREP_H_
#define TC_PREP_H_

#include <algorithm>
#include <cstdint>
#include <functional>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

#include "tc_data.h"
#include "tc_matrices.h"
#include "tc_slack.h"

namespace operations_research::ils_tc {

struct TcPrep : TcMatrices {
  int D, N, H;  // dimensions, orders, hubs
  const TcSlack slack;
  std::vector<int> cls;                  // class of interchangeable vehicles
  int num_cls = 0;
  std::vector<std::vector<int>> cls_veh;
  std::vector<uint64_t> hubs_at;         // [loc] bit h: hub h is there
  // Sites: hubs, then depots. One location may be both, or hold two hubs.
  std::vector<int> site_loc;
  std::vector<int> site_of;              // [loc] site of the depot, or -1
  std::vector<int> nb_begin, nb;         // orders sorted by distance
  std::vector<int64_t> miss;             // [order] cost of leaving it out
  std::vector<int64_t> size;             // [order] scaled quantity, for sorting
  std::vector<int64_t> far;              // [order] depot -> customer
  std::vector<int64_t> tight;            // [order] seconds the customer is open
  bool starts = false;  // some vehicle must leave early or not wait at first
  int64_t big = 0;                       // miss of a mandatory order

  // `more()` is asked now and then; false: finish as fast as possible, the
  // search will not begin.
  explicit TcPrep(const TcData& data, const std::function<bool()>& more = {})
      : TcMatrices(data), slack(data) {
    D = data.num_dims, N = data.orders.size(), H = data.hubs.size();
    BuildClasses();
    hubs_at.assign(L, 0);
    site_of.assign(L, -1);
    for (int h = 0; h < H; ++h) {
      // With more than 64 hubs one is taken for all.
      hubs_at[data.hubs[h].loc] |= H > 64 ? ~uint64_t{0} : uint64_t{1} << h;
      site_loc.push_back(data.hubs[h].loc);
    }
    for (const TcOrder& o : data.orders) {
      if (site_of[o.depot] >= 0) continue;
      site_of[o.depot] = site_loc.size();
      site_loc.push_back(o.depot);
    }
    BuildOrders(more);
  }

  // First moment >= t when work of length var fits; kTcInf if none.
  int64_t Up(int type, int loc, int64_t t, int64_t var) const {
    const int k = type * L + loc;
    const TcWindow* w = d->win.data() + d->win_begin[k];
    const TcWindow* e = d->win.data() + d->win_begin[k + 1];
    for (; w != e; ++w) {
      const int64_t s = t > w->lo ? t : w->lo;
      if (s + var <= w->hi) return s;
    }
    return kTcInf;
  }
  // Last moment <= t when work of length var fits; -kTcInf if none.
  int64_t Down(int type, int loc, int64_t t, int64_t var) const {
    const int k = type * L + loc;
    const TcWindow* b = d->win.data() + d->win_begin[k];
    const TcWindow* w = d->win.data() + d->win_begin[k + 1];
    while (w != b) {
      --w;
      const int64_t s = t < w->hi - var ? t : w->hi - var;
      if (s >= w->lo) return s;
    }
    return -kTcInf;
  }
  bool Allowed(int v, int loc) const {
    return d->allowed[vtype[v] * L + loc] != 0;
  }
  const int64_t* Cap(int v) const { return d->capacity.data() + v * D; }
  const int64_t* Q(int o) const { return d->quantity.data() + o * D; }

 private:
  // Seconds that location l is open while vehicle v can be there.
  int64_t Open(int v, int l) const {
    const TcVehicle& x = d->vehicles[v];
    const int64_t lo = x.shift_lo + d->rows[x.first_time][l];
    const int64_t hi = x.shift_hi + x.ot_max - d->rows[x.last_time][l];
    int64_t sum = 0;
    for (int w = d->win_begin[x.type * L + l]; w < d->win_begin[x.type * L + l + 1]; ++w) {
      sum += std::max<int64_t>(0, std::min(hi, d->win[w].hi) - std::max(lo, d->win[w].lo));
    }
    return sum;
  }

  void BuildClasses() {
    std::map<std::vector<int64_t>, int> ids;
    for (int v = 0; v < V; ++v) {
      const TcVehicle& x = d->vehicles[v];
      std::vector<int64_t> key = {
          x.type,     start_loc[v], end_loc[v], x.fixed_cost, x.time_cost,
          x.shift_lo, x.shift_hi,   x.ot_max,   x.ot_cost,    x.has_break,
          x.leave_hi, x.slack_start};
      starts |= std::min(x.leave_hi, x.slack_start) < kTcNoLimit;
      if (x.has_break) key.insert(key.end(), {x.brk_dur, x.brk_lo, x.brk_hi});
      key.insert(key.end(), Cap(v), Cap(v) + D);
      cls.push_back(ids.try_emplace(key, ids.size()).first->second);
    }
    num_cls = ids.size();
    cls_veh.resize(num_cls);
    for (int v = 0; v < V; ++v) cls_veh[cls[v]].push_back(v);
  }

  void BuildOrders(const std::function<bool()>& more) {
    std::vector<int64_t> most(D, 1);
    int64_t sum = 0, arc = 0;
    for (int v = 0; v < V; ++v) {
      const TcVehicle& x = d->vehicles[v];
      sum += x.fixed_cost + x.ot_cost * x.ot_max +
             x.time_cost * std::max<int64_t>(0, x.shift_hi + x.ot_max - x.shift_lo);
      for (int i = 0; i < D; ++i) most[i] = std::max(most[i], Cap(v)[i]);
    }
    for (const auto& m : pool) {
      arc = std::max<int64_t>(arc, *std::max_element(m->begin(), m->end()));
    }
    sum += arc * (4 * N + 2 * V + 2);
    for (const TcOrder& o : d->orders) sum += o.mandatory ? 0 : o.penalty;
    big = sum + 1;
    const int32_t* c = V > 0 ? cost[0] : nullptr;
    for (int o = 0; o < N; ++o) {
      const TcOrder& x = d->orders[o];
      miss.push_back(x.mandatory ? big : x.penalty);
      int64_t s = 0;
      for (int i = 0; i < D; ++i) s = std::max(s, Q(o)[i] * 1000 / most[i]);
      size.push_back(s);
      far.push_back(c ? c[static_cast<size_t>(x.depot) * W + x.customer] : 0);
      // Of all vehicles that may go there the one with the most time.
      int64_t open = 0;
      for (int k = 0; k < num_cls; ++k) {
        const int v = cls_veh[k][0];
        if (Allowed(v, x.customer)) open = std::max(open, Open(v, x.customer));
      }
      tight.push_back(open);
    }
    BuildNeighbours(more);
  }

  void BuildNeighbours(const std::function<bool()>& more) {
    const int32_t* c = V > 0 ? cost[0] : nullptr;
    const int keep = std::min(N - 1, 150);
    std::vector<std::pair<int64_t, int>> row;
    nb_begin.push_back(0);
    bool go = true;
    for (int o = 0; o < N && c; ++o) {
      if (more && o % 16 == 0) go = go && more();
      if (!go) {
        nb_begin.push_back(nb.size());
        continue;
      }
      const size_t a = d->orders[o].customer;
      row.clear();
      for (int u = 0; u < N; ++u) {
        const size_t b = d->orders[u].customer;
        if (u != o) row.push_back({int64_t{c[a * W + b]} + c[b * W + a], u});
      }
      std::partial_sort(row.begin(), row.begin() + keep, row.end());
      for (int i = 0; i < keep; ++i) nb.push_back(row[i].second);
      nb_begin.push_back(nb.size());
    }
  }
};

}  // namespace operations_research::ils_tc

#endif  // TC_PREP_H_
