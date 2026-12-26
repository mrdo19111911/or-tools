// How long a vehicle may wait after each action (slack_max), as a table.
#ifndef TC_SLACK_H_
#define TC_SLACK_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_data.h"

namespace operations_research::ils_tc {

class TcSlack {
 public:
  explicit TcSlack(const TcData& d) : H_(d.hubs.size()) {
    int64_t first = kTcNoLimit, last = 0;  // nobody waits longer than a shift
    for (const TcVehicle& v : d.vehicles) {
      first = std::min(first, v.shift_lo);
      last = std::max(last, v.shift_hi + v.ot_max);
    }
    const int64_t day = last - first;
    for (const TcOrder& o : d.orders) {
      any |= o.slack_load < day || o.slack_deliver < day;
      for (const TcOrderHub& h : o.hubs) {
        any |= h.slack_drop < day || h.slack_take < day;
      }
    }
    if (!any) return;
    hub_at_.assign(d.num_locs, 0);
    for (int h = 0; h < H_; ++h) hub_at_[d.hubs[h].loc] = h;
    one_.reserve(2 * d.orders.size());
    hub_.assign(2 * d.orders.size() * H_, kTcNoLimit);
    for (size_t o = 0; o < d.orders.size(); ++o) {
      one_.push_back(d.orders[o].slack_load);
      one_.push_back(d.orders[o].slack_deliver);
      for (const TcOrderHub& h : d.orders[o].hubs) {
        hub_[2 * (o * H_ + h.hub)] = h.slack_drop;
        hub_[2 * (o * H_ + h.hub) + 1] = h.slack_take;
      }
    }
  }

  // Between the end of action x (4 * order + kind) at loc and the begin of the
  // next one, or the arrival, apart from travel; a break there counts.
  int64_t After(int x, int loc) const {
    const size_t o = x >> 2;
    const int k = x & 3;
    if (k == kTcLoad) return one_[2 * o];
    if (k == kTcDeliver) return one_[2 * o + 1];
    return hub_[2 * (o * H_ + hub_at_[loc]) + (k == kTcTake)];
  }

  bool any = false;  // else After must not be called

 private:
  int H_;
  std::vector<int> hub_at_;            // [loc]
  std::vector<int64_t> one_, hub_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_SLACK_H_
