// While many orders are left out, their penalties hide everything else: no step
// ever trades one of them for another, and time at a door seems to be free. A
// guide lets the search see smaller penalties and a price for the time that
// doors are held. The best plan is still chosen by its true cost.
#ifndef TC_GUIDE_H_
#define TC_GUIDE_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_dock.h"

namespace operations_research::ils_tc {

class TcGuide {
 public:
  explicit TcGuide(const TcPrep& p) : p_(p) {
    for (const int64_t m : p.miss) least_ = std::min(least_, std::max<int64_t>(1, m));
  }

  bool on = false;
  bool holds = false;  // doors are held; elsewhere true penalties do better

  // On if a plan that leaves out `left` orders is the best one so far. With
  // fewer orders out the true penalties find room for the last ones better.
  void Set(size_t left, const TcState& s) {
    const bool now = holds && left > 5 && left * 20 > static_cast<size_t>(p_.N);
    if (now && !on) {
      const double unit = static_cast<double>(s.cost) / p_.N;  // cost of an order
      shrink_ = std::min(1.0, kOrder * unit / static_cast<double>(least_));
      hold_ = kDoor * unit / 3600;
    }
    on = now;
  }

  int64_t Cost(const TcState& s, const std::vector<int>& absent, const TcDocks& docks) {
    double c = static_cast<double>(s.cost);
    for (const int o : absent) c += shrink_ * static_cast<double>(p_.miss[o]);
    c += hold_ * static_cast<double>(docks.Held(s, &jobs_));
    return static_cast<int64_t>(c);
  }

 private:
  // Price of the cheapest order left out, and of an hour at a door, in the mean
  // cost of an order in the plan.
  static constexpr double kOrder = 4, kDoor = 30;

  const TcPrep& p_;
  int64_t least_ = kTcInf;  // least penalty
  double shrink_ = 1, hold_ = 0;
  std::vector<TcJob> jobs_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_GUIDE_H_
