// Which routes are improved together next.
#ifndef BIG_PICK_H_
#define BIG_PICK_H_

#include <cstdint>
#include <vector>

#include "big_plan.h"
#include "tc_data.h"

namespace operations_research::ils_tc {

class BigPick {
 public:
  enum Method : int { kNear, kAngle, kHub, kDear, kRoute, kNumMethods };

  BigPick(const TcData& data, uint64_t seed);

  // A group of about `target` orders among vehicles with taken[v] == 0, which
  // are then marked; false: none found. `cut`: transfers may link the group to
  // the outside, else routes linked by one are taken together (`soft`:
  // unless that makes the group far too large). `share` groups
  // get the unused vehicles in turn.
  bool Choose(const BigPlan& plan, int target, bool cut, bool soft,
              int share, std::vector<uint8_t>* taken, BigGroup* g);

  // What the group brought, for the choice of the method.
  void Learn(int method, double gain, double cost);

  double weight(int m) const { return gain_[m] / spent_[m]; }

 private:
  uint64_t Next();
  int Int(int n) { return static_cast<int>(Next() % static_cast<uint64_t>(n)); }
  double Unit() { return static_cast<double>(Next() >> 11) * 0x1p-53; }
  int64_t C(int i, int j) const { return c_[static_cast<size_t>(i) * L_ + j]; }
  int Seed(const BigPlan& plan, int method,
           const std::vector<uint8_t>& taken);
  int64_t Detour(const BigPlan& plan, int o) const;
  void Rank(const BigPlan& plan, int method, int seed);
  void Feeders(const BigPlan& plan, int most, std::vector<uint8_t>* taken,
               BigGroup* g);
  void Linked(const BigPlan& plan, int v);

  const TcData& d_;
  const int N_, V_, L_;
  const int64_t* c_;
  uint64_t s_;
  std::vector<int> cls_;  // [vehicle] interchangeable vehicles
  int num_cls_ = 0;
  std::vector<std::pair<double, int>> rank_;
  std::vector<int> link_, num_;
  std::vector<uint8_t> in_, cls_seen_;
  double gain_[kNumMethods], spent_[kNumMethods];
};

}  // namespace operations_research::ils_tc

#endif  // BIG_PICK_H_
