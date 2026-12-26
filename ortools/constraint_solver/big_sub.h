// A group of routes as a problem of its own.
//
// An order carried by one vehicle inside and one outside the group (transfer at
// a hub) becomes a plain order: the hub visit moves to a copy of the hub whose
// window says when the other vehicle has brought, or needs, the goods. What the
// routes outside use of doors and hub stock is taken off the limits at its
// peak, so a plan of the group always fits with the rest.
#ifndef BIG_SUB_H_
#define BIG_SUB_H_

#include <cstdint>
#include <vector>

#include "big_plan.h"
#include "tc_data.h"

namespace operations_research::ils_tc {

class BigSub {
 public:
  explicit BigSub(const TcData& data);

  // False: this group cannot be separated safely.
  bool Build(const BigPlan& plan, const BigGroup& g, bool hubs);

  // Puts a solution of `data` in place of the group; cost and left are up to
  // the caller. False: not possible, *plan unchanged.
  bool Merge(const TcSolution& s, BigPlan* plan) const;

  TcData data;
  TcSolution start;  // the group as it is; cost not filled
  bool via_hub = false;  // some whole order inside goes through a hub

  bool DockBinds(int loc) const { return dock_binds_[loc] != 0; }
  bool HubBinds(int hub) const { return hub_binds_[hub] != 0; }

 private:
  enum Half : int { kWhole = 0, kLoadSide = 1, kTakeSide = 2 };
  struct Order {
    int id;
    Half half;
    int loc = -1;  // sub location of the copy of the hub
  };
  int Loc(int l);              // sub index of a location
  bool AddOrder(const BigPlan& plan, int o, bool hubs);
  int Copy(int hub_loc, int64_t lo, int64_t hi);
  bool Limits(const BigPlan& plan);
  void Vehicles(const BigGroup& g);
  void Tables();

  const TcData& f_;
  std::vector<uint8_t> dock_binds_, hub_binds_;
  std::vector<int> hub_at_;                   // [loc] hub or -1
  std::vector<int> loc_, mat_, row_, type_, hub_;  // full -> sub, -1 if absent
  std::vector<int> order_;                    // full order -> sub, or -1
  std::vector<int> real_, mats_, rows_, types_;    // sub -> full
  std::vector<int64_t> lo_, hi_;              // [sub loc] extra window
  std::vector<int> hubs_, vehicles_;
  std::vector<Order> orders_;
  std::vector<uint8_t> inside_;               // [vehicle]
};

}  // namespace operations_research::ils_tc

#endif  // BIG_SUB_H_
