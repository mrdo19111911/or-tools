// Fragment of routing_ils.cc (textual include): [d25c] user constraints of
// FastIlsData (no RoutingModel here; filled by routing_ils_fast_uc_build.inc).
namespace {

struct FastIlsUc {
  bool on = false;
  std::vector<FastIlsUcNode> nodes;  // atoms on local ids; Cum / Next / Used of
                                     // a vehicle v: a = -1 - v
  std::vector<int> tops;
  std::vector<char> by_gap;          // per top: depends on the visiting order
  // Tops by what they mention: a visit, the order around it, a vehicle (its
  // end cumuls, its use); tops over sums of end loads.
  std::vector<std::vector<int>> of_visit, order_of_visit, of_vehicle;
  std::vector<int> end_sums;
  // Dimensions used: arcs [local, local] per class (0: start row / end column,
  // [0]: empty route), first cumul and cap per vehicle.
  int num_dims = 0;
  std::vector<std::vector<int64_t>> arc;
  std::vector<std::vector<int>> cls;
  std::vector<std::vector<int64_t>> first, cap;
  std::vector<std::vector<int64_t>> load;  // unary: demand of a visit, else {}
  std::vector<int64_t> index_of;           // local -> model index (NextVar)
  std::vector<int64_t> end_of, start_next_of;
  bool distinct = false;  // vehicles are not interchangeable
  std::vector<char> ban;  // vehicles kept empty (uc_spare), {}: none; also set
                          // when `on` is false
  bool next = false;      // some NextVar atom

  bool SameVeh(int, int) const { return !distinct; }
};

}  // namespace
