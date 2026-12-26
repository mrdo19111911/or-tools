// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: bounds that a user
// sets "without limit" (2^62) cut to what matters, and messages of the search in
// English.
namespace {

// Large capacities to the sum of the loads; large times to a time no schedule
// needs to exceed: every earliest time is a lower bound plus the works, the ways
// and the breaks after it, each at most once.
bool FastIlsTcShrink(FastIlsTc* m) {
  TcData& d = m->d;
  const size_t nd = d.num_dims;
  for (size_t k = 0; k < nd; ++k) {
    int64_t sum = 0;
    for (size_t o = 0; o < d.orders.size(); ++o) sum = CapAdd(sum, d.quantity[o * nd + k]);
    for (auto* const caps : {&d.capacity, &d.hub_cap}) {
      for (size_t i = k; i < caps->size(); i += nd) (*caps)[i] = std::min((*caps)[i], sum);
    }
  }
  if (m->last < kFastIlsTcFar / 8) return true;
  int64_t from = 0, sum = 0, arc = 0;
  const auto most = [](int64_t* x, int64_t y) { *x = std::max(*x, y); };
  for (const TcVehicle& v : d.vehicles) {
    most(&from, v.shift_lo);
    most(&from, v.has_break ? v.brk_lo : 0);
    sum = CapAdd(sum, v.brk_dur);
    for (const int r : {v.first_time, v.last_time}) {
      most(&arc, *std::max_element(d.rows[r].begin(), d.rows[r].end()));
    }
  }
  for (const TcType& t : d.types) {
    const std::vector<int64_t>& mat = d.mats[t.time_mat];
    most(&arc, *std::max_element(mat.begin(), mat.end()));
  }
  for (const TcWindow& w : d.win) most(&from, w.lo);
  for (const TcOrder& o : d.orders) {
    int64_t work = 0;  // at a hub: drop, wait, take
    for (const TcOrderHub& h : o.hubs) most(&work, CapAdd(CapAdd(h.var_drop, h.var_take), h.buffer));
    sum = CapAdd(sum, CapAdd(CapAdd(work, o.var_load), CapAdd(o.var_deliver, CapProd(5, arc))));
  }
  const int64_t end = CapAdd(from, CapAdd(sum, CapProd(2 * arc, d.vehicles.size())));
  if (end >= m->last) return true;
  for (TcVehicle& v : d.vehicles) {
    v.ot_max = std::max<int64_t>(0, std::min(v.ot_max, end - v.shift_hi));
    v.shift_hi = std::min(v.shift_hi, end);
    v.brk_hi = std::max(v.brk_lo, std::min(v.brk_hi, end));
  }
  for (TcWindow& w : d.win) w.hi = std::min(w.hi, end);
  return true;
}

}  // namespace
