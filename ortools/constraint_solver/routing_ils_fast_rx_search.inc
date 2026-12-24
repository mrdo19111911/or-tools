// Fragment of routing_ils.cc (textual include): [d25g] search of the exact
// routes path: ruin and recreate with simulated annealing on FastIlsRxEval.
// Every insertion is scored with the exact cost of all routes.
namespace {

class FastIlsRxSearch {
 public:
  FastIlsRxSearch(const FastIlsRx& d, uint64_t seed)
      : d_(d), ev_(d), rnd_(seed * 2 + 1), work_(d.nv), touched_(d.nv, 0),
        veh_(d.n, -1), next_(d.n, -1), uses_(d.chains.size()) {
    Prepare();
  }

  // Routes of visits; false if the evaluation refuses them.
  bool Init(const std::vector<std::vector<int64_t>>& routes) {
    std::fill(veh_.begin(), veh_.end(), -1);
    for (int v = 0; v < d_.nv; ++v) {
      std::vector<int>& q = work_[v].seq;
      q.assign(1, d_.start[v]);
      if (v < static_cast<int>(routes.size())) {
        for (const int64_t i : routes[v]) q.push_back(i), veh_[i] = v;
      }
      q.push_back(d_.end[v]);
      if (!ev_.Fill(v, &work_[v]) && !d_.Ruled()) return false;
    }
    if (!Refresh(true)) return false;
    Commit();
    return true;
  }
  // Until `seconds` are over or poll(best cost, iterations) is false.
  void Run(double seconds, const std::function<bool(int64_t, int64_t)>& poll) {
    const absl::Time begin = absl::Now();
    // Reheats: small models converge long before the end.
    const double cycles = d_.visits.size() <= 60 ? 6 : d_.visits.size() <= 150 ? 3 : 1;
    double frac = 0;
    for (;; ++iterations_) {
      if (iterations_ % 8 == 0) {
        frac = absl::ToDoubleSeconds(absl::Now() - begin) / seconds;
        if (frac >= 1) break;
        if (iterations_ % 64 == 0 && poll && !poll(best_cost_, iterations_)) break;
        const double x = frac * cycles - std::floor(frac * cycles);
        const double scale = std::max<double>(1.0, best_cost_ - best_out_);
        const int cycle = static_cast<int>(frac * cycles);
        temp_ = scale * (cycles > 1 && cycle % 2 == 1 ? 0.05 : 0.01) * std::pow(1e-3, x);
        if (cycle != cycle_) {  // every other cycle restarts from the best
          cycle_ = cycle;
          if (cycle % 2 == 0) LoadBest();
        }
      }
      const bool joint = joint_share_ > 0 && Below(100) < joint_share_;
      bool ok = joint ? RuinJoint() && RecreateJoint() : Ruin() && Recreate();
      if (ok) {
        Polish();
        ok = Refresh(true);
        for (int v = 0; v < d_.nv; ++v) ok = ok && work_[v].ok;
      }
      const int64_t cost = ok ? Total() : kFastIlsRxNone;
      const double u = std::max(1e-300, Real());
      if (ok && cost < static_cast<double>(cost_) - temp_ * std::log(u)) {
        for (int v = 0; v < d_.nv; ++v) {
          if (touched_[v]) cur_[v] = work_[v];
        }
        cur_veh_ = veh_;
        if (d_.Ruled()) cur_win_ = ev_.windows();
        cost_ = cost;
        if (cost_ < best_cost_) Keep();
      } else {
        for (int v = 0; v < d_.nv; ++v) {
          if (touched_[v]) work_[v] = cur_[v];
        }
        veh_ = cur_veh_;
        if (d_.Ruled()) ev_.windows() = cur_win_;
      }
      std::fill(touched_.begin(), touched_.end(), 0);
    }
  }
  int64_t best_cost() const { return best_cost_; }
  int64_t iterations() const { return iterations_; }
  const std::vector<std::vector<int64_t>>& best_routes() const { return best_; }
  const std::vector<FastIlsRxRoute>& routes() const { return cur_; }

#include "ortools/constraint_solver/routing_ils_fast_rx_insert.inc"
#include "ortools/constraint_solver/routing_ils_fast_rx_ruin.inc"
#include "ortools/constraint_solver/routing_ils_fast_rx_recreate.inc"
#include "ortools/constraint_solver/routing_ils_fast_rx_first.inc"
#include "ortools/constraint_solver/routing_ils_fast_rx_state.inc"
};

}  // namespace
