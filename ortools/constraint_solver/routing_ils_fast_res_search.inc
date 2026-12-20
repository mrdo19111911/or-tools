// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d22b]
// shared resources (FastIlsRes). Each used route of a vehicle that needs a
// resource has a mask of the resource classes it fits; res_cnt_[mask]
// counts the committed routes per mask. After a recreate the touched routes
// get their new masks; the candidate is refused (as a failed recreate) if
// a used route fits no class or the Hall condition fails. The Hall test
// only runs when a mask shrinks or a route opens (more fitting classes or
// fewer routes keep it true).
 public:
  int64_t res_rejects() const { return res_rejects_; }
  // No state of the search fit the resources (best routes invalid).
  bool res_failed() const { return res_on_ && res_def_ > 0; }

 private:
  // Route of v (timed resources): earliest end when leaving at -infinity,
  // time without waiting, latest departure; returns the lateness at the
  // visits when leaving at -infinity (0 if none; then exact, else early stop
  // unless `full`).
  int64_t ResScan(int v, bool full, int64_t* e_end, int64_t* total,
                  int64_t* latest) const {
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[v]);
    int64_t e = 0, tot = 0, lat = kFastIlsInfinity, late = 0;
    int prev = 0;
    for (const int c : seq_[v]) {
      const int64_t t = tt[prev * n + c];
      e = prev == 0 ? d_.open[c] : std::max(d_.open[c], e + t);
      tot += t;
      if (e > d_.close[c]) {
        late += e - d_.close[c];
        if (!full) return late;
      }
      lat = std::min(lat, d_.close[c] - tot);
      prev = c;
    }
    *e_end = e + tt[prev * n];
    *total = tot + tt[prev * n];
    *latest = lat;
    return late;
  }

  // Fitting classes of the current route of v (0 if empty or no resource).
  uint32_t ResMaskOf(int v) const {
    const FastIlsRes& r = d_.res;
    if (seq_[v].empty() || !r.need[v]) return 0;
    if (!r.timed) return r.vmask[v];
    int64_t e, total, latest;
    if (ResScan(v, false, &e, &total, &latest) > 0) return 0;
    return r.Fits(v, e, total, latest);
  }

  // Repair search cost of the candidate state: kFastIlsResPen per route left
  // without a resource, plus kFastIlsResPerTime per unit of time of the best
  // assignment of the routes to the classes (routing_ils_fast_res_assign.inc).
  int64_t ResRepairPen() {
    uint32_t w = 0;
    res_new_def_ = d_.res.Deficit(res_cnt_, &res_buf_, &w);
    if (res_new_def_ == 0) return 0;
    int64_t pen = kFastIlsResPen * res_new_def_;
    if (!d_.res.timed) return pen;
    return pen + kFastIlsResPerTime * ResAssignCost();  // [merge22]
  }

  // Init, after the greedy completion (which ignores the resources): if the
  // routes cannot all get a resource, a repair search (the main loop with
  // ResRepairPen in the cost, see ResOk) runs until they can, for at most
  // kFastIlsResRepair; if it fails, the main search goes on with it (see
  // res_failed).
  bool ResStart() {
    if (ResInit()) return true;
    res_pen_ = ResRepairPen();
    res_def_ = res_new_def_;
    cost_ += res_pen_;
    best_cost_ = cost_;
    best_seq_ = seq_;
    // Hot: the schedule of a 20x longer search (stopped by the poll).
    const absl::Time stop = absl::Now() + kFastIlsResRepair;
    Run(kFastIlsResRepair * 20, [this, stop](int64_t, int64_t) {
      return res_def_ > 0 && absl::Now() < stop;
    });
    if (res_prof_) {
      fprintf(stderr, "fastils resources: repair %s after %lld iterations\n",
              res_def_ == 0 ? "done" : "failed",
              static_cast<long long>(iterations_));
    }
    return true;
  }

  // Init: masks and counts of the loaded routes; false if no assignment.
  bool ResInit() {
    const int nv = d_.num_vehicles;
    res_mask_.assign(nv, 0);
    res_new_.assign(nv, 0);
    res_used_.assign(nv, 0);
    res_new_used_.assign(nv, 0);
    res_cnt_.assign(d_.res.cap.size(), 0);
    res_pending_ = false;
    res_prof_ = std::getenv("ORT_ILS_FAST_PROFILE") != nullptr;
    for (int v = 0; v < nv; ++v) {
      if (!d_.res.need[v] || seq_[v].empty()) continue;
      res_mask_[v] = ResMaskOf(v);
      res_used_[v] = 1;
      ++res_cnt_[res_mask_[v]];
    }
    return d_.res.Hall(res_cnt_, &res_buf_);
  }

  // After a successful recreate: false refuses the candidate.
  // In the repair search (res_def_ > 0) every candidate passes and
  // res_pen_delta_ (added to its cost) prices the change of ResRepairPen.
  bool ResOk() {
    const bool repair = res_def_ > 0;
    res_pen_delta_ = 0;
    bool check = false;
    for (const int v : touched_) {
      if (!d_.res.need[v]) continue;
      const bool used = !seq_[v].empty();
      const uint32_t mask = used ? ResMaskOf(v) : 0;
      if (used && mask == 0 && !repair) return ResRefuse();
      res_new_[v] = mask;
      res_new_used_[v] = used;
      if (used && (!res_used_[v] || (res_mask_[v] & ~mask) != 0)) check = true;
    }
    ResApply(+1);
    res_pending_ = true;
    if (repair) [[unlikely]] {
      res_new_pen_ = ResRepairPen();
      res_pen_delta_ = res_new_pen_ - res_pen_;
      return true;
    }
    if (check && !d_.res.Hall(res_cnt_, &res_buf_)) {
      ResUndo();
      return ResRefuse();
    }
    return true;
  }

  bool ResRefuse() {
    ++res_rejects_;
    if (res_prof_ && (res_rejects_ & 0xFFFFF) == 0) {
      fprintf(stderr, "fastils resources: %lld refused of %lld iterations\n",
              static_cast<long long>(res_rejects_),
              static_cast<long long>(iterations_));
    }
    return false;
  }

  // sign +1: counts of the committed masks -> candidate ones; -1: back.
  void ResApply(int sign) {
    for (const int v : touched_) {
      if (!d_.res.need[v]) continue;
      if (res_used_[v]) res_cnt_[res_mask_[v]] -= sign;
      if (res_new_used_[v]) res_cnt_[res_new_[v]] += sign;
    }
  }

  // Candidate refused (by the acceptance): counts back to the committed ones.
  void ResUndo() {
    if (!res_pending_) return;
    ResApply(-1);
    res_pending_ = false;
  }

  // Candidate accepted.
  void ResCommit() {
    if (!res_pending_) return;
    for (const int v : touched_) {
      if (!d_.res.need[v]) continue;
      res_mask_[v] = res_new_[v];
      res_used_[v] = res_new_used_[v];
    }
    if (res_def_ > 0) {  // repair search
      res_def_ = res_new_def_;
      res_pen_ = res_new_pen_;
    }
    res_pending_ = false;
  }

  // Repair search costs: per route left without a resource (above any sum of
  // the second), per unit of time a route misses (capped).
  static constexpr int64_t kFastIlsResPen = int64_t{1} << 50;
  static constexpr int64_t kFastIlsResPerTime = int64_t{1} << 20;
  static constexpr int64_t kFastIlsResMaxViol = (int64_t{1} << 19) - 1;
  static constexpr absl::Duration kFastIlsResRepair = absl::Seconds(2);
  const bool res_on_ = d_.res.on;
  int res_def_ = 0, res_new_def_ = 0;  // deficiency (repair search if > 0)
  int64_t res_pen_ = 0, res_new_pen_ = 0;  // ResRepairPen (repair search)
  int64_t res_pen_delta_ = 0;              // see ResOk
  bool res_pending_ = false;
  bool res_prof_ = false;
  int64_t res_rejects_ = 0;
  std::vector<uint32_t> res_mask_, res_new_;  // per vehicle
  std::vector<char> res_used_, res_new_used_;  // per vehicle
  std::vector<int> res_cnt_, res_buf_;         // per mask of classes
#include "ortools/constraint_solver/routing_ils_fast_res_assign.inc"  // [merge22]
