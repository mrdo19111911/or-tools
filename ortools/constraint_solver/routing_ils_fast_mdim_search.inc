// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d23c] (a)
// extra running load dimensions (FastIlsMdim::dims), kept like run_dim:
// md_l_[v] prefix loads, md_m_[v] suffix maxima (position-major, ne values
// per gap, FastIlsMdimLoads), rebuilt by RebuildLoads, saved by Touch and
// restored by Revert. Checks (O(ne) per position, no allocation):
// - single visit at gap i (RecreateScan run_ok): MdSel(v, c), MdPos(i);
// - pair (PairRouteOk): MdPairOk, exact;
// - route moved to vehicle w (RouteFits): MdUpFits; upgrade with a visit:
//   MdUpSel then MdPos per gap (exact);
// - safety net after each recreate (Run) and Init: MdNetOk / MdAllOk.
  // Extra running loads of route v (called by RebuildLoads).
  void MdRebuild(int v) {
    const std::vector<int>& s = seq_[v];
    FastIlsMdimLoads(s.data(), s.size(), d_.demand.data(), d_.num_dims,
                     d_.md.dims.data(), md_ne_, &md_l_[v], &md_m_[v]);
  }
  void MdTouch(int v) {
    md_bl_[v] = md_l_[v];
    md_bm_[v] = md_m_[v];
  }
  void MdRevert(int v) {
    md_l_[v].swap(md_bl_[v]);
    md_m_[v].swap(md_bm_[v]);
  }
  // RecreateScan: visit c (outside pairs, demand >= 0) on route v.
  void MdSel(int v, int c) {
    const int nd = d_.num_dims;
    md_sm_ = md_m_[v].data();
    for (int e = 0; e < md_ne_; ++e) {
      const int k = d_.md.dims[e];
      md_room_[e] = d_.capacity[static_cast<size_t>(v) * nd + k] -
                    d_.demand[static_cast<size_t>(c) * nd + k];
    }
  }
  // True if the visit of MdSel fits at gap i.
  bool MdPos(int i) const {
    const int64_t* m = md_sm_ + static_cast<size_t>(i) * md_ne_;
    for (int e = 0; e < md_ne_; ++e) {
      if (m[e] > md_room_[e]) return false;
    }
    return true;
  }
  // True if route v with c anywhere (c = 0: v as it is) keeps every extra
  // running load within the capacities of vehicle w (exact for c = 0, else
  // sufficient: the largest load plus the demand of c).
  bool MdUpFits(int v, int w, int c) const {
    const int nd = d_.num_dims;
    const int64_t* m = md_m_[v].data();
    for (int e = 0; e < md_ne_; ++e) {
      const int k = d_.md.dims[e];
      if (m[e] + d_.demand[static_cast<size_t>(c) * nd + k] >
          d_.capacity[static_cast<size_t>(w) * nd + k]) {
        return false;
      }
    }
    return true;
  }
  // Upgrade of route v to vehicle w with visit c (upgrade.inc): route v as
  // it is must fit w (exact); then MdPos(i) tells, exactly, if c fits at gap
  // i under the capacities of w (state as MdSel).
  bool MdUpSel(int v, int w, int c) {
    if (!MdUpFits(v, w, 0)) return false;
    const int nd = d_.num_dims;
    md_sm_ = md_m_[v].data();
    for (int e = 0; e < md_ne_; ++e) {
      const int k = d_.md.dims[e];
      md_room_[e] = d_.capacity[static_cast<size_t>(w) * nd + k] -
                    d_.demand[static_cast<size_t>(c) * nd + k];
    }
    return true;
  }
  // Pair p at gap i, its delivery q at gap j >= i of route v (PairRouteOk).
  bool MdPairOk(int v, int i, int p, int j, int q) const {
    const int nd = d_.num_dims;
    int64_t qp[kFastIlsMdimMaxRunning], qpd[kFastIlsMdimMaxRunning],
        cap[kFastIlsMdimMaxRunning];
    for (int e = 0; e < md_ne_; ++e) {
      const int k = d_.md.dims[e];
      qp[e] = d_.demand[static_cast<size_t>(p) * nd + k];
      qpd[e] = qp[e] + d_.demand[static_cast<size_t>(q) * nd + k];
      cap[e] = d_.capacity[static_cast<size_t>(v) * nd + k];
    }
    return FastIlsMdimPairFits(md_l_[v].data(), md_m_[v].data(), md_ne_, i,
                               j, qp, qpd, cap);
  }
  // Safety net: the touched routes keep every extra running load.
  bool MdNetOk() const {
    for (const int v : touched_) {
      if (!MdUpFits(v, v, 0)) return false;
    }
    return true;
  }
  bool MdAllOk() const {
    for (int v = 0; v < d_.num_vehicles; ++v) {
      if (!MdUpFits(v, v, 0)) return false;
    }
    return true;
  }
  // Route elimination (end of Ruin): now and then the whole smallest route
  // goes back to Recreate as well, so tight two-load pickup and delivery
  // instances can lose a vehicle (SISR strings rarely empty a full route).
  void MdRouteRuin() {
    if (Uniform() >= md_rr_ || locks_ || !d_.grp.empty() || rt_on_) return;
    int best = -1;
    size_t best_len = SIZE_MAX;
    for (const int v : active_) {
      const size_t len = seq_[v].size();
      if (len == 0 || is_touched_[v] || len >= best_len) continue;
      best = v;
      best_len = len;
    }
    if (best < 0) return;
    Touch(best);
    for (const int c : seq_[best]) RemoveCustomer(best, c);
    seq_[best].clear();
    RebuildArcs(best);
    emptied_.push_back(best);
    --used_;
  }
  static double MdRrRate() {
    const char* e = std::getenv("ORT_MD_RR");
    return e != nullptr ? std::atof(e) : 0.02;
  }
  std::vector<std::vector<int64_t>> MdZero() const {
    return std::vector<std::vector<int64_t>>(
        md_on_ ? d_.num_vehicles : 0, std::vector<int64_t>(md_ne_, 0));
  }

  // Members (initialized in this order, after d_).
  const bool md_on_ = d_.has_pd && d_.run_dim >= 0 && !d_.md.dims.empty();
  const int md_ne_ = md_on_ ? d_.md.ne() : 0;
  std::vector<std::vector<int64_t>> md_l_ = MdZero(), md_m_ = MdZero(),
                                    md_bl_ = MdZero(), md_bm_ = MdZero();
  const double md_rr_ = md_on_ ? MdRrRate() : 0.0;
  const int64_t* md_sm_ = nullptr;          // MdSel: suffix maxima of v
  int64_t md_room_[kFastIlsMdimMaxRunning];  // MdSel: room per dimension
