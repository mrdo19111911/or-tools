// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): data members.
  const FastIlsData& d_;
  const FastIlsConfig cfg_;
  std::mt19937_64 rng_;
  std::vector<std::vector<int>> seq_;
  std::vector<int64_t> load_;
  std::vector<int64_t> rcost_;
  std::vector<int> route_of_;
  std::vector<int> pos_;
  int64_t cost_ = 0;
  // Undo log.
  std::vector<int> touched_;
  std::vector<char> is_touched_;
  std::vector<std::vector<int>> bak_seq_;
  std::vector<std::vector<int64_t>> arc_;
  std::vector<std::vector<int64_t>> bak_arc_;
  std::vector<int64_t> dist_t_;
  std::vector<int> active_, opened_, fit_, empty_idx_;
  std::vector<std::vector<int>> empties_;
  int num_classes_ = 0;
  int knn_ = 0;
  bool prof_on_ = false;
  bool symmetric_ = false;
  // Heterogeneous fleet: several cost classes and/or route length limits.
  bool hetero_ = false;
  std::vector<int64_t> rlen_, bak_rlen_, len_t_;
  // csum_[v * num_cost_classes + cc]: arc cost of route v under class cc.
  std::vector<int64_t> csum_, bak_csum_;
  // [patch md] csum_ per cost family (see RebuildArcs, CostUnder).
  bool fam_mode_ = false;
  int ncs_ = 1;
  std::vector<int64_t> dep_out_, dep_in_;  // [cc * (m+1) + c]
  std::vector<const int64_t*> rowp_, colp_;
  // Time windows (see RebuildTimes).
  bool tw_ = false;
  std::vector<std::vector<int64_t>> es_, ls_, bak_es_, bak_ls_;
  std::vector<char> tbad_, bak_tbad_;
  std::vector<int64_t> tt_t_;
  // [patch md] Several length / time matrices; rows and columns of the
  // current customer per class (RecreateScan); scratch schedules.
  bool multi_len_ = false;
  bool multi_time_ = false;
  std::vector<const int64_t*> lrowp_, lcolp_, trowp_, tcolp_;
  std::vector<int64_t> ues_, uls_;
  std::vector<int> pred_, succ_, first_, last_, emptied_;
  std::vector<int64_t> arcin_, arcout_, nb_out_, nb_in_;
  std::vector<int64_t> bak_load_;
  std::vector<int64_t> bak_cost_;
  std::vector<int> removed_;
  // [patch] Optional visits / allowed vehicles / limit on routes (ext_).
  bool ext_ = false;
  int max_routes_ = 0;
  int used_ = 0, bak_used_ = 0;     // number of non-empty routes
  std::vector<uint64_t> rmask_, bak_rmask_;  // AND of class_mask over route
  // [patch inc] Incompatible visit types: OR of ibit over route (inc_).
  bool inc_ = false;
  bool type_order_ = false;  // SortRemoved groups by type (Init)
  std::vector<uint64_t> imask_, bak_imask_;
  std::vector<char> unserved_flag_;  // 1 iff c is currently left out
  std::vector<int> unserved_;        // left-out optional visits
  std::vector<int> pulled_;          // left-out visits taken by the ruin
  std::vector<int> dropped_now_;     // visits left out by the recreate
  std::vector<int64_t> pull_stamp_;
  int64_t ruin_stamp_ = 0;
  int64_t pen_ = 0;                  // total penalty of unserved_
  // [patch pd] Pickup & delivery pairs (pd_), running load (run_, see
  // RebuildLoads) and InsertPair scratch arrays (per gap deltas of the cost /
  // length of the pickup and of the delivery, suffix minima).
  bool pd_ = false;
  bool pdo_ = false;  // [patch pdo] some pair is optional (d_.has_pdo)
  bool run_ = false;
  std::vector<std::vector<int64_t>> rl_, smax_, bak_rl_, bak_smax_;
  std::vector<int64_t> pd_dp_, pd_dq_, pd_suf_, pd_dpl_, pd_dql_;
  std::vector<int64_t> pd_dpt_, pd_dqt_;  // [patch soft] time detours
  // [patch lifo] Pair order labels (pol_, see RebuildPolicy), backups,
  // scratch stack / queue and drop flags (LoadRoutes).
  bool pol_ = false;
  struct PolLab {
    int pk = 0;  // pickups among the first g visits
    int dl = 0;  // deliveries among the first g visits
  };
  std::vector<std::vector<PolLab>> lab_, bak_lab_;
  mutable std::vector<char> okl_, okf_;
  std::vector<char> bak_okl_, bak_okf_;
  mutable std::vector<int> pol_stk_;
  std::vector<char> pol_drop_;
  // [patch soft] Time costs (tc_, see TimeCostOf): per route the exact time
  // cost and the waiting of its earliest schedule; scratch arrays.
  bool tc_ = false;
  std::vector<int64_t> tcost_, twlo_, bak_tcost_, bak_twlo_;
  std::vector<int64_t> tc_c_, tc_s_, tc_l_;
  // [dot19] Scratch of TimeCost19 / TimeCostDp (const evaluators).
  mutable std::vector<int64_t> t19_lo_, t19_c_, t19_s_, t19_l_, t19_kp_, t19_kw_;
  mutable FastIlsSlope slope_;
  std::vector<int> tc_seq_;
  FastIlsBrkSpan bsp_;  // [dot12] time costs with breaks (BrkTimeCost)
  // [dot18] breaks + lateness / duration limit ([dot18b] FastIlsBrkDp;
  // bins_: a route with an inserted visit, BrkSpanInsOk; bok_: BrkSubOk).
  mutable FastIlsBrkDp bdp_;
  mutable std::vector<int> bins_, bok_;
  mutable int bok_w_ = -1;
  // [patch brk] Driver breaks (brk_): per route its break schedule (see
  // BreakTimes) and backups, the same for route v under another vehicle
  // (FindUpgradeInsertion), forward scratch rows (BreakFits).
  bool brk_ = false;
  std::vector<std::vector<int64_t>> bE_, bL_, bak_bE_, bak_bL_;
  std::vector<std::vector<int>> bR_, bak_bR_;
  std::vector<int64_t> ubE_, ubL_;
  std::vector<int> ubR_;
  mutable std::vector<int64_t> bf_a_, bf_b_;
  std::vector<int64_t> pb_p_, pb_c_, pb_t_;  // InsertPair break states
  std::vector<char> single_ok_;  // per (vehicle class, visit): 0 unknown
  // [patch bal] Global span (gs_): per route its length under the gs matrix
  // of its vehicle (and backups), the span cost included in cost_, the
  // longest route during a recreate (gmax_), transposed matrices and the
  // rows / columns of the current visit per class, insertion length bounds.
  bool gs_ = false;
  std::vector<int64_t> glen_, bak_glen_, gs_t_, gub_;
  std::vector<const int64_t*> growp_, gcolp_;
  int64_t span_ = 0;
  int64_t gmax_ = 0;
  // Recreate helpers.
  std::vector<int64_t> class_stamp_;
  int64_t stamp_ = 0;
  int64_t blink_left_ = 0;
  double blink_log_ = 0;
  // Best solution.
  int64_t best_cost_ = 0;
  std::vector<std::vector<int>> best_seq_;
  int64_t iterations_ = 0;
  uint64_t prof_ruin_ = 0, prof_recreate_ = 0, prof_rest_ = 0;
  uint64_t prof_removed_ = 0, prof_touched_ = 0, prof_accept_ = 0;
  uint64_t prof_evals_ = 0, prof_sort_ = 0, prof_scan_ = 0, prof_ins_ = 0;
  // [dot14] Locks (routing_ils_fast_lock_search.inc), last so that the
  // offsets of the other members do not change.
  std::vector<int> lk_;     // per vehicle: number of locked first visits
  std::vector<char> lkc_;   // per visit: locked (with locks only)
  bool locks_ = false;
