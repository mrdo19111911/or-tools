// Fragment of routing_ils.cc (textual include): FastIlsData (no RoutingModel;
// also used by ort_cpp/bench).
#if defined(_MSC_VER) && !defined(__clang__)
#define ORT_FAST_COLD __declspec(noinline)
#else
#define ORT_FAST_COLD __attribute__((noinline, cold))
#endif
namespace {

constexpr int kFastIlsMaxNeighbors = 300;
// Neighbors of a customer whose routes are tried for "upgrade" insertions.
constexpr int kFastIlsUpgradeNeighbors = 16;
constexpr int64_t kFastIlsInfinity = std::numeric_limits<int64_t>::max() / 4;

// Plain-array copy of a simple capacitated model, possibly with a
// heterogeneous fleet. Local node 0 is the depot, local nodes 1..m are the
// customers.
struct FastIlsData {
  int m = 0;
  int num_vehicles = 0;
  int num_dims = 0;
  int num_cost_classes = 1;
  std::vector<int64_t> local_to_index;
  std::vector<int> index_to_local;
  // Arc costs (without fixed costs), one (m+1)*(m+1) matrix per cost class.
  std::vector<int64_t> dist;
  std::vector<int> cost_class;       // per vehicle, in [0, num_cost_classes)
  std::vector<int64_t> fixed;        // per vehicle
  std::vector<int64_t> demand;       // (m+1)*num_dims
  std::vector<double> demand_key;    // normalized total demand per node
  std::vector<int64_t> capacity;     // num_vehicles*num_dims
  // [patch md] Local node 0 stands for the start (row 0) and the end (column
  // 0) of the vehicle: the arc matrices of a class (cost, length or time)
  // embed the start/end of its vehicles, so vehicles may have own depots.
  // Optional route length: sum of len over the arcs of the route of v must
  // not exceed limit[v]. len is empty when there is no length dimension.
  // [patch md] One (m+1)*(m+1) matrix per length class (len_class[v]).
  std::vector<int64_t> len;          // num_len_classes*(m+1)*(m+1), [0] = 0
  int num_len_classes = 1;
  std::vector<int> len_class;        // per vehicle (all 0 if empty)
  std::vector<int64_t> limit;        // per vehicle, kFastIlsInfinity if none
  bool has_limit = false;            // some vehicle has a finite limit
  // Optional time windows (has_tw): tt[a*(m+1)+b] is the time from a to b
  // (service at a included; tt[0] is the start->end time); a visit of c must
  // start in [open[c], close[c]]; the route of v leaves the depot at or after
  // tstart[v] and is back by tend[v]. Waiting is allowed.
  // [patch md] One matrix per time class (time_class[v]).
  bool has_tw = false;
  std::vector<int64_t> tt;           // num_time_classes*(m+1)*(m+1)
  int num_time_classes = 1;
  std::vector<int> time_class;       // per vehicle (all 0 if empty)
  // [dot12] Multi-interval windows (has_mtw, implies has_tw, excludes
  // has_tcost and has_brk): a visit c with gaps starts in one of the sorted
  // disjoint [iv[i].first, iv[i].second], i in [ivb[c], ivb[c+1]) (the first
  // from open[c], the last to close[c]); empty range for the other visits.
  bool has_mtw = false;
  std::vector<int> ivb;              // m+2 entries
  std::vector<std::pair<int64_t, int64_t>> iv;
  // [patch md] Vehicles have different depots: SortRemoved then uses the
  // cheapest depot arcs over the cost classes (depot_key, set by Finalize).
  bool multi_depot = false;
  std::vector<int64_t> depot_key;    // per node
  // [patch md] Cost classes whose matrices only differ by their start/end
  // arcs (row and column 0) form a family (set by Finalize).
  int num_cost_families = 1;
  std::vector<int> cost_family;      // per cost class
  std::vector<int> family_rep;       // per family: its first cost class
  std::vector<int64_t> open, close;  // per node
  std::vector<int64_t> tstart, tend; // per vehicle
  // [patch soft] Time costs (has_tcost, implies has_tw): wage[v] per unit of
  // route duration (span cost of the time dimension, whose wage x transit
  // part is already in the arc costs: the fast path adds wage x waiting),
  // late[c] per unit of start of service after soft[c] (soft upper bound;
  // late 0 if none). The departure is chosen in [tstart[v], tsmax[v]] to
  // minimize the time cost of the route (see TimeCostOf).
  bool has_tcost = false;
  std::vector<int64_t> wage, tsmax;  // per vehicle
  // [dot13] Route duration limits (has_sub, implies has_tw; see
  // FastIlsFinalizeSub): sub[v] bound on the shortest duration, sdep[v]
  // latest departure (per vehicle; empty when !has_sub).
  bool has_sub = false;
  std::vector<int64_t> sub, sdep;
  std::vector<int64_t> soft, late;   // per node
  // [dot19] Extra time costs (has_x19, implies has_tcost; see
  // routing_ils_fast_tcost19.inc): wage[v] is then span + slack cost
  // coefficient (the cost of a unit of waiting). Per node: early[c] x
  // max(0, elo[c] - start of c) (soft lower bound), wmax[c] the largest
  // waiting after c (slack max; kFastIlsInfinity: none). Per vehicle: the
  // start / end soft bounds (coefficient 0: none), emin the end cumul min,
  // wmax0 the largest waiting at the start, ot_b / ot_c the overtime
  // (soft span upper bound, ot_c x max(0, span - ot_b)), x19_class the
  // class of these values (vehicles of one class have the same ones).
  // has_early: some cost decreasing in a visit / end time (early[c] > 0 or
  // e_loc > 0): the route schedule is then a dynamic program (TimeCostDp).
  bool has_x19 = false, has_early = false, has_wmax = false, has_ot = false;
  std::vector<int64_t> elo, early, wmax;               // per node
  std::vector<int64_t> s_lo, s_loc, s_up, s_upc;       // per vehicle
  std::vector<int64_t> e_lo, e_loc, e_up, e_upc;       // per vehicle
  std::vector<int64_t> emin, wmax0, ot_b, ot_c;        // per vehicle
  std::vector<int> x19_class;                          // per vehicle
  // [patch brk] Driver breaks (has_brk, implies has_tw; [dot12] with has_tcost
  // brk_class[v] is the break class of vehicle v (-1: no break), brk[cls]
  // its breaks, visit transits, start / end cumul bounds (FastIlsBreaks;
  // tables built by Finalize). Vehicles of one break class have the same
  // schedules for the same visits (with the same time class and range).
  bool has_brk = false;
  std::vector<FastIlsBreaks> brk;
  std::vector<int> brk_class;        // per vehicle
  std::vector<int> vehicle_class;    // vehicles with same class are identical
  std::vector<std::vector<int>> neighbors;  // per customer, closest first
  // [patch] Optional visits: penalty[c] >= 0 is the cost of not visiting c,
  // -1 if c is mandatory (all -1 when !has_optional; filled by Finalize).
  bool has_optional = false;
  std::vector<int64_t> penalty;      // per node
  // [patch] Allowed vehicles (has_allowed): allowed[c * num_vehicles + v] is
  // 1 iff vehicle v may serve c. class_mask[c] has bit k set iff vehicles of
  // class k may serve c (all ones without restrictions; set by Finalize).
  bool has_allowed = false;
  std::vector<char> allowed;
  std::vector<uint64_t> class_mask;  // per node
  // [patch] Maximum number of non-empty routes (num_vehicles: no limit).
  int max_routes = 0;
  // [patch md] Penalties of the forced-inactive indices (not in the data).
  int64_t cost_offset = 0;
  // [patch pd] Pickup & delivery pairs (has_pd): sibling[c] is the other
  // node of the pair of c (0 if none), pd_role[c] is 1 for a pickup, 2 for a
  // delivery, 0 otherwise. A pair is always served by one route, pickup
  // first. run_dim is the capacity dimension whose demands may be negative
  // (deliveries; -1 if none): its load is checked all along the route (the
  // running load, from 0 at the start, must stay <= capacity), the other
  // dimensions by their route totals.
  bool has_pd = false;
  mutable std::vector<int> sibling;        // per node (empty when !has_pd)
  std::vector<char> pd_role;         // per node (empty when !has_pd)
  int run_dim = -1;
  // [patch pdo] Optional pairs (set by Finalize): some pair has penalty[p] >=
  // 0 and penalty[d] >= 0; it is served whole (one route, p first) or left
  // out whole at cost penalty[p] + penalty[d]. Finalize makes both penalties
  // -1 when either one is (a mandatory index makes its pair mandatory).
  bool has_pdo = false;
  // [patch lifo] Order of the pairs on the routes of each vehicle (has_pol):
  // policy[v] is 0 (any order), 1 (LIFO: pairs nested like a stack) or 2
  // (FIFO: deliveries in the order of the pickups). mixed_pol: not the same
  // for every vehicle (set by Finalize; vehicles of one class then share it).
  // Empty when !has_pol.
  bool has_pol = false;
  bool mixed_pol = false;
  std::vector<char> policy;          // per vehicle
  std::vector<int> class_base;       // per vehicle class (set by Finalize)
  // [patch bal] Global span cost (has_gs): gs_coef x the largest route length
  // under the gs matrices (one (m+1)*(m+1) matrix per class gs_class[v],
  // [0] = 0; empty routes do not count). Excludes has_tcost and has_brk.
  bool has_gs = false;
  int64_t gs_coef = 0;
  std::vector<int64_t> gs;           // num_gs_classes*(m+1)*(m+1)
  int num_gs_classes = 1;
  std::vector<int> gs_class;         // per vehicle
  bool gs_is_len = false;            // gs == len and gs_class == len_class
  // [patch inc] Incompatible visit types (has_inc): ibit[c] is the bit of
  // the type of c (0: no type, or a type without incompatibility, or a
  // visit ignored by the incompatibilities), ibad[c] the bits of the types
  // that may not share a route with c. Visits c and e may share a route iff
  // (ibad[c] & ibit[e]) == 0 (symmetric). Empty when !has_inc.
  bool has_inc = false;
  // [dot13] Same-vehicle groups other than pairs (routing_ils_fast_group.inc):
  // grp[c] = 1 + group of c (0: none); members of group g:
  // grp_mem[grp_first[g] .. grp_first[g + 1]). Empty without groups.
  std::vector<int> grp, grp_first, grp_mem;
  FastIlsDisj dj;  // [dot20] routing_ils_fast_disj_data.inc
  int64_t uc_cut = 0;  // [d25p] cost of the arcs cut by NextVar, 0: none
  FastIlsReload rl;  // [d22c] routing_ils_fast_reload_data.inc
  FastIlsPdAlt pa;  // [dot20 pdalt] routing_ils_fast_pdalt_data.inc
  // [dot14] Locks (routing_ils_fast_locks.inc): lock[v] = the locked first
  // visits of route v, closed[v] = 1 if route v is exactly lock[v]. Empty
  // without locks.
  std::vector<std::vector<int>> lock;
  std::vector<char> closed;
  // [dot17] Some locked pickup has a free delivery (FastIlsSetLocks): the
  // running load of a route is checked after each recreate.
  bool has_half = false;
  // [d25e] Loads on board delivered outside pairs (routing_ils_fast_sl_build.inc).
  bool stock = false;
  FastIlsRes res;  // [d22b] shared resources (routing_ils_fast_res_data.inc)
  FastIlsMdim md;  // [d23c] routing_ils_fast_mdim_data.inc
  FastIlsWa wa;  // [d24b] wide allowed vehicles (routing_ils_fast_wa_data.inc)
  FastIlsRtData rt;  // [d23a] visit types (routing_ils_fast_rtype_data.inc)
  FastIlsStnData stn;  // [c21] pair time bounds (routing_ils_fast_stn_data.inc)
  FastIlsTdtData tdt;  // [d22a] time-dependent transits (routing_ils_fast_tdt_data.inc)
  FastIlsDepData dep;  // [d23d] load-dependent transits (routing_ils_fast_dep_data.inc)
  FastIlsXc xc;  // [d23b] amortized / energy / used when empty (amort_data.inc)
  FastIlsDock dk;  // [d23e] dock limit (routing_ils_fast_dock_data.inc)
  FastIlsTdim td;  // [d24a] extra lengths, second time (routing_ils_fast_tdim_data.inc)
  FastIlsRg rg;  // [d25b] range dimensions (routing_ils_fast_rg_data.inc)
  FastIlsCq cq;  // [d25d] those with unary transits, linked starts
  FastIlsEb eb;  // [d25b] soft bounds on route end loads
  FastIlsUc uc;  // [d25c] user constraints (routing_ils_fast_uc_data.inc)
  std::vector<uint64_t> ibit, ibad;  // per node
  // [patch] False if the data cannot be handled (too many vehicle classes
  // with allowed-vehicle restrictions).
  bool valid = true;
  int64_t D(int a, int b) const { return dist[a * (m + 1) + b]; }
  const int64_t* Dist(int cost_class) const {
    return dist.data() + static_cast<size_t>(cost_class) * (m + 1) * (m + 1);
  }
  const int64_t* Len(int lc) const {
    return len.data() + static_cast<size_t>(lc) * (m + 1) * (m + 1);
  }
  // [dot12] Earliest start of c at or after t >= open[c] (t if c has no
  // gap; > close[c] if none). Feasibility at c: Up(c, t) <= close[c]. Out of
  // line (cold): the search loops without gaps keep their code.
  ORT_FAST_COLD int64_t Up(int c, int64_t t) const {
    for (int i = ivb[c]; i < ivb[c + 1]; ++i) {
      if (t <= iv[i].second) return std::max(t, iv[i].first);
    }
    return t;
  }
  // [dot12] Latest start of c at or before t <= close[c] (t if c has no gap
  // or t < open[c]).
  ORT_FAST_COLD int64_t Down(int c, int64_t t) const {
    for (int i = ivb[c + 1] - 1; i >= ivb[c]; --i) {
      if (t >= iv[i].first) return std::min(t, iv[i].second);
    }
    return t;
  }
  int64_t UpIf(bool on, int c, int64_t t) const {
    if (on) [[unlikely]] return Up(c, t);
    return t;
  }
  int64_t DownIf(int c, int64_t t) const { return has_mtw ? Down(c, t) : t; }
  bool Gaps(int c) const { return has_mtw && ivb[c] != ivb[c + 1]; }
  template <bool kOn>
  int64_t UpT(int c, int64_t t) const {
    if constexpr (kOn) return Up(c, t);
    return t;
  }
  const int64_t* Tt(int tc) const {
    return tt.data() + static_cast<size_t>(tc) * (m + 1) * (m + 1);
  }
  const int64_t* Gs(int gc) const {
    return gs.data() + static_cast<size_t>(gc) * (m + 1) * (m + 1);
  }
};

}  // namespace
