// Fragment of routing_ils.cc (textual include): FastIlsConfig and class
// FastSisrSearch (no RoutingModel; also used by ort_cpp/bench). The class
// body is split into routing_ils_fast_*.inc fragments, included in order.
namespace {

// Forced inlining of the pieces of the long hot functions (RecreateScan)
// and of the lambdas they share: the generated code is that of a single
// function, as before the split.
#if defined(_MSC_VER) && !defined(__clang__)
#define ORT_FAST_INLINE __forceinline
#if _MSVC_LANG >= 202002L
#define ORT_FAST_LAMBDA_INLINE [[msvc::forceinline]]
#else
#define ORT_FAST_LAMBDA_INLINE
#endif
#else
#define ORT_FAST_INLINE inline __attribute__((always_inline))
#define ORT_FAST_LAMBDA_INLINE __attribute__((always_inline))
#endif

struct FastIlsConfig {
  double avg_removed = 10;
  double max_string = 10;
  double split_rate = 0.5;
  double split_depth = 0.01;
  double blink_rate = 0.01;
  double t0 = 100;
  double tf = 1;
  bool auto_t = false;  // [d25m] t0, tf measured (ProbeTemperatures)
  // If > 0, a removed customer is only inserted next to one of its this many
  // nearest neighbors (or in an empty route); 0 scans all positions.
  int insert_neighbors = 0;
};

class FastSisrSearch {
 public:
#include "ortools/constraint_solver/routing_ils_fast_ctor.inc"
#include "ortools/constraint_solver/routing_ils_fast_init.inc"
#include "ortools/constraint_solver/routing_ils_fast_load_filter.inc"  // [merge23]
#include "ortools/constraint_solver/routing_ils_fast_times.inc"
#include "ortools/constraint_solver/routing_ils_fast_bd_search.inc"
#include "ortools/constraint_solver/routing_ils_fast_timecost.inc"
#include "ortools/constraint_solver/routing_ils_fast_gapsched.inc"  // [dot17]
#include "ortools/constraint_solver/routing_ils_fast_tcost19.inc"  // [dot19]
#include "ortools/constraint_solver/routing_ils_fast_span.inc"
#include "ortools/constraint_solver/routing_ils_fast_group_search.inc"
#include "ortools/constraint_solver/routing_ils_fast_loads.inc"
#include "ortools/constraint_solver/routing_ils_fast_ruin.inc"
#include "ortools/constraint_solver/routing_ils_fast_recreate.inc"
#include "ortools/constraint_solver/routing_ils_fast_vtype.inc"
#include "ortools/constraint_solver/routing_ils_fast_upgrade.inc"
#include "ortools/constraint_solver/routing_ils_fast_pair.inc"
#include "ortools/constraint_solver/routing_ils_fast_pair_eval.inc"
#include "ortools/constraint_solver/routing_ils_fast_scan.inc"
#include "ortools/constraint_solver/routing_ils_fast_scan_compact.inc"  // [merge23]
#include "ortools/constraint_solver/routing_ils_fast_scan_routes.inc"
#include "ortools/constraint_solver/routing_ils_fast_scan_apply.inc"
#include "ortools/constraint_solver/routing_ils_fast_lock_search.inc"
#include "ortools/constraint_solver/routing_ils_fast_members.inc"
#include "ortools/constraint_solver/routing_ils_fast_mzip_tr.inc"  // [d24c]
#include "ortools/constraint_solver/routing_ils_fast_fd.inc"  // [d24d]
#include "ortools/constraint_solver/routing_ils_fast_rs.inc"  // [d24e]
#include "ortools/constraint_solver/routing_ils_fast_pdlimit_search.inc"  // [c21]
#include "ortools/constraint_solver/routing_ils_fast_disj.inc"  // [dot20]
#include "ortools/constraint_solver/routing_ils_fast_sameact.inc"  // [dot20]
#include "ortools/constraint_solver/routing_ils_fast_pdalt.inc"  // [dot20 pdalt]
#include "ortools/constraint_solver/routing_ils_fast_tdt_search.inc"  // [d22a]
#include "ortools/constraint_solver/routing_ils_fast_dep_search.inc"  // [d23d]
#include "ortools/constraint_solver/routing_ils_fast_reload.inc"  // [d22c]
#include "ortools/constraint_solver/routing_ils_fast_reload_ins.inc"  // [d22c]
#include "ortools/constraint_solver/routing_ils_fast_res_search.inc"  // [d22b]
#include "ortools/constraint_solver/routing_ils_fast_mdim_search.inc"  // [d23c]
#include "ortools/constraint_solver/routing_ils_fast_wa_search.inc"  // [d24b]
#include "ortools/constraint_solver/routing_ils_fast_sg_search.inc"  // [d25p]
#include "ortools/constraint_solver/routing_ils_fast_amort_search.inc"  // [d23b]
#include "ortools/constraint_solver/routing_ils_fast_rtype_check.inc"  // [d23a]
#include "ortools/constraint_solver/routing_ils_fast_rtype_sel.inc"  // [d23a]
#include "ortools/constraint_solver/routing_ils_fast_dock_search.inc"  // [d23e]
#include "ortools/constraint_solver/routing_ils_fast_xover.inc"  // [d23g]
#include "ortools/constraint_solver/routing_ils_fast_pop.inc"  // [d23g]
#include "ortools/constraint_solver/routing_ils_fast_auto_probe.inc"  // [d25m]
#include "ortools/constraint_solver/routing_ils_fast_tdim_search.inc"  // [d24a]
#include "ortools/constraint_solver/routing_ils_fast_rg_search.inc"  // [d25b]
#include "ortools/constraint_solver/routing_ils_fast_cq_search.inc"  // [d25d]
#include "ortools/constraint_solver/routing_ils_fast_rg_station.inc"  // [d25b]
#include "ortools/constraint_solver/routing_ils_fast_rg_polish.inc"  // [d25b]
#include "ortools/constraint_solver/routing_ils_fast_sl_search.inc"  // [d25e]
#include "ortools/constraint_solver/routing_ils_fast_uc_state.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_search.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_op_search.inc"  // [d25h]
#include "ortools/constraint_solver/routing_ils_fast_ps_search.inc"  // [d25k]
#include "ortools/constraint_solver/routing_ils_fast_pk_search.inc"  // [d25k]
#include "ortools/constraint_solver/routing_ils_fast_pf_recreate.inc"  // [d25k]
};
#undef ORT_FAST_INLINE
#undef ORT_FAST_LAMBDA_INLINE

}  // namespace
