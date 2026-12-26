// Copyright 2010-2025 Google LLC
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include "ortools/constraint_solver/routing_ils.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>  // [d25a]
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <random>
#include <string>  // [d25a]
#include <unordered_map>
#include <utility>
#include <vector>

#include "absl/functional/bind_front.h"
#include "absl/log/check.h"
#include "absl/log/log.h"
#include "absl/strings/str_cat.h"  // [d25a]
#include "absl/strings/str_format.h"  // [d27d]
#include "absl/strings/str_join.h"  // [d27d]
#include "absl/strings/str_replace.h"  // [d27d]
#include "absl/time/time.h"
#include "absl/types/span.h"
#include "google/protobuf/repeated_ptr_field.h"
#include "google/protobuf/util/message_differencer.h"  // [d25a]
#include "ortools/base/protoutil.h"  // [d25a]
#include "ortools/constraint_solver/constraint_solver.h"
#include "ortools/constraint_solver/routing.h"
#include "ortools/constraint_solver/routing_ils.pb.h"
#include "ortools/constraint_solver/routing_lp_scheduling.h"
#include "ortools/constraint_solver/routing_parameters.h"  // [d25a]
#include "ortools/constraint_solver/routing_parameters.pb.h"
#include "ortools/constraint_solver/routing_search.h"
#include "ortools/constraint_solver/routing_types.h"
#include "ortools/util/saturated_arithmetic.h"
#include "ortools/constraint_solver/big_solve.h"  // [d27d]
#include "ortools/constraint_solver/tc_solve.h"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_port.inc"  // [d25m]

namespace operations_research {

#include "ortools/constraint_solver/routing_ils_strategies.inc"
#include "ortools/constraint_solver/routing_ils_cooling.inc"
#include "ortools/constraint_solver/routing_ils_acceptance.inc"
#include "ortools/constraint_solver/routing_ils_solution.inc"
#include "ortools/constraint_solver/routing_ils_ruin.inc"
#include "ortools/constraint_solver/routing_ils_sisr_ruin.inc"
#include "ortools/constraint_solver/routing_ils_builders.inc"

// ---------------------------------------------------------------------------
// [patch] Fast-path ILS: array-based SISR ruin & recreate + simulated annealing.
// ---------------------------------------------------------------------------
#include "ortools/constraint_solver/routing_ils_fast_strict.inc"  // [d25a]
#include "ortools/constraint_solver/routing_ils_fast_uc_own.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_breaks.inc"
#include "ortools/constraint_solver/routing_ils_fast_brkdist.inc"
#include "ortools/constraint_solver/routing_ils_fast_bd_run.inc"
#include "ortools/constraint_solver/routing_ils_fast_brk_span.inc"
#include "ortools/constraint_solver/routing_ils_fast_brk_late.inc"  // [dot18]
#include "ortools/constraint_solver/routing_ils_fast_brk_dp.inc"  // [dot18b]
#include "ortools/constraint_solver/routing_ils_fast_sub_model.inc"
#include "ortools/constraint_solver/routing_ils_fast_bd_model.inc"
#include "ortools/constraint_solver/routing_ils_fast_pdlimit.inc"  // [c21]
#include "ortools/constraint_solver/routing_ils_fast_prec.inc"  // [c21]
#include "ortools/constraint_solver/routing_ils_fast_contra.inc"  // [dot21]
#include "ortools/constraint_solver/routing_ils_fast_uc_cq_links.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_sl_model.inc"  // [d25e]
#include "ortools/constraint_solver/routing_ils_fast_reload_model.inc"  // [d22c]
#include "ortools/constraint_solver/routing_ils_fast_tdt_model.inc"  // [d22a]
#include "ortools/constraint_solver/routing_ils_fast_dep_model.inc"  // [d23d]
#include "ortools/constraint_solver/routing_ils_fast_dims19.inc"  // [dot19]
#include "ortools/constraint_solver/routing_ils_fast_dims.inc"
#include "ortools/constraint_solver/routing_ils_fast_uc_ast.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_node.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_parse.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_rules.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_implied.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_domain.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_twin.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_energy_dim.inc"  // [d23b]
#include "ortools/constraint_solver/routing_ils_fast_tdim_model.inc"  // [d24a]
#include "ortools/constraint_solver/routing_ils_fast_rg_model.inc"  // [d25b]
#include "ortools/constraint_solver/routing_ils_fast_cq_model.inc"  // [d25d]
#include "ortools/constraint_solver/routing_ils_fast_dim_kinds.inc"
#include "ortools/constraint_solver/routing_ils_fast_pdj_model.inc"  // [d25e]
#include "ortools/constraint_solver/routing_ils_fast_disj_model.inc"  // [dot20]
#include "ortools/constraint_solver/routing_ils_fast_arcs.inc"
#include "ortools/constraint_solver/routing_ils_fast_mzip_cap.inc"  // [d24c]
#include "ortools/constraint_solver/routing_ils_fast_pdalt_model.inc"  // [dot20 pdalt]
#include "ortools/constraint_solver/routing_ils_fast_locks.inc"
#include "ortools/constraint_solver/routing_ils_fast_model_checks.inc"
#include "ortools/constraint_solver/routing_ils_fast_wa_model.inc"  // [d24b]
#include "ortools/constraint_solver/routing_ils_fast_mdim_model.inc"  // [d23c]
#include "ortools/constraint_solver/routing_ils_fast_cq_ok.inc"  // [d25d]
#include "ortools/constraint_solver/routing_ils_fast_reload_ok.inc"  // [d22c]
#include "ortools/constraint_solver/routing_ils_fast_res_model.inc"  // [d22b]
#include "ortools/constraint_solver/routing_ils_fast_energy_model.inc"  // [d23b]
#include "ortools/constraint_solver/routing_ils_fast_amort_model.inc"  // [d23b]
#include "ortools/constraint_solver/routing_ils_fast_rtype_data.inc"  // [d23a]
#include "ortools/constraint_solver/routing_ils_fast_rtype_model.inc"  // [d23a]
#include "ortools/constraint_solver/routing_ils_fast_dock_model.inc"  // [d23e]
#include "ortools/constraint_solver/routing_ils_fast_sl_ok.inc"  // [d25e]
#include "ortools/constraint_solver/routing_ils_fast_uc_claim_cq.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_spare.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_uc_model.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_applicable.inc"
#include "ortools/constraint_solver/routing_ils_fast_rx_zone.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_rx_data.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_rx_model.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_rx_build.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_rx_rules.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_disj_data.inc"  // [dot20]
#include "ortools/constraint_solver/routing_ils_fast_pdalt_data.inc"  // [dot20 pdalt]
#include "ortools/constraint_solver/routing_ils_fast_stn_data.inc"  // [c21]
#include "ortools/constraint_solver/routing_ils_fast_reload_data.inc"  // [d22c]
#include "ortools/constraint_solver/routing_ils_fast_res_data.inc"  // [d22b]
#include "ortools/constraint_solver/routing_ils_fast_tdt_data.inc"  // [d22a]
#include "ortools/constraint_solver/routing_ils_fast_dep_data.inc"  // [d23d]
#include "ortools/constraint_solver/routing_ils_fast_mdim_data.inc"  // [d23c]
#include "ortools/constraint_solver/routing_ils_fast_wa_data.inc"  // [d24b]
#include "ortools/constraint_solver/routing_ils_fast_energy_data.inc"  // [d23b]
#include "ortools/constraint_solver/routing_ils_fast_amort_data.inc"  // [d23b]
#include "ortools/constraint_solver/routing_ils_fast_dock_data.inc"  // [d23e]
#include "ortools/constraint_solver/routing_ils_fast_tdim_data.inc"  // [d24a]
#include "ortools/constraint_solver/routing_ils_fast_rg_data.inc"  // [d25b]
#include "ortools/constraint_solver/routing_ils_fast_cq_data.inc"  // [d25d]
#include "ortools/constraint_solver/routing_ils_fast_uc_data.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_fast_data.inc"
#include "ortools/constraint_solver/routing_ils_fast_mzip_fits.inc"  // [d24c]
#include "ortools/constraint_solver/routing_ils_fast_slope.inc"  // [dot19]
#include "ortools/constraint_solver/routing_ils_fast_pdlimit_core.inc"  // [c21]
#include "ortools/constraint_solver/routing_ils_fast_pdlimit_build.inc"  // [c21]
#include "ortools/constraint_solver/routing_ils_fast_mtw.inc"
#include "ortools/constraint_solver/routing_ils_fast_sub.inc"
#include "ortools/constraint_solver/routing_ils_fast_group.inc"
#include "ortools/constraint_solver/routing_ils_fast_wa_build.inc"  // [d24b]
#include "ortools/constraint_solver/routing_ils_fast_mdim_build.inc"  // [d23c]
#include "ortools/constraint_solver/routing_ils_fast_finalize.inc"
#include "ortools/constraint_solver/routing_ils_fast_build19.inc"  // [dot19]
#include "ortools/constraint_solver/routing_ils_fast_disj_build.inc"  // [dot20]
#include "ortools/constraint_solver/routing_ils_fast_pdalt_build.inc"  // [dot20 pdalt]
#include "ortools/constraint_solver/routing_ils_fast_reload_build.inc"  // [d22c]
#include "ortools/constraint_solver/routing_ils_fast_res_build.inc"  // [d22b]
#include "ortools/constraint_solver/routing_ils_fast_tdt_build.inc"  // [d22a]
#include "ortools/constraint_solver/routing_ils_fast_dep_build.inc"  // [d23d]
#include "ortools/constraint_solver/routing_ils_fast_amort_build.inc"  // [d23b]
#include "ortools/constraint_solver/routing_ils_fast_rtype_build.inc"  // [d23a]
#include "ortools/constraint_solver/routing_ils_fast_dock_build.inc"  // [d23e]
#include "ortools/constraint_solver/routing_ils_fast_tdim_build.inc"  // [d24a]
#include "ortools/constraint_solver/routing_ils_fast_rg_build.inc"  // [d25b]
#include "ortools/constraint_solver/routing_ils_fast_sl_build.inc"  // [d25e]
#include "ortools/constraint_solver/routing_ils_fast_cq_caps.inc"  // [d25d]
#include "ortools/constraint_solver/routing_ils_fast_cq_build.inc"  // [d25d]
#include "ortools/constraint_solver/routing_ils_fast_uc_build.inc"  // [d25c]
#include "ortools/constraint_solver/routing_ils_slow_user.inc"  // [d25i]
#include "ortools/constraint_solver/routing_ils_fast_build_brk.inc"  // [merge23]
#include "ortools/constraint_solver/routing_ils_fast_build.inc"
#include "ortools/constraint_solver/routing_ils_fast_search.inc"
#include "ortools/constraint_solver/routing_ils_fast_reload_check.inc"  // [d22c]
#include "ortools/constraint_solver/routing_ils_fast_check_dims.inc"
#include "ortools/constraint_solver/routing_ils_fast_check_brk.inc"
#include "ortools/constraint_solver/routing_ils_fast_check_brk_late.inc"  // [dot18]
#include "ortools/constraint_solver/routing_ils_fast_check19.inc"  // [dot19]
#include "ortools/constraint_solver/routing_ils_fast_check_route.inc"
#include "ortools/constraint_solver/routing_ils_fast_check_bd.inc"  // [dot15]
#include "ortools/constraint_solver/routing_ils_fast_check_model.inc"
#include "ortools/constraint_solver/routing_ils_fast_check_span.inc"
#include "ortools/constraint_solver/routing_ils_fast_pdlimit_check.inc"  // [c21]
#include "ortools/constraint_solver/routing_ils_fast_res_restore.inc"  // [d22b]
#include "ortools/constraint_solver/routing_ils_fast_tdt_check.inc"  // [d22a]
#include "ortools/constraint_solver/routing_ils_fast_dep_check.inc"  // [d23d]
#include "ortools/constraint_solver/routing_ils_fast_amort_check.inc"  // [d23b]
#include "ortools/constraint_solver/routing_ils_fast_tdim_check.inc"  // [d24a]
#include "ortools/constraint_solver/routing_ils_fast_rg_check.inc"  // [d25b]
#include "ortools/constraint_solver/routing_ils_fast_cq_check.inc"  // [d25d]
#include "ortools/constraint_solver/routing_ils_fast_check.inc"
#include "ortools/constraint_solver/routing_ils_fast_rx_eval.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_rx_cost.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_rx_search.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_rx_times.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_sched.inc"  // [d25j]
#include "ortools/constraint_solver/routing_ils_fast_rx_run.inc"  // [d25g]
#include "ortools/constraint_solver/routing_ils_fast_run.inc"
#include "ortools/constraint_solver/routing_ils_fast_progress.inc"
#include "ortools/constraint_solver/routing_ils_fast_auto_first.inc"  // [d25m]
#include "ortools/constraint_solver/routing_ils_fast_auto_memo.inc"  // [d25m]
#include "ortools/constraint_solver/routing_ils_fast_auto.inc"  // [d25a]
#include "ortools/constraint_solver/routing_ils_fast_tc_debug.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_types.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_scan.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_tidy.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_range.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_source.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_orders.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_rules.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_order_rules.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_dims.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_vehicle.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_arrive.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_ranges.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_windows.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_direct.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_common.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_split.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_locs.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_work.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_limits.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_near.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_arc_check.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_arcs.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_places.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_shrink.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_dump.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_times.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_read.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_given.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_check_intervals.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_check.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_out.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_calls.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_monitors.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_big.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_schedule.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_start.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_stop.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_tell.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_search.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_rounds.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_tc_stages.inc"  // [d27d]
#include "ortools/constraint_solver/routing_ils_fast_auto_solve.inc"  // [d25m]

}  // namespace operations_research
