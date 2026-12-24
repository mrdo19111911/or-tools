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

#ifndef ORTOOLS_CONSTRAINT_SOLVER_ROUTING_ILS_H_
#define ORTOOLS_CONSTRAINT_SOLVER_ROUTING_ILS_H_

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <random>
#include <utility>
#include <vector>

#include "absl/time/time.h"
#include "ortools/constraint_solver/constraint_solver.h"
#include "ortools/constraint_solver/routing.h"
#include "ortools/constraint_solver/routing_ils.pb.h"
#include "ortools/constraint_solver/routing_parameters.pb.h"
#include "ortools/util/bitset.h"
#include "ortools/constraint_solver/routing_ils_ruin.h"

namespace operations_research {

// [d25c] The constraints posted to the solver of `model` while a scope is
// alive belong to RoutingModel; all others are user constraints, which the
// fast path must understand or refuse (routing_ils_fast_uc_own.inc).
class FastIlsOwnScope {
 public:
  explicit FastIlsOwnScope(const RoutingModel* model);
  ~FastIlsOwnScope();
  FastIlsOwnScope(const FastIlsOwnScope&) = delete;
  FastIlsOwnScope& operator=(const FastIlsOwnScope&) = delete;

 private:
  const RoutingModel* const model_;
  const int begin_;
};
// Forgets the scopes of a model (~RoutingModel).
void FastIlsOwnForget(const RoutingModel* model);
// The constraint just posted by the model visits nothing (Accept is empty).
void FastIlsOwnSilent(const RoutingModel* model);

// [d25i] The solver holds constraints not posted by RoutingModel.
bool FastIlsHasUserConstraints(const RoutingModel& model);

// Returns a DecisionBuilder implementing a perturbation step of an Iterated
// Local Search approach.
DecisionBuilder* MakePerturbationDecisionBuilder(
    const RoutingSearchParameters& parameters, RoutingModel* model,
    std::mt19937* rnd, const Assignment* assignment,
    std::function<bool()> stop_search,
    LocalSearchFilterManager* filter_manager);

// Neighbor acceptance criterion interface.
class NeighborAcceptanceCriterion {
 public:
  // Representation of the search process state.
  struct SearchState {
    // Search duration.
    absl::Duration duration;
    // Explored solutions.
    int64_t solutions;
  };

  virtual ~NeighborAcceptanceCriterion() = default;
  // Returns whether `candidate` should replace `reference` given the provided
  // search state.
  virtual bool Accept(const SearchState& search_state,
                      const Assignment* candidate,
                      const Assignment* reference) = 0;

  // Called at the end of an ILS iteration.
  virtual void OnIterationEnd([[maybe_unused]] const Assignment* reference) {}

  // Called when a new best solution found is found.
  virtual void OnBestSolutionFound([[maybe_unused]] Assignment* reference) {}
};

// Returns a neighbor acceptance criterion based on the given parameters.
std::unique_ptr<NeighborAcceptanceCriterion> MakeNeighborAcceptanceCriterion(
    const RoutingModel& model, const AcceptanceStrategy& acceptance_strategy,
    const NeighborAcceptanceCriterion::SearchState& final_search_state,
    std::mt19937* rnd);

// Returns initial and final simulated annealing temperatures according to the
// given simulated annealing input parameters.
std::pair<double, double> GetSimulatedAnnealingTemperatures(
    const RoutingModel& model,
    const SimulatedAnnealingAcceptanceStrategy& sa_params, std::mt19937* rnd);

// [patch] Fast-path ILS: array-based SISR ruin & recreate (Christiaens &
// Vanden Berghe, 2020) with simulated annealing, used for simple capacitated
// models. It never touches the CP solver nor the filters.
struct FastIlsResult {
  // Per vehicle, variable indices of the visits (no start/end).
  std::vector<std::vector<int64_t>> routes;
  int64_t cost = 0;
  int64_t iterations = 0;
  // [dot14] Restore checks (RunFastIls `verify`): the routes last accepted
  // (empty if none), and whether a check failed (the search then stopped
  // early: the model has constraints the fast path does not know).
  std::vector<std::vector<int64_t>> verified_routes;
  bool verify_failed = false;
};

// [dot14] Restore check of routes (as FastIlsResult::routes) of model cost
// `cost`: 1 if the CP restore accepts them with that objective, 0 if not,
// -1 if it could not tell (e.g. the search was cancelled).
using FastIlsVerify = std::function<int(
    const std::vector<std::vector<int64_t>>& routes, int64_t cost)>;

// True iff the model is a "simple capacitated" model handled exactly by the
// fast path: arc costs may differ between cost classes (vehicles of a same
// cost class must share depot arc costs), any fixed costs, pickup & delivery
// pairs as below, disjunctions only of a single index with max cardinality 1
// (optional visit with a penalty), allowed vehicles per index (at most 64
// vehicle classes then), any maximum number of active vehicles, only pure
// capacity dimensions (unary non-negative transits, zero slack, no soft
// bounds/span costs/breaks) plus at most one route length dimension (binary
// non-negative transits identical for all vehicles, zero slack, no cost;
// per-vehicle bound on the route total) and one time dimension with windows
// and waiting, no visit types.
// [patch md] Vehicles may have their own start/end nodes (several depots),
// and the length / time transits may depend on the vehicle (e.g.
// AddDimensionWithVehicleTransits): one arc matrix is kept per group of
// vehicles with the same cost (transit) class and the same start/end arcs,
// identical matrices merged; at most 128 groups per kind and 1 GiB of
// matrices. Forced-inactive optional indices (e.g. unused depot nodes) are
// left out with their penalty.
// [patch pd] Pickup & delivery pairs (AddPickupAndDelivery) are accepted when
// each pair has a single pickup and a single delivery, each index is in at
// most one pair, both are mandatory (see [patch pdo]), any policy (see
// [patch lifo]);
// capacity demands may then be negative at deliveries (with pickup + delivery
// demand >= 0, at most one such dimension, start cumul 0): the running load is
// checked at every visit. CONVENTION: the fast path cannot read hand-added CP
// constraints in general, so for a model with pairs it ALWAYS serves both
// visits of a pair on the same route, pickup first (the strictest usual
// semantics, which implies VehicleVar(p) == VehicleVar(d) and
// CumulVar(p) <= CumulVar(d) on time / length / non-negative dimensions).
// [patch pdo] A pair whose pickup and delivery are both optional (single-index
// disjunctions with penalties X, Y >= 0) is served whole or left out whole at
// cost X + Y (never half served, as PickupDeliveryFilter and
// VehicleVar(p) == VehicleVar(d) require); if either index is mandatory, so
// is the pair.
// [patch lifo] Any pickup & delivery policy per vehicle (NO_ORDER, LIFO,
// FIFO, possibly different between vehicles): on a LIFO route the pairs are
// nested like a stack, on a FIFO route delivered in the order of their
// pickups (as PathTransitPrecedenceConstraint and PickupDeliveryFilter
// require); visits outside pairs are free.
// Same-vehicle groups other than {pickup, delivery} of a pair and path
// precedences other than pickup -> delivery on such a dimension are rejected.
// Conservative: returns false when unsure. The model must be closed.
bool FastIlsIsApplicable(const RoutingModel& model);

// Runs the fast-path ILS from `initial_routes` (per vehicle, variable indices
// of visits, as returned by RoutingModel::AssignmentToRoutes). Returns the
// best solution found. [dot13] `poll` (may be empty) is called every few
// hundred iterations with the best cost (model units) and the number of
// iterations; the search stops when it returns false. [dot14] `verify` (may
// be empty) checks the best routes with the CP solver at a few points of the
// search, outside its loop (once the best improved after max(30 ms, 3%) of
// the time, at the latest at 10%; again at 50% if the best changed): the
// search stops at the first rejection (verify_failed).
FastIlsResult RunFastIls(
    const RoutingModel& model,
    const std::vector<std::vector<int64_t>>& initial_routes,
    const RoutingSearchParameters& parameters, uint64_t seed,
    absl::Duration time_limit,
    const std::function<bool(int64_t, int64_t)>& poll,
    const FastIlsVerify& verify = nullptr);

// [dot15] Break starts for `routes` (as FastIlsResult::routes) of the vehicles
// with an interbreak rule (SetBreakDistanceDurationOfVehicle): (interval,
// start) of each performed break of a schedule found by a bounded
// enumeration; vehicles without one found are left out. Used as a first try
// of the restores of the fast path (the CP finalizer, placing break starts
// from their minimum, can take very long on such routes).
std::vector<std::pair<IntervalVar*, int64_t>> FastIlsBreakHints(
    const RoutingModel& model,
    const std::vector<std::vector<int64_t>>& routes);

// [d25g] Models taken by the exact routes path: cumuls and break starts of the
// schedule of `routes` that has the cost of the fast path (empty for the other
// models). Fixed by the restores (routing_ils_fast_rx_times.inc).
struct FastIlsRxFixes {
  std::vector<std::pair<IntVar*, int64_t>> cumuls;
  std::vector<std::pair<IntervalVar*, int64_t>> breaks;
};
FastIlsRxFixes FastIlsRxTimes(const RoutingModel& model,
                              const std::vector<std::vector<int64_t>>& routes);
// [d25j] Dimensions with extra time costs (waiting costs or limits, soft lower
// bounds, overtime...): cumuls of the cheapest schedule of `routes`, fixed by the
// restores (routing_ils_fast_sched.inc). Empty if there is nothing to fix.
std::vector<std::pair<IntVar*, int64_t>> FastIlsScheduleTimes(
    const RoutingModel& model,
    const std::vector<std::vector<int64_t>>& routes);
// The first solution of CP was not a solution for that path: never returned.
bool FastIlsRxFirstRefused(const RoutingModel& model);

// [d22b] Resource variables of `assignment` for `routes` (as
// FastIlsResult::routes): the used routes of the vehicles that need a
// resource get distinct fitting resources of group 0 (matching), the other
// vehicles -1. False (nothing set) if there is no such assignment. Used by
// the restores of the fast path (the ILS does not set these variables).
bool FastIlsSetResourceVars(const RoutingModel& model,
                            const std::vector<std::vector<int64_t>>& routes,
                            Assignment* assignment);

// [dot13] Progress of the fast path of `model` (kept outside RoutingModel):
// `callback(cost, iterations, seconds)` is called when the fast path has a
// better solution (at most every 200 ms, and once at the end if the last best
// was not reported; seconds since the fast path started); returning false
// stops the search (the best routes are then restored as usual). The fast
// path also stops on model->CancelSearch() and when its iterations (one
// solution each) reach the remaining solution_limit, [dot14] or when a search
// limit added by AddSearchMonitor is reached (SearchLimit::Check, polled with
// the callback; such limits are left out of the final restore).
// AddAtSolutionCallback callbacks only see the final restored solution. An
// empty callback removes
// it (done by ~RoutingModel).
using FastIlsProgressCallback =
    std::function<bool(int64_t cost, int64_t iterations, double seconds)>;
void SetIlsFastProgressCallback(const RoutingModel* model,
                                FastIlsProgressCallback callback);
FastIlsProgressCallback GetIlsFastProgressCallback(const RoutingModel* model);

// [d25a] Strict mode and reasons (routing_ils_fast_strict.inc), see
// RoutingModel::SetIlsFastPathStrict and ils_fast_path_reason.
enum class FastIlsFailure {
  kNone,
  kRefused,          // the model
  kCheckFailed,      // restore checks
  kNoFirstSolution,  // none found by the CP
  kFirstRefused,     // not usable by the fast path (another one may be)
};
// FastIlsIsApplicable, recording the reason of a refusal.
bool FastIlsGate(const RoutingModel& model);
// Strict mode on for `model` (member or environment, fast path enabled).
bool FastIlsStrict(const RoutingModel& model);
// The ILS must return null instead of running its CP-based loop: strict mode,
// or called by SolveWithIlsFastPath (which then runs the original search).
bool FastIlsNoFallback(const RoutingModel& model);
// [d25m] routing_ils_fast_auto_plain.inc
bool FastIlsPlainOk(RoutingModel* model, const Assignment** solution,
                    const RoutingSearchParameters& parameters);
// [d25m] While it lives, slow transit callbacks of a closed model are read once
// per arc (routing_ils_fast_auto_memo.inc). Nothing if there is one already.
class FastIlsArcMemo {
 public:
  explicit FastIlsArcMemo(RoutingModel* model);
  ~FastIlsArcMemo();
  // Estimated time to read the arcs of the slow callbacks not read yet.
  absl::Duration ReadTime() const;
  // FastIlsGate; false (with a reason) if it still reads slow callbacks at
  // `deadline`. Strict mode: reads to the end.
  bool Gate(const RoutingModel& model, absl::Time deadline) const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};
// [d25m] Time for the first solution, at most `limit`.
absl::Duration FastIlsFirstTime(const RoutingModel& model, absl::Duration limit);
void FastIlsSetReason(const RoutingModel& model, FastIlsFailure failure,
                      const std::string& reason);
void FastIlsForget(const RoutingModel* model);  // by ~RoutingModel
// The model has time-dependent transits: ignored by the CP model, so the first
// solution may be both cheaper than the fast path's and infeasible.
bool FastIlsTimeDependent(const RoutingModel& model);

}  // namespace operations_research

#endif  // ORTOOLS_CONSTRAINT_SOLVER_ROUTING_ILS_H_
