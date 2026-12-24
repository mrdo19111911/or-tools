// Fragment of routing_ils.cc (textual include): [d25a] SolveWithParameters and
// the like on the fast path (RoutingModel::SolveWithIlsFastPath, called by
// SolveFromAssignmentsWithParameters when SetIlsFastPath(true)): fills in the
// ILS parameters, runs the ILS, and otherwise the original search (with the
// time left) or, in strict mode, returns no solution.
namespace {

// Settings tuned on the benchmarks. The temperatures follow the costs of the
// model: fixed ones lose 3 to 8% when the costs are 100 times smaller.
IteratedLocalSearchParameters FastIlsDefaultIls(const RoutingModel& model) {
  IteratedLocalSearchParameters ils =
      DefaultRoutingSearchParameters().iterated_local_search_parameters();
  ils.set_perturbation_strategy(PerturbationStrategy::RUIN_AND_RECREATE);
  RuinRecreateParameters* const rr = ils.mutable_ruin_recreate_parameters();
  rr->clear_ruin_strategies();
  SISRRuinStrategy* const sisr = rr->add_ruin_strategies()->mutable_sisr();
  sisr->set_max_removed_sequence_size(10);
  sisr->set_avg_num_removed_visits(10);
  sisr->set_bypass_factor(0.01);
  rr->set_ruin_composition_strategy(RuinCompositionStrategy::RUN_ONE_RANDOMLY);
  ils.set_improve_perturbed_solution(false);
  SimulatedAnnealingAcceptanceStrategy* const sa =
      ils.mutable_reference_solution_acceptance_strategy()
          ->mutable_simulated_annealing();
  sa->set_cooling_schedule_strategy(CoolingScheduleStrategy::EXPONENTIAL);
  sa->set_automatic_temperatures(true);
  std::mt19937 rnd(0);
  const auto [t0, tf] = GetSimulatedAnnealingTemperatures(model, *sa, &rnd);
  // Fixed if there are no arc costs to speak of, or with resource groups: the
  // first routes may lack resources, and a low temperature may not repair that
  // (Q20_res_start_ne_end: 4 failures of 36 runs, 0 with the fixed ones).
  const bool scaled = t0 >= 1 && model.GetResourceGroups().empty();
  sa->set_initial_temperature(scaled ? t0 : 300000);
  sa->set_final_temperature(scaled ? tf : 3000);
  // [d25m] Otherwise measured by the search (routing_ils_fast_auto_probe.inc).
  sa->set_automatic_temperatures(model.GetResourceGroups().empty());
  return ils;
}

google::protobuf::Duration FastIlsTimeProto(absl::Duration time) {
  return util_time::EncodeGoogleApiProto(time).value();
}

// Time limit of the fast path: the annealing has no other end.
absl::Duration FastIlsAutoTime(const RoutingModel& model,
                               const RoutingSearchParameters& user) {
  return user.has_time_limit()
             ? util_time::DecodeGoogleApiProto(user.time_limit()).value()
             : absl::Seconds(std::clamp(0.05 * model.Size(), 2.0, 30.0));
}

// `user` with what the fast path needs; whatever the user set is kept, except
// the metaheuristic (the CP local search does not run).
RoutingSearchParameters FastIlsAutoParameters(  // [d25m] FastIlsAutoTime
    const RoutingModel& model, const RoutingSearchParameters& user) {
  RoutingSearchParameters p = user;
  p.set_use_iterated_local_search(true);
  const IteratedLocalSearchParameters ils = FastIlsDefaultIls(model);
  if (!p.has_iterated_local_search_parameters() ||
      google::protobuf::util::MessageDifferencer::Equivalent(
          p.iterated_local_search_parameters(),
          DefaultRoutingSearchParameters()
              .iterated_local_search_parameters())) {
    *p.mutable_iterated_local_search_parameters() = ils;
  } else {
    RuinRecreateParameters* const rr =
        p.mutable_iterated_local_search_parameters()
            ->mutable_ruin_recreate_parameters();
    if (rr->ruin_strategies().empty()) {
      *rr->mutable_ruin_strategies() =
          ils.ruin_recreate_parameters().ruin_strategies();
    }
  }
  const auto first = p.first_solution_strategy();
  if ((first == FirstSolutionStrategy::UNSET ||
       first == FirstSolutionStrategy::AUTOMATIC) &&
      model.GetPickupAndDeliveryPairs().empty()) {
    p.set_first_solution_strategy(FirstSolutionStrategy::PARALLEL_SAVINGS);
  }
  p.set_local_search_metaheuristic(LocalSearchMetaheuristic::GREEDY_DESCENT);
  *p.mutable_time_limit() = FastIlsTimeProto(FastIlsAutoTime(model, user));
  // ILS parameters invalid but unused by the original search: replaced.
  if (!FindErrorInRoutingSearchParameters(p).empty()) {
    *p.mutable_iterated_local_search_parameters() = ils;
  }
  return p;
}

// Time left of `p` after `elapsed` (false if none).
bool FastIlsSpendTime(absl::Duration elapsed, RoutingSearchParameters* p) {
  if (!p->has_time_limit()) return true;
  const absl::Duration left =
      util_time::DecodeGoogleApiProto(p->time_limit()).value() - elapsed;
  *p->mutable_time_limit() =
      util_time::EncodeGoogleApiProto(std::max(left, absl::ZeroDuration()))
          .value();
  return left > absl::ZeroDuration();
}

}  // namespace

bool FastIlsTimeDependent(const RoutingModel& model) {
  for (const RoutingDimension* const dim : model.GetDimensions()) {
    for (int v = 0; v < model.vehicles(); ++v) {
      if (FastIlsTdtCb(model, dim, v) != nullptr) return true;
    }
  }
  return false;
}
