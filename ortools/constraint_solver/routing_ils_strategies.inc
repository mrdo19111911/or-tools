// Fragment of routing_ils.cc (textual include): recreate parameters, ruin
// factories and composition strategies, recreate procedure.
namespace {

// Returns global cheapest insertion parameters based on the given recreate
// strategy if available. Returns default parameters otherwise.
GlobalCheapestInsertionParameters
GetGlobalCheapestInsertionParametersForRecreateStrategy(
    const RecreateStrategy& recreate_strategy,
    const GlobalCheapestInsertionParameters& default_parameters) {
  return recreate_strategy.has_parameters() &&
                 recreate_strategy.parameters().has_global_cheapest_insertion()
             ? recreate_strategy.parameters().global_cheapest_insertion()
             : default_parameters;
}

// Returns local cheapest insertion parameters based on the given recreate
// strategy if available. Returns default parameters otherwise.
LocalCheapestInsertionParameters
GetLocalCheapestInsertionParametersForRecreateStrategy(
    const RecreateStrategy& recreate_strategy,
    const LocalCheapestInsertionParameters& default_parameters) {
  return recreate_strategy.has_parameters() &&
                 recreate_strategy.parameters().has_local_cheapest_insertion()
             ? recreate_strategy.parameters().local_cheapest_insertion()
             : default_parameters;
}

SavingsParameters GetSavingsParametersForRecreateStrategy(
    const RecreateStrategy& recreate_strategy,
    const SavingsParameters& default_parameters) {
  return recreate_strategy.has_parameters() &&
                 recreate_strategy.parameters().has_savings()
             ? recreate_strategy.parameters().savings()
             : default_parameters;
}

// Returns a ruin procedure based on the given ruin strategy.
std::unique_ptr<RuinProcedure> MakeRuinProcedure(
    RoutingModel* model, std::mt19937* rnd, RuinStrategy ruin,
    int num_neighbors_for_route_selection) {
  switch (ruin.strategy_case()) {
    case RuinStrategy::kSpatiallyCloseRoutes:
      return std::make_unique<CloseRoutesRemovalRuinProcedure>(
          model, rnd, ruin.spatially_close_routes().num_ruined_routes(),
          num_neighbors_for_route_selection);
      break;
    case RuinStrategy::kRandomWalk:
      return std::make_unique<RandomWalkRemovalRuinProcedure>(
          model, rnd, ruin.random_walk().num_removed_visits(),
          num_neighbors_for_route_selection);
    case RuinStrategy::kSisr:
      return std::make_unique<SISRRuinProcedure>(
          model, rnd, ruin.sisr().max_removed_sequence_size(),
          ruin.sisr().avg_num_removed_visits(), ruin.sisr().bypass_factor(),
          num_neighbors_for_route_selection);
    default:
      LOG(DFATAL) << "Unsupported ruin procedure.";
      return nullptr;
  }
}

// Returns the ruin procedures associated with the given ruin strategies.
std::vector<std::unique_ptr<RuinProcedure>> MakeRuinProcedures(
    RoutingModel* model, std::mt19937* rnd,
    const google::protobuf::RepeatedPtrField<
        ::operations_research::RuinStrategy>& ruin_strategies,
    int num_neighbors_for_route_selection) {
  std::vector<std::unique_ptr<RuinProcedure>> ruin_procedures;
  for (const RuinStrategy& ruin : ruin_strategies) {
    ruin_procedures.push_back(
        MakeRuinProcedure(model, rnd, ruin, num_neighbors_for_route_selection));
  }
  return ruin_procedures;
}

class SequentialCompositionStrategy
    : public CompositeRuinProcedure::CompositionStrategy {
 public:
  explicit SequentialCompositionStrategy(
      std::vector<RuinProcedure*> ruin_procedures)
      : CompositeRuinProcedure::CompositionStrategy(
            std::move(ruin_procedures)) {}
  const std::vector<RuinProcedure*>& Select() override { return ruins_; }
};

class SequentialRandomizedCompositionStrategy
    : public CompositeRuinProcedure::CompositionStrategy {
 public:
  SequentialRandomizedCompositionStrategy(
      std::vector<RuinProcedure*> ruin_procedures, std::mt19937* rnd)
      : CompositeRuinProcedure::CompositionStrategy(std::move(ruin_procedures)),
        rnd_(*rnd) {}
  const std::vector<RuinProcedure*>& Select() override {
    std::shuffle(ruins_.begin(), ruins_.end(), rnd_);
    return ruins_;
  }

 private:
  std::mt19937& rnd_;
};

class SingleRandomCompositionStrategy
    : public CompositeRuinProcedure::CompositionStrategy {
 public:
  SingleRandomCompositionStrategy(std::vector<RuinProcedure*> ruin_procedures,
                                  std::mt19937* rnd)
      : CompositeRuinProcedure::CompositionStrategy(std::move(ruin_procedures)),
        rnd_(*rnd) {
    single_ruin_.resize(1);
  }
  const std::vector<RuinProcedure*>& Select() override {
    single_ruin_[0] = ruins_[rnd_() % ruins_.size()];
    return single_ruin_;
  }

 private:
  std::mt19937& rnd_;

  // Stores the single ruin that will be returned.
  std::vector<RuinProcedure*> single_ruin_;
};

// Returns a composition strategy based on the input parameters.
std::unique_ptr<CompositeRuinProcedure::CompositionStrategy>
MakeRuinCompositionStrategy(
    absl::Span<const std::unique_ptr<RuinProcedure>> ruins,
    RuinCompositionStrategy::Value composition_strategy, std::mt19937* rnd) {
  std::vector<RuinProcedure*> ruin_ptrs;
  ruin_ptrs.reserve(ruins.size());
  for (const auto& ruin : ruins) {
    ruin_ptrs.push_back(ruin.get());
  }

  switch (composition_strategy) {
    case RuinCompositionStrategy::RUN_ALL_SEQUENTIALLY:
      return std::make_unique<SequentialCompositionStrategy>(
          std::move(ruin_ptrs));
    case RuinCompositionStrategy::RUN_ALL_RANDOMLY:
      return std::make_unique<SequentialRandomizedCompositionStrategy>(
          std::move(ruin_ptrs), rnd);
    case RuinCompositionStrategy::RUN_ONE_RANDOMLY:
      return std::make_unique<SingleRandomCompositionStrategy>(
          std::move(ruin_ptrs), rnd);
    default:
      LOG(DFATAL) << "Unsupported composition strategy.";
      return nullptr;
  }
}

// Returns a ruin procedure based on the given ruin and recreate parameters.
std::unique_ptr<RuinProcedure> MakeRuinProcedure(
    const RuinRecreateParameters& parameters, RoutingModel* model,
    std::mt19937* rnd) {
  const int num_non_start_end_nodes = model->Size() - model->vehicles();
  const uint32_t preferred_num_neighbors =
      parameters.route_selection_neighbors_ratio() * num_non_start_end_nodes;

  // TODO(user): rename parameters.route_selection_max_neighbors to something
  // more general that can be used by multiple ruin procedures.
  const uint32_t num_neighbors_for_route_selection =
      std::min(parameters.route_selection_max_neighbors(),
               std::max(parameters.route_selection_min_neighbors(),
                        preferred_num_neighbors));

  if (parameters.ruin_strategies().size() == 1) {
    return MakeRuinProcedure(model, rnd, *parameters.ruin_strategies().begin(),
                             num_neighbors_for_route_selection);
  }

  // [d25a] Parameters without ruin strategy (the default ones; refused by the
  // validation unless use_iterated_local_search is false): SISR, not a crash.
  if (parameters.ruin_strategies().empty()) {
    LOG(WARNING) << "ILS without ruin strategy (use_iterated_local_search not "
                    "set?): using SISR.";
    RuinStrategy ruin;
    ruin.mutable_sisr()->set_max_removed_sequence_size(10);
    ruin.mutable_sisr()->set_avg_num_removed_visits(10);
    ruin.mutable_sisr()->set_bypass_factor(0.01);
    return MakeRuinProcedure(model, rnd, ruin,
                             num_neighbors_for_route_selection);
  }

  return std::make_unique<CompositeRuinProcedure>(
      model,
      MakeRuinProcedures(model, rnd, parameters.ruin_strategies(),
                         num_neighbors_for_route_selection),
      // [d25a] UNSET (parameters not validated): sequentially, not a crash.
      parameters.ruin_composition_strategy() == RuinCompositionStrategy::UNSET
          ? RuinCompositionStrategy::RUN_ALL_SEQUENTIALLY
          : parameters.ruin_composition_strategy(),
      rnd);
}

// Returns a recreate procedure based on the given parameters.
std::unique_ptr<RoutingFilteredHeuristic> MakeRecreateProcedure(
    const RoutingSearchParameters& parameters, RoutingModel* model,
    std::function<bool()> stop_search,
    LocalSearchFilterManager* filter_manager) {
  const RecreateStrategy& recreate_strategy =
      parameters.iterated_local_search_parameters()
          .ruin_recreate_parameters()
          .recreate_strategy();
  switch (recreate_strategy.heuristic()) {
    case FirstSolutionStrategy::LOCAL_CHEAPEST_INSERTION:
      return std::make_unique<LocalCheapestInsertionFilteredHeuristic>(
          model, std::move(stop_search),
          absl::bind_front(&RoutingModel::GetArcCostForVehicle, model),
          GetLocalCheapestInsertionParametersForRecreateStrategy(
              recreate_strategy,
              parameters.local_cheapest_insertion_parameters()),
          filter_manager, model->GetBinCapacities());
    case FirstSolutionStrategy::LOCAL_CHEAPEST_COST_INSERTION:
      return std::make_unique<LocalCheapestInsertionFilteredHeuristic>(
          model, std::move(stop_search),
          /*evaluator=*/nullptr,
          GetLocalCheapestInsertionParametersForRecreateStrategy(
              recreate_strategy,
              parameters.local_cheapest_cost_insertion_parameters()),
          filter_manager, model->GetBinCapacities());
    case FirstSolutionStrategy::SEQUENTIAL_CHEAPEST_INSERTION:
      return std::make_unique<GlobalCheapestInsertionFilteredHeuristic>(
          model, std::move(stop_search),
          absl::bind_front(&RoutingModel::GetArcCostForVehicle, model),
          [model](int64_t i) { return model->UnperformedPenaltyOrValue(0, i); },
          filter_manager,
          GetGlobalCheapestInsertionParametersForRecreateStrategy(
              recreate_strategy,
              parameters.global_cheapest_insertion_first_solution_parameters()),
          /*is_sequential=*/true);
    case FirstSolutionStrategy::PARALLEL_CHEAPEST_INSERTION:
      return std::make_unique<GlobalCheapestInsertionFilteredHeuristic>(
          model, std::move(stop_search),
          absl::bind_front(&RoutingModel::GetArcCostForVehicle, model),
          [model](int64_t i) { return model->UnperformedPenaltyOrValue(0, i); },
          filter_manager,
          GetGlobalCheapestInsertionParametersForRecreateStrategy(
              recreate_strategy,
              parameters.global_cheapest_insertion_first_solution_parameters()),
          /*is_sequential=*/false);
    case FirstSolutionStrategy::SAVINGS:
      return std::make_unique<SequentialSavingsFilteredHeuristic>(
          model, std::move(stop_search),
          GetSavingsParametersForRecreateStrategy(
              recreate_strategy, parameters.savings_parameters()),
          filter_manager);
    case FirstSolutionStrategy::PARALLEL_SAVINGS:
      return std::make_unique<ParallelSavingsFilteredHeuristic>(
          model, std::move(stop_search),
          GetSavingsParametersForRecreateStrategy(
              recreate_strategy, parameters.savings_parameters()),
          filter_manager);
    default:
      LOG(DFATAL) << "Unsupported recreate procedure.";
      return nullptr;
  }

  return nullptr;
}

}  // namespace
