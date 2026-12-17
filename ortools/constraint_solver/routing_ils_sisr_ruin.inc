// Fragment of routing_ils.cc (textual include): SISR ruin procedure.
SISRRuinProcedure::SISRRuinProcedure(RoutingModel* model, std::mt19937* rnd,
                                     int max_removed_sequence_size,
                                     int avg_num_removed_visits,
                                     double bypass_factor, int num_neighbors)
    : model_(*model),
      rnd_(*rnd),
      max_removed_sequence_size_(max_removed_sequence_size),
      avg_num_removed_visits_(avg_num_removed_visits),
      bypass_factor_(bypass_factor),
      neighbors_manager_(model->GetOrCreateNodeNeighborsByCostClass(
          {num_neighbors,
           /*add_vehicle_starts_to_neighbors=*/false,
           /*add_vehicle_ends_to_neighbors=*/false,
           /*only_sort_neighbors_for_partial_neighborhoods=*/false})),
      node_dist_(0, model->Size() - model->vehicles()),
      probability_dist_(0.0, 1.0),
      ruined_routes_(model->vehicles()),
      routing_solution_(*model) {}

std::function<int64_t(int64_t)> SISRRuinProcedure::Ruin(
    const Assignment* assignment) {
  const int64_t seed_node =
      PickRandomPerformedVisit(model_, *assignment, rnd_, node_dist_);
  if (seed_node == -1) {
    return [this, assignment](int64_t node) {
      return assignment->Value(model_.NextVar(node));
    };
  }

  routing_solution_.Reset(assignment);
  ruined_routes_.ResetAllToFalse();

  const double max_sequence_size =
      std::min<double>(max_removed_sequence_size_,
                       ComputeAverageNonEmptyRouteSize(model_, *assignment));

  const double max_num_removed_sequences =
      (4 * avg_num_removed_visits_) / (1 + max_sequence_size) - 1;
  DCHECK_GE(max_num_removed_sequences, 1);

  const int num_sequences_to_remove =
      std::floor(std::uniform_real_distribution<double>(
          1.0, max_num_removed_sequences + 1)(rnd_));

  // We start by disrupting the route where the seed visit is served.
  const int seed_route = RuinRoute(*assignment, seed_node, max_sequence_size);
  DCHECK_NE(seed_route, -1);

  const RoutingCostClassIndex cost_class_index =
      model_.GetCostClassIndexOfVehicle(seed_route);

  for (const int neighbor :
       neighbors_manager_->GetOutgoingNeighborsOfNodeForCostClass(
           cost_class_index.value(), seed_node)) {
    if (ruined_routes_.NumberOfSetCallsWithDifferentArguments() ==
        num_sequences_to_remove) {
      break;
    }

    if (!routing_solution_.CanBeRemoved(neighbor)) {
      continue;
    }

    RuinRoute(*assignment, neighbor, max_sequence_size);
  }

  return
      [this](int64_t node) { return routing_solution_.GetNextNodeIndex(node); };
}

int SISRRuinProcedure::RuinRoute(const Assignment& assignment,
                                 int64_t seed_visit,
                                 double global_max_sequence_size) {
  const int route = assignment.Value(model_.VehicleVar(seed_visit));
  DCHECK_GE(route, 0);
  if (ruined_routes_[route]) return -1;

  routing_solution_.InitializeRouteInfoIfNeeded(route);
  ruined_routes_.Set(route);

  const double max_sequence_size = std::min<double>(
      routing_solution_.GetRouteSize(route), global_max_sequence_size);

  int sequence_size = std::floor(
      std::uniform_real_distribution<double>(1.0, max_sequence_size + 1)(rnd_));

  if (sequence_size == 1 || sequence_size == max_sequence_size ||
      boolean_dist_(rnd_)) {
    RuinRouteWithSequenceProcedure(seed_visit, sequence_size);
  } else {
    RuinRouteWithSplitSequenceProcedure(route, seed_visit, sequence_size);
  }

  return route;
}

void SISRRuinProcedure::RuinRouteWithSequenceProcedure(int64_t seed_visit,
                                                       int sequence_size) {
  const std::vector<int64_t> sequence =
      routing_solution_.GetRandomSequenceOfVisits(seed_visit, rnd_,
                                                  boolean_dist_, sequence_size);

  // Remove the selected visits.
  for (const int64_t visit : sequence) {
    routing_solution_.RemoveNode(visit);
  }

  // Remove any still performed pickup or delivery siblings.
  for (const int64_t visit : sequence) {
    routing_solution_.RemovePerformedPickupDeliverySibling(visit);
  }
}

void SISRRuinProcedure::RuinRouteWithSplitSequenceProcedure(int64_t route,
                                                            int64_t seed_visit,
                                                            int sequence_size) {
  const int max_num_bypassed_visits =
      routing_solution_.GetRouteSize(route) - sequence_size;
  int num_bypassed_visits = 1;
  while (num_bypassed_visits < max_num_bypassed_visits &&
         probability_dist_(rnd_) >= bypass_factor_ * probability_dist_(rnd_)) {
    ++num_bypassed_visits;
  }

  const std::vector<int64_t> sequence =
      routing_solution_.GetRandomSequenceOfVisits(
          seed_visit, rnd_, boolean_dist_, sequence_size + num_bypassed_visits);

  const int start_bypassed_visits = rnd_() % (sequence_size + 1);
  const int end_bypassed_visits = start_bypassed_visits + num_bypassed_visits;

  // Remove the selected visits.
  for (int i = 0; i < start_bypassed_visits; ++i) {
    routing_solution_.RemoveNode(sequence[i]);
  }
  for (int i = end_bypassed_visits; i < sequence.size(); ++i) {
    routing_solution_.RemoveNode(sequence[i]);
  }

  // Remove any still performed pickup or delivery siblings.
  for (int i = 0; i < start_bypassed_visits; ++i) {
    routing_solution_.RemovePerformedPickupDeliverySibling(sequence[i]);
  }
  for (int i = end_bypassed_visits; i < sequence.size(); ++i) {
    routing_solution_.RemovePerformedPickupDeliverySibling(sequence[i]);
  }
}
