// Fragment of routing_ils.cc (textual include): composite, close routes and
// random walk ruin procedures.
CompositeRuinProcedure::CompositionStrategy::CompositionStrategy(
    std::vector<RuinProcedure*> ruin_procedures)
    : ruins_(std::move(ruin_procedures)) {}

CompositeRuinProcedure::CompositeRuinProcedure(
    RoutingModel* model,
    std::vector<std::unique_ptr<RuinProcedure>> ruin_procedures,
    RuinCompositionStrategy::Value composition_strategy, std::mt19937* rnd)
    : model_(*model),
      ruin_procedures_(std::move(ruin_procedures)),
      composition_strategy_(MakeRuinCompositionStrategy(
          ruin_procedures_, composition_strategy, rnd)),
      ruined_assignment_(model_.solver()->MakeAssignment()),
      next_assignment_(model_.solver()->MakeAssignment()) {}

std::function<int64_t(int64_t)> CompositeRuinProcedure::Ruin(
    const Assignment* assignment) {
  const std::vector<RuinProcedure*>& ruins = composition_strategy_->Select();

  auto next_accessors = ruins[0]->Ruin(assignment);
  for (int i = 1; i < ruins.size(); ++i) {
    const Assignment* next_assignment =
        BuildAssignmentFromNextAccessor(next_accessors);
    ruined_assignment_->Copy(next_assignment);
    next_accessors = ruins[i]->Ruin(ruined_assignment_);
  }

  return next_accessors;
}

const Assignment* CompositeRuinProcedure::BuildAssignmentFromNextAccessor(
    const std::function<int64_t(int64_t)>& next_accessors) {
  next_assignment_->Clear();

  // Setup next variables for nodes and vehicle variables for unperformed nodes.
  for (int node = 0; node < model_.Size(); node++) {
    const int64_t next = next_accessors(node);
    next_assignment_->Add(model_.NextVar(node))->SetValue(next);
    if (next == node) {
      // Node is unperformed, we set its vehicle var accordingly.
      next_assignment_->Add(model_.VehicleVar(node))->SetValue(-1);
    }
  }

  // Setup vehicle variables for performed nodes.
  for (int vehicle = 0; vehicle < model_.vehicles(); ++vehicle) {
    int64_t node = model_.Start(vehicle);
    while (!model_.IsEnd(node)) {
      next_assignment_->Add(model_.VehicleVar(node))->SetValue(vehicle);
      node = next_accessors(node);
    }
    // Also set the vehicle var for the vehicle end.
    next_assignment_->Add(model_.VehicleVar(node))->SetValue(vehicle);
  }

  return next_assignment_;
}

CloseRoutesRemovalRuinProcedure::CloseRoutesRemovalRuinProcedure(
    RoutingModel* model, std::mt19937* rnd, size_t num_routes,
    int num_neighbors_for_route_selection)
    : model_(*model),
      neighbors_manager_(model->GetOrCreateNodeNeighborsByCostClass(
          {num_neighbors_for_route_selection,
           /*add_vehicle_starts_to_neighbors=*/false,
           /*add_vehicle_ends_to_neighbors=*/false,
           /*only_sort_neighbors_for_partial_neighborhoods=*/false})),
      num_routes_(num_routes),
      rnd_(*rnd),
      node_dist_(0, model->Size() - model->vehicles()),
      removed_routes_(model->vehicles()) {}

std::function<int64_t(int64_t)> CloseRoutesRemovalRuinProcedure::Ruin(
    const Assignment* assignment) {
  if (num_routes_ == 0) {
    return [this, assignment](int64_t node) {
      return assignment->Value(model_.NextVar(node));
    };
  }

  const int64_t seed_node =
      PickRandomPerformedVisit(model_, *assignment, rnd_, node_dist_);
  if (seed_node == -1) {
    return [this, assignment](int64_t node) {
      return assignment->Value(model_.NextVar(node));
    };
  }

  removed_routes_.ResetAllToFalse();

  const int seed_route = assignment->Value(model_.VehicleVar(seed_node));
  DCHECK_GE(seed_route, 0);

  removed_routes_.Set(seed_route);

  const RoutingCostClassIndex cost_class_index =
      model_.GetCostClassIndexOfVehicle(seed_route);

  const std::vector<int>& neighbors =
      neighbors_manager_->GetOutgoingNeighborsOfNodeForCostClass(
          cost_class_index.value(), seed_node);

  for (int neighbor : neighbors) {
    if (removed_routes_.NumberOfSetCallsWithDifferentArguments() ==
        num_routes_) {
      break;
    }
    const int64_t route = assignment->Value(model_.VehicleVar(neighbor));
    if (route < 0 || removed_routes_[route]) {
      continue;
    }
    removed_routes_.Set(route);
  }

  return [this, assignment](int64_t node) {
    // Shortcut removed routes to remove associated nodes.
    if (model_.IsStart(node)) {
      const int route = assignment->Value(model_.VehicleVar(node));
      if (removed_routes_[route]) {
        return model_.End(route);
      }
    }
    return assignment->Value(model_.NextVar(node));
  };
}

RandomWalkRemovalRuinProcedure::RandomWalkRemovalRuinProcedure(
    RoutingModel* model, std::mt19937* rnd, int walk_length,
    int num_neighbors_for_route_selection)
    : model_(*model),
      routing_solution_(*model),
      neighbors_manager_(model->GetOrCreateNodeNeighborsByCostClass(
          {num_neighbors_for_route_selection,
           /*add_vehicle_starts_to_neighbors=*/false,
           /*add_vehicle_ends_to_neighbors=*/false,
           /*only_sort_neighbors_for_partial_neighborhoods=*/false})),
      rnd_(*rnd),
      walk_length_(walk_length),
      node_dist_(0, model->Size() - model->vehicles()) {}

std::function<int64_t(int64_t)> RandomWalkRemovalRuinProcedure::Ruin(
    const Assignment* assignment) {
  if (walk_length_ == 0) {
    return [this, assignment](int64_t node) {
      return assignment->Value(model_.NextVar(node));
    };
  }

  int64_t curr_node =
      PickRandomPerformedVisit(model_, *assignment, rnd_, node_dist_);
  if (curr_node == -1) {
    return [this, assignment](int64_t node) {
      return assignment->Value(model_.NextVar(node));
    };
  }

  routing_solution_.Reset(assignment);

  int walk_length = walk_length_;

  while (walk_length-- > 0) {
    // Remove the active siblings node of curr before selecting next, so that
    // we do not accidentally end up with next being one of these sibling
    // nodes.
    routing_solution_.RemovePerformedPickupDeliverySibling(curr_node);

    const int64_t next_node = GetNextNodeToRemove(assignment, curr_node);

    routing_solution_.RemoveNode(curr_node);

    if (next_node == -1) {
      // We were not able to find a vertex where to move next.
      // We thus prematurely abort the ruin.
      break;
    }

    curr_node = next_node;
  }

  return
      [this](int64_t node) { return routing_solution_.GetNextNodeIndex(node); };
}

int64_t RandomWalkRemovalRuinProcedure::GetNextNodeToRemove(
    const Assignment* assignment, int node) {
  const int curr_vehicle = assignment->Value(model_.VehicleVar(node));
  routing_solution_.InitializeRouteInfoIfNeeded(curr_vehicle);

  if (boolean_dist_(rnd_)) {
    const int64_t next_node =
        routing_solution_.GetRandomAdjacentVisit(node, rnd_, boolean_dist_);
    if (next_node != -1) {
      return next_node;
    }
  }

  // Pick the next node by jumping to a neighboring (non empty) route,
  // otherwise.
  const RoutingCostClassIndex cost_class_index =
      model_.GetCostClassIndexOfVehicle(curr_vehicle);

  const std::vector<int>& neighbors =
      neighbors_manager_->GetOutgoingNeighborsOfNodeForCostClass(
          cost_class_index.value(), node);

  int64_t same_route_closest_neighbor = -1;

  for (int neighbor : neighbors) {
    const int neighbor_vehicle = assignment->Value(model_.VehicleVar(neighbor));

    if (!routing_solution_.CanBeRemoved(neighbor)) {
      continue;
    }

    if (neighbor_vehicle == curr_vehicle) {
      if (same_route_closest_neighbor == -1) {
        same_route_closest_neighbor = neighbor;
      }
      continue;
    }

    return neighbor;
  }

  // If we are not able to find a node in another route, we are ok
  // with taking a node from the current one.
  // Note that it can be -1 if no removable neighbor was found for the input
  // node.
  return same_route_closest_neighbor;
}
