// Fragment of routing_ils.cc (textual include): acceptance criteria and
// helpers.
namespace {

// Simulated annealing acceptance criterion in which the reference assignment is
// replaced with a probability given by the quality of the candidate solution,
// the current search state and the chosen cooling schedule.
class SimulatedAnnealingAcceptanceCriterion
    : public NeighborAcceptanceCriterion {
 public:
  explicit SimulatedAnnealingAcceptanceCriterion(
      std::unique_ptr<CoolingSchedule> cooling_schedule, std::mt19937* rnd)
      : cooling_schedule_(std::move(cooling_schedule)),
        rnd_(*rnd),
        probability_distribution_(0.0, 1.0) {}

  bool Accept(const SearchState& search_state, const Assignment* candidate,
              const Assignment* reference) override {
    double temperature = cooling_schedule_->GetTemperature(search_state);
    return candidate->ObjectiveValue() +
               temperature * std::log(probability_distribution_(rnd_)) <
           reference->ObjectiveValue();
  }

 private:
  std::unique_ptr<CoolingSchedule> cooling_schedule_;
  std::mt19937 rnd_;
  std::uniform_real_distribution<double> probability_distribution_;
};

// Acceptance criterion in which a candidate assignment is accepted when it has
// all nodes performed.
class AllNodesPerformedAcceptanceCriterion
    : public NeighborAcceptanceCriterion {
 public:
  explicit AllNodesPerformedAcceptanceCriterion(const RoutingModel& model)
      : model_(model) {}

  bool Accept([[maybe_unused]] const SearchState& search_state,
              const Assignment* candidate,
              [[maybe_unused]] const Assignment* reference) override {
    for (RoutingModel::DisjunctionIndex d(0);
         d < model_.GetNumberOfDisjunctions(); ++d) {
      // This solution avoids counting non-fixed variables as inactive.
      int num_possible_actives = model_.GetDisjunctionNodeIndices(d).size();
      for (const int64_t node : model_.GetDisjunctionNodeIndices(d)) {
        if (candidate->Value(model_.NextVar(node)) == node) {
          --num_possible_actives;
        }
      }
      if (num_possible_actives < model_.GetDisjunctionMaxCardinality(d)) {
        return false;
      }
    }

    for (int node = 0; node < model_.Size(); ++node) {
      if (model_.IsStart(node) || model_.IsEnd(node)) continue;
      if (!model_.GetDisjunctionIndices(node).empty()) continue;
      if (candidate->Value(model_.NextVar(node)) == node) return false;
    }
    return true;
  }

 private:
  const RoutingModel& model_;
};

// Returns the number of performed non-start/end nodes in the given assignment.
int CountPerformedNodes(const RoutingModel& model,
                        const Assignment& assignment) {
  int count = 0;
  for (int v = 0; v < model.vehicles(); ++v) {
    int64_t current_node_index = model.Start(v);
    while (true) {
      current_node_index = assignment.Value(model.NextVar(current_node_index));
      if (model.IsEnd(current_node_index)) {
        break;
      }
      count++;
    }
  }
  return count;
}

// Acceptance criterion in which a candidate assignment is accepted when it
// performs at least one more node than the reference assignment.
class MoreNodesPerformedAcceptanceCriterion
    : public NeighborAcceptanceCriterion {
 public:
  explicit MoreNodesPerformedAcceptanceCriterion(const RoutingModel& model)
      : model_(model) {}

  bool Accept([[maybe_unused]] const SearchState& search_state,
              const Assignment* candidate,
              const Assignment* reference) override {
    return CountPerformedNodes(model_, *candidate) >
           CountPerformedNodes(model_, *reference);
  }

 private:
  const RoutingModel& model_;
};

class AbsencesBasedAcceptanceCriterion : public NeighborAcceptanceCriterion {
 public:
  explicit AbsencesBasedAcceptanceCriterion(
      const RoutingModel& model, bool remove_route_with_lowest_absences)
      : model_(model),
        remove_route_with_lowest_absences_(remove_route_with_lowest_absences),
        absences_(model.Size(), 0) {}

  bool Accept([[maybe_unused]] const SearchState& search_state,
              const Assignment* candidate,
              const Assignment* reference) override {
    int sum_candidate_absences = 0;
    int sum_reference_absences = 0;
    for (int node = 0; node < model_.Size(); ++node) {
      if (model_.IsStart(node) || model_.IsEnd(node)) continue;
      if (candidate->Value(model_.NextVar(node)) == node) {
        sum_candidate_absences += absences_[node];
      }
      if (reference->Value(model_.NextVar(node)) == node) {
        sum_reference_absences += absences_[node];
      }
    }
    return sum_candidate_absences < sum_reference_absences;
  }

  void OnIterationEnd(const Assignment* reference) override {
    for (int node = 0; node < model_.Size(); ++node) {
      if (model_.IsStart(node) || model_.IsEnd(node)) continue;
      if (reference->Value(model_.NextVar(node)) == node) {
        ++absences_[node];
      }
    }
  }

  void OnBestSolutionFound(Assignment* reference) override {
    if (!remove_route_with_lowest_absences_) return;

    int candidate_route = -1;
    int min_sum_absences = std::numeric_limits<int>::max();

    for (int route = 0; route < model_.vehicles(); ++route) {
      if (model_.Next(*reference, model_.Start(route)) == model_.End(route))
        continue;
      int sum_absences = 0;
      for (int64_t node = reference->Value(model_.NextVar(model_.Start(route)));
           node != model_.End(route);
           node = reference->Value(model_.NextVar(node))) {
        sum_absences += absences_[node];
      }

      if (sum_absences < min_sum_absences) {
        candidate_route = route;
        min_sum_absences = sum_absences;
      }
    }

    // Remove the route with the lowest sum of absences.
    if (candidate_route != -1) {
      // Set next pointers for inner nodes.
      int64_t node =
          reference->Value(model_.NextVar(model_.Start(candidate_route)));
      while (node != model_.End(candidate_route)) {
        const int64_t next_node = reference->Value(model_.NextVar(node));
        reference->SetValue(model_.NextVar(node), node);
        reference->SetValue(model_.VehicleVar(node), -1);
        node = next_node;
      }
      // Set next pointer for start node.
      reference->SetValue(model_.NextVar(model_.Start(candidate_route)),
                          model_.End(candidate_route));
    }
  }

 private:
  const RoutingModel& model_;
  bool remove_route_with_lowest_absences_;
  std::vector<int> absences_;
};

// Returns whether the given assignment has at least one performed node.
bool HasPerformedNodes(const RoutingModel& model,
                       const Assignment& assignment) {
  for (int v = 0; v < model.vehicles(); ++v) {
    if (model.Next(assignment, model.Start(v)) != model.End(v)) {
      return true;
    }
  }
  return false;
}

// Returns the number of used vehicles.
int CountUsedVehicles(const RoutingModel& model, const Assignment& assignment) {
  int count = 0;
  for (int vehicle = 0; vehicle < model.vehicles(); ++vehicle) {
    count += model.Next(assignment, model.Start(vehicle)) != model.End(vehicle);
  }
  return count;
}

// Returns the average route size of non empty routes.
double ComputeAverageNonEmptyRouteSize(const RoutingModel& model,
                                       const Assignment& assignment) {
  const int num_used_vehicles = CountUsedVehicles(model, assignment);
  if (num_used_vehicles == 0) return 0;

  const double num_visits = model.Size() - model.vehicles();
  return num_visits / num_used_vehicles;
}

// Returns a random performed visit for the given assignment. The procedure
// requires a distribution including all visits. Returns -1 if there are no
// performed visits.
int64_t PickRandomPerformedVisit(
    const RoutingModel& model, const Assignment& assignment, std::mt19937& rnd,
    std::uniform_int_distribution<int64_t>& node_dist) {
  DCHECK_EQ(node_dist.min(), 0);
  DCHECK_EQ(node_dist.max(), model.Size() - model.vehicles());

  if (!HasPerformedNodes(model, assignment)) {
    return -1;
  }

  int64_t node;
  do {
    node = node_dist(rnd);
  } while (model.IsStart(node) ||
           assignment.Value(model.VehicleVar(node)) == -1);
  DCHECK(!model.IsEnd(node));
  return node;
}

}  // namespace
