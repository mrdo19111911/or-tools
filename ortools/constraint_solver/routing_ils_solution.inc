// Fragment of routing_ils.cc (textual include): RoutingSolution.
RoutingSolution::RoutingSolution(const RoutingModel& model) : model_(model) {
  const int all_nodes = model.Size() + model.vehicles();

  nexts_.resize(all_nodes, -1);
  prevs_.resize(all_nodes, -1);
  route_sizes_.resize(model.vehicles(), 0);
}

void RoutingSolution::Reset(const Assignment* assignment) {
  assignment_ = assignment;

  // TODO(user): consider resetting only previously set values.
  nexts_.assign(nexts_.size(), -1);
  // TODO(user): consider removing the resets below, and only rely on
  // nexts_.
  prevs_.assign(prevs_.size(), -1);
  route_sizes_.assign(model_.vehicles(), -1);
}

void RoutingSolution::InitializeRouteInfoIfNeeded(int vehicle) {
  const int64_t start = model_.Start(vehicle);

  if (BelongsToInitializedRoute(start)) {
    return;
  }

  const int64_t end = model_.End(vehicle);

  int64_t prev = end;
  int64_t curr = start;

  // Setup the start and inner nodes.
  route_sizes_[vehicle] = -1;
  while (curr != end) {
    const int64_t next = assignment_->Value(model_.NextVar(curr));

    nexts_[curr] = next;
    prevs_[curr] = prev;
    ++route_sizes_[vehicle];

    prev = curr;
    curr = next;
  }

  // Setup the end node.
  nexts_[end] = start;
  prevs_[end] = prev;
}

bool RoutingSolution::BelongsToInitializedRoute(int64_t node) const {
  DCHECK_EQ(nexts_[node] != -1, prevs_[node] != -1);
  return nexts_[node] != -1;
}

int64_t RoutingSolution::GetNextNodeIndex(int64_t node) const {
  return BelongsToInitializedRoute(node)
             ? nexts_[node]
             : assignment_->Value(model_.NextVar(node));
}

int64_t RoutingSolution::GetInitializedPrevNodeIndex(int64_t node) const {
  DCHECK(BelongsToInitializedRoute(node));
  return prevs_[node];
}

int RoutingSolution::GetRouteSize(int vehicle) const {
  DCHECK(BelongsToInitializedRoute(model_.Start(vehicle)));
  return route_sizes_[vehicle];
}

bool RoutingSolution::CanBeRemoved(int64_t node) const {
  return !model_.IsStart(node) && !model_.IsEnd(node) &&
         GetNextNodeIndex(node) != node;
}

void RoutingSolution::RemoveNode(int64_t node) {
  DCHECK(BelongsToInitializedRoute(node));

  DCHECK_NE(nexts_[node], node);
  DCHECK_NE(prevs_[node], node);

  const int64_t next = nexts_[node];
  const int64_t prev = prevs_[node];

  const int vehicle = assignment_->Value(model_.VehicleVar(node));
  --route_sizes_[vehicle];
  DCHECK_GE(route_sizes_[vehicle], 0);

  nexts_[prev] = next;
  prevs_[next] = prev;

  nexts_[node] = node;
  prevs_[node] = node;
}

void RoutingSolution::RemovePerformedPickupDeliverySibling(int64_t node) {
  DCHECK(!model_.IsStart(node));
  DCHECK(!model_.IsEnd(node));
  if (const std::optional<int64_t> sibling_node =
          model_.GetFirstMatchingPickupDeliverySibling(
              node,
              [this](int64_t candidate_node) {
                return CanBeRemoved(candidate_node);
              });
      sibling_node.has_value()) {
    const int sibling_vehicle =
        assignment_->Value(model_.VehicleVar(sibling_node.value()));
    DCHECK_NE(sibling_vehicle, -1);

    InitializeRouteInfoIfNeeded(sibling_vehicle);
    RemoveNode(sibling_node.value());
  }
}

int64_t RoutingSolution::GetRandomAdjacentVisit(
    int64_t visit, std::mt19937& rnd,
    std::bernoulli_distribution& boolean_dist) const {
  DCHECK(BelongsToInitializedRoute(visit));
  DCHECK(!model_.IsStart(visit));
  DCHECK(!model_.IsEnd(visit));
  // The visit is performed.
  DCHECK(CanBeRemoved(visit));

  const int vehicle = assignment_->Value(model_.VehicleVar(visit));
  if (GetRouteSize(vehicle) <= 1) {
    return -1;
  }

  const bool move_forward = boolean_dist(rnd);
  int64_t next_node = move_forward ? GetNextNodeIndex(visit)
                                   : GetInitializedPrevNodeIndex(visit);
  if (model_.IsStart(next_node) || model_.IsEnd(next_node)) {
    next_node = move_forward ? GetInitializedPrevNodeIndex(visit)
                             : GetNextNodeIndex(visit);
  }
  DCHECK(!model_.IsStart(next_node));
  DCHECK(!model_.IsEnd(next_node));
  return next_node;
}

std::vector<int64_t> RoutingSolution::GetRandomSequenceOfVisits(
    int64_t seed_visit, std::mt19937& rnd,
    std::bernoulli_distribution& boolean_dist, int size) const {
  DCHECK(BelongsToInitializedRoute(seed_visit));
  DCHECK(!model_.IsStart(seed_visit));
  DCHECK(!model_.IsEnd(seed_visit));
  // The seed visit is actually performed.
  DCHECK(CanBeRemoved(seed_visit));

  // The seed visit is always included.
  --size;

  // Sequence's excluded boundaries.
  int64_t left = GetInitializedPrevNodeIndex(seed_visit);
  int64_t right = GetNextNodeIndex(seed_visit);

  while (size-- > 0) {
    if (model_.IsStart(left) && model_.IsEnd(right)) {
      // We can no longer extend the sequence either way.
      break;
    }

    // When left is at the start (resp. right is at the end), we can
    // only extend right (resp. left), and if both ends are free to
    // move we decide the direction at random.
    if (model_.IsStart(left)) {
      right = GetNextNodeIndex(right);
    } else if (model_.IsEnd(right)) {
      left = GetInitializedPrevNodeIndex(left);
    } else {
      const bool move_forward = boolean_dist(rnd);
      if (move_forward) {
        right = GetNextNodeIndex(right);
      } else {
        left = GetInitializedPrevNodeIndex(left);
      }
    }
  }

  // TODO(user): consider taking the container in input to avoid multiple
  // memory allocations.
  std::vector<int64_t> sequence;
  int64_t curr = GetNextNodeIndex(left);
  while (curr != right) {
    sequence.push_back(curr);
    curr = GetNextNodeIndex(curr);
  }
  return sequence;
}
