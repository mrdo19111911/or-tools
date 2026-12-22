// Fragment of routing_ils.cc (textual include): [d23b] model checks of the
// path energy costs on the fast path (FastIlsEnergyOk, called by FastIlsXcOk
// in routing_ils_fast_amort_model.inc).
//
// RoutingModel keeps the energy costs in a private member without getter
// (force_distance_to_energy_costs_). FastIlsEnergyCosts reads it through the
// standard explicit-instantiation rule (access checking does not apply to the
// template arguments of an explicit instantiation, [temp.spec]/6), so that
// routing.h stays unchanged (same class layout, same ABI).
namespace {

using FastIlsEnergyMap = absl::flat_hash_map<
    std::pair<std::string, std::string>,
    std::vector<Solver::PathEnergyCostConstraintSpecification::EnergyCost>,
    absl::Hash<std::pair<std::string, std::string>>>;
using FastIlsEnergyPtr = FastIlsEnergyMap RoutingModel::*;

FastIlsEnergyPtr FastIlsEnergyMember();
template <FastIlsEnergyPtr kPtr>
struct FastIlsEnergyAccess {
  friend FastIlsEnergyPtr FastIlsEnergyMember() { return kPtr; }
};
template struct FastIlsEnergyAccess<
    &RoutingModel::force_distance_to_energy_costs_>;

const FastIlsEnergyMap& FastIlsEnergyCosts(const RoutingModel& model) {
  return model.*FastIlsEnergyMember();
}

// Largest number of (force, distance) pairs handled by the fast path.
constexpr int kFastIlsMaxEnergyPairs = 4;

// True if some vehicle has a non-null cost in `costs`.
bool FastIlsEnergyActive(
    const std::vector<Solver::PathEnergyCostConstraintSpecification::EnergyCost>&
        costs) {
  for (const auto& c : costs) {
    if (!c.IsNull()) return true;
  }
  return false;
}

// Energy pairs the fast path computes exactly: the force is a capacity
// dimension of the fast path (unary transits, zero slacks at the visits, so
// its cumuls are prefix sums from the start cumul min = 0), the distance has
// zero slacks at every index (its transits are fixed) and differs from the
// force. Pairs without any non-null cost are ignored (like CloseModel, which
// still posts them, but their cost is always 0).
bool FastIlsEnergyOk(const RoutingModel& model,
                     const FastIlsDimensions& dims) {
  int pairs = 0;
  for (const auto& [names, costs] : FastIlsEnergyCosts(model)) {
    if (!FastIlsEnergyActive(costs)) continue;
    if (++pairs > kFastIlsMaxEnergyPairs) {
      return FastIlsWhy("energy: more than 4 (force, distance) pairs");
    }
    if (!model.HasDimension(names.first) || !model.HasDimension(names.second)) {
      return FastIlsWhy("energy: unknown force or distance dimension");
    }
    const RoutingDimension* force = &model.GetDimensionOrDie(names.first);
    const RoutingDimension* dist = &model.GetDimensionOrDie(names.second);
    if (force == dist) return FastIlsWhy("energy: force == distance");
    bool cap = false;
    for (const RoutingDimension* d : dims.capacity) cap |= d == force;
    if (!cap) {
      return FastIlsWhy(
          "energy: force dimension is not a load (capacity) dimension");
    }
    for (int v = 0; v < model.vehicles(); ++v) {
      const IntVar* s = force->CumulVar(model.Start(v));
      // Start cumul fixed or freely minimized to 0 (plain dimension).
      if (s->Min() != 0) {
        return FastIlsWhy("energy: force start cumul min is not 0");
      }
      if (force->SlackVar(model.Start(v))->Max() != 0) {
        return FastIlsWhy("energy: force dimension has slack at a start");
      }
    }
    for (int64_t i = 0; i < model.Size(); ++i) {
      if (dist->SlackVar(i)->Max() != 0) {
        return FastIlsWhy("energy: distance dimension has slack");
      }
    }
    for (int v = 0; v < model.vehicles(); ++v) {
      const auto& c = costs[v];
      if (c.threshold < 0 || c.cost_per_unit_below_threshold < 0 ||
          c.cost_per_unit_above_threshold < 0) {
        return FastIlsWhy("energy: negative threshold or cost");
      }
    }
  }
  return true;
}

// [d23b] A binary dimension that is the distance of some active energy cost
// and the force of none, with zero slacks, no span / global span cost and a
// bound no route can reach (FastIlsLengthUnbounded): it never constrains the
// routes, its cumuls are fixed by them (CP restore), so GetFastIlsDimensions
// skips it instead of rejecting a second length dimension. The energy terms
// read its transits through their own matrices (FastIlsBuildEnergy).
bool FastIlsEnergyFreeDim(const RoutingModel& model,
                          const RoutingDimension* dim) {
  if (dim->IsUnary() || dim->global_span_cost_coefficient() != 0) return false;
  bool used = false;
  for (const auto& [names, costs] : FastIlsEnergyCosts(model)) {
    if (!FastIlsEnergyActive(costs)) continue;
    if (names.first == dim->name()) return false;
    used |= names.second == dim->name();
  }
  if (!used) return false;
  for (int v = 0; v < model.vehicles(); ++v) {
    if (dim->GetSpanCostCoefficientForVehicle(v) != 0) return false;
  }
  return IsLengthFastIlsDimension(model, dim) &&
         FastIlsLengthUnbounded(model, dim);
}

}  // namespace
