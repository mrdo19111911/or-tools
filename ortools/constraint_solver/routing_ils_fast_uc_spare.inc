// Fragment of routing_ils.cc (textual include): [d25c] user constraints
//   CumulVar(visit) - CumulVar(Start(v)) <= k   (FastIlsUcStartLink)
// on a dimension whose starts are free (cvrptw_pd: v = the last vehicle).
// If v stays empty its start can wait until its latest time S, and the
// constraint holds for every value of CumulVar(visit) when
// max(CumulVar(visit)) - S <= k. So v is kept empty (FastIlsUc::ban). Nothing
// is lost if the vehicles identical to v that may be used are at least as many
// as the largest number of non empty routes: the routes of v (and of the other
// banned vehicles) can then be given to empty identical vehicles for the same
// cost. Every condition is checked here; otherwise the model is refused.
namespace {

// Everything per vehicle that VehicleClass does not compare.
bool FastIlsUcSameVehicle(const RoutingModel& model, int v, int w) {
  if (model.GetVehicleClassIndexOfVehicle(v) !=
          model.GetVehicleClassIndexOfVehicle(w) ||
      model.GetPickupAndDeliveryPolicyOfVehicle(v) !=
          model.GetPickupAndDeliveryPolicyOfVehicle(w) ||
      model.GetAmortizedLinearCostFactorOfVehicles()[v] !=
          model.GetAmortizedLinearCostFactorOfVehicles()[w] ||
      model.GetAmortizedQuadraticCostFactorOfVehicles()[v] !=
          model.GetAmortizedQuadraticCostFactorOfVehicles()[w]) {
    return false;
  }
  for (const RoutingDimension* const d : model.GetDimensions()) {
    const IntVar* const a = d->SlackVar(model.Start(v));
    const IntVar* const b = d->SlackVar(model.Start(w));
    if (a->Min() != b->Min() || a->Max() != b->Max() || a->Size() != b->Size() ||
        d->GetSpanUpperBoundForVehicle(v) != d->GetSpanUpperBoundForVehicle(w) ||
        d->GetSpanCostCoefficientForVehicle(v) !=
            d->GetSpanCostCoefficientForVehicle(w) ||
        d->GetSlackCostCoefficientForVehicle(v) !=
            d->GetSlackCostCoefficientForVehicle(w)) {
      return false;
    }
  }
  return true;
}

// Per dimension: features that could tell identical vehicles apart.
const char* FastIlsUcSpareDims(const RoutingModel& model) {
  const auto depot = [&model](int64_t i) {
    return model.IsStart(i) || model.IsEnd(i);
  };
  for (const RoutingDimension* const d : model.GetDimensions()) {
    if (d->HasBreakConstraints()) return "with breaks";
    if (d->HasSoftSpanUpperBounds() || d->HasQuadraticCostSoftSpanUpperBounds()) {
      return "with soft span bounds";
    }
    for (const auto& p : d->GetNodePrecedences()) {
      if (depot(p.first_node) || depot(p.second_node)) {
        return "with precedences on route ends";
      }
    }
    for (int v = 0; v < model.vehicles(); ++v) {
      for (const int64_t i : {model.Start(v), model.End(v)}) {
        const IntVar* const c = d->CumulVar(i);
        if (d->HasCumulVarSoftUpperBound(i) || d->HasCumulVarSoftLowerBound(i) ||
            d->HasCumulVarPiecewiseLinearCost(i)) {
          return "with costs on the cumuls of route ends";
        }
        if (c->Size() != static_cast<uint64_t>(c->Max() - c->Min()) + 1) {
          return "with holes in the cumuls of route ends";
        }
      }
    }
  }
  return nullptr;
}

// Vehicle v empty and leaving at its latest time satisfies the link.
bool FastIlsUcEmptyHolds(const RoutingModel& model, const FastIlsUcStartLink& l) {
  const RoutingDimension* const d = model.GetDimensions()[l.dim];
  const int v = l.vehicle;
  const int64_t s = model.Start(v), e = model.End(v);
  if (d->base_dimension() != nullptr || d->global_span_cost_coefficient() != 0 ||
      d->vehicle_to_cumul_dependent_class(v) != -1 ||
      model.IsVehicleUsedWhenEmpty(v)) {
    return false;
  }
  const int64_t out = d->CumulVar(s)->Max();
  const int64_t t = d->transit_evaluator(v)(s, e);
  const int64_t in = std::max(CapAdd(out, CapAdd(t, d->SlackVar(s)->Min())),
                              d->CumulVar(e)->Min());
  return out <= d->vehicle_capacities()[v] && in <= d->CumulVar(e)->Max() &&
         in <= d->vehicle_capacities()[v] &&
         in <= CapAdd(out, CapAdd(t, d->SlackVar(s)->Max())) &&
         CapSub(in, out) <= d->GetSpanUpperBoundForVehicle(v) &&
         CapSub(d->CumulVar(l.node)->Max(), out) <= l.max_diff;
}

// nullptr: keeping the vehicles of uc.links empty is exact.
const char* FastIlsUcSpareWhy(const RoutingModel& model, const FastIlsUcModel& uc) {
  if (!uc.tops.empty() || !uc.twins.empty() || uc.next_cut) {
    return "with other user constraints";
  }
  FastIlsLocks locks;
  const char* unused = nullptr;
  if (FastIlsReadLocks(model, &locks, &unused) && locks.any) return "with locks";
  if (!model.GetResourceGroups().empty()) return "with resource groups";
  FastIlsDockScan dock;
  if (!FastIlsDockScanModel(model, &dock) || dock.any) return "with dock limits";
  for (const auto& [names, costs] : FastIlsEnergyCosts(model)) {
    if (FastIlsEnergyActive(costs)) return "with energy costs";
  }
  if (const char* why = FastIlsUcSpareDims(model)) return why;
  const int nv = model.vehicles();
  std::vector<char> ban(nv, 0);
  for (const FastIlsUcStartLink& l : uc.links) {
    if (!FastIlsUcEmptyHolds(model, l)) return "that an empty vehicle can break";
    ban[l.vehicle] = 1;
  }
  // Non empty routes: at most one per visit, a pair counts once.
  int64_t routes = 0;
  std::vector<char> second(model.Size(), 0);
  for (const auto& p : model.GetPickupAndDeliveryPairs()) {
    if (p.pickup_alternatives.size() == 1 && p.delivery_alternatives.size() == 1) {
      second[p.delivery_alternatives[0]] = 1;
    }
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i)) {
      if (model.GetSameVehicleIndicesOfIndex(i).size() > 1) {
        return "with visits tied to a vehicle";
      }
    } else {
      routes += !second[i] && model.ActiveVar(i)->Max() == 1;
    }
  }
  for (int v = 0; v < nv; ++v) {
    if (!ban[v]) continue;
    int64_t same = 0;
    for (int w = 0; w < nv; ++w) same += !ban[w] && FastIlsUcSameVehicle(model, v, w);
    if (same < routes) return "without enough identical vehicles to spare it";
  }
  return nullptr;
}

}  // namespace
