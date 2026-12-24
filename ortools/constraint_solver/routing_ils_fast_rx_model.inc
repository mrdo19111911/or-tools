// Fragment of routing_ils.cc (textual include): [d25g] which models the exact
// routes path takes (FastIlsRxWhy): models refused by the rest of the fast path
// with driver breaks and bounded waiting, linked slacks, a global span cost on
// a dimension with waiting, or user constraints on cumuls with waiting.
// Everything the evaluation does not know is refused here, with its reason.
namespace {

struct FastIlsRxRouteTag {
  using type =
      std::vector<absl::AnyInvocable<std::optional<int64_t>(
          const std::vector<int64_t>&)>> RoutingModel::*;
  friend type FastIlsRxRouteMember(FastIlsRxRouteTag);
};
template <typename Tag, typename Tag::type M>
struct FastIlsRxRob {
  friend typename Tag::type FastIlsRxRouteMember(Tag) { return M; }
};
template struct FastIlsRxRob<FastIlsRxRouteTag, &RoutingModel::route_evaluators_>;

bool FastIlsRxFull(const IntVar* v) {  // no hole
  return v->Size() == static_cast<uint64_t>(v->Max() - v->Min()) + 1;
}

bool FastIlsRxWaits(const RoutingModel& model, const RoutingDimension* dim) {
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (dim->SlackVar(i)->Max() > 0) return true;
    if (model.IsStart(i) && !dim->CumulVar(i)->Bound()) return true;
  }
  return false;
}

// Atoms of user constraint node id: `seq` those of the sequences, `cum` the
// single cumul (dim, index), used linearly. False if it has another form.
struct FastIlsRxAtoms {
  std::set<std::pair<int, int>> seq;  // op, index
  int cum_dim = -1, cum = -1;
};
bool FastIlsRxScan(const std::vector<FastIlsUcNode>& nodes, int id, bool linear,
                   FastIlsRxAtoms* out, bool* has_cum) {
  const FastIlsUcNode& x = nodes[id];
  *has_cum = false;
  if (x.op == kUcSlack) return false;
  if (x.op == kUcCum) {
    *has_cum = true;
    if (!linear || (out->cum >= 0 && (out->cum != x.a || out->cum_dim != x.dim))) {
      return false;
    }
    out->cum = x.a;
    out->cum_dim = x.dim;
    return true;
  }
  if (x.Atom()) {
    out->seq.insert({x.op, x.a});
    return true;
  }
  const bool pass = linear && (x.op == kUcLin || x.op == kUcMul);
  int with = 0;
  for (const int y : x.kid) {
    bool cum = false;
    if (!FastIlsRxScan(nodes, y, pass, out, &cum)) return false;
    with += cum;
  }
  *has_cum = with > 0;
  return x.op != kUcMul || with < 2;
}
bool FastIlsRxTopOk(const std::vector<FastIlsUcNode>& nodes, int id,
                    FastIlsRxAtoms* out) {
  const FastIlsUcNode& top = nodes[id];
  bool cum = false;
  if (top.op != kUcIn) return FastIlsRxScan(nodes, id, false, out, &cum);
  return FastIlsRxScan(nodes, top.kid[0], true, out, &cum) &&
         (!cum || top.in.size() == 1);
}

// Model features outside the dimensions.
std::string FastIlsRxModelWhy(const RoutingModel& model, const FastIlsUcModel& uc) {
  if (!uc.why.empty()) return "user constraint: " + uc.why;
  if (!uc.links.empty()) return "cumul tied to a free start";
  if (model.Size() + model.vehicles() > kFastIlsRxMaxIndices) return "too many indices";
  if (!model.GetPickupAndDeliveryPairs().empty()) return "pickup and delivery pairs";
  if (model.HasTypeRegulations()) return "visit type rules";
  if (!model.GetResourceGroups().empty()) return "resource groups";
  if (model.GetNumberOfSoftSameVehicleConstraints() != 0) return "soft same vehicle";
  if (!model.GetOrderedActivityGroups().empty()) return "ordered activity groups";
  if (!(model.*FastIlsRxRouteMember(FastIlsRxRouteTag{})).empty()) return "route constraints";
  for (const auto& [name, costs] : FastIlsEnergyCosts(model)) {
    if (FastIlsEnergyActive(costs)) return "energy costs";
  }
  FastIlsDockScan dock;
  if (!FastIlsDockScanModel(model, &dock) || dock.any) return "dock limits";
  FastIlsLocks locks;
  const char* unused = nullptr;
  if (!FastIlsReadLocks(model, &locks, &unused) || locks.any) return "locks";
  for (int k = 0; k < model.GetNumberOfDisjunctions(); ++k) {
    if (FastIlsDisjMultiK(model, k)) return "disjunction of several indices";
    if (model.GetDisjunctionPenalty(RoutingModel::DisjunctionIndex(k)) > kFastIlsMaxPenalty) {
      return "penalty too large";
    }
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (model.IsVehicleUsedWhenEmpty(v)) return "vehicle used when empty";
    if (model.GetAmortizedLinearCostFactorOfVehicles()[v] != 0 ||
        model.GetAmortizedQuadraticCostFactorOfVehicles()[v] != 0) {
      return "amortized vehicle costs";
    }
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i)) continue;
    if (model.GetSameVehicleIndicesOfIndex(i).size() > 1) return "same vehicle groups";
    if (model.GetSameActivityIndicesOfIndex(i).size() > 1) return "same activity groups";
  }
  if (model.GetMaximumNumberOfActiveVehicles() <= 0) return "no active vehicle";
  return "";
}

// One dimension; twin: its slacks are linked to those of another one.
std::string FastIlsRxDimWhy(const RoutingModel& model, const RoutingDimension* dim,
                            bool twin) {
  if (dim->base_dimension() != nullptr || dim->vehicle_to_cumul_dependent_class(0) != -1) {
    return "transits depending on a cumul";
  }
  if (!dim->GetNodePrecedences().empty()) return "precedences";
  if (dim->HasPickupToDeliveryLimits()) return "pickup to delivery limits";
  if (dim->HasSoftSpanUpperBounds() || dim->HasQuadraticCostSoftSpanUpperBounds()) {
    return "soft span upper bounds";
  }
  const auto big = [](int64_t x) { return x < 0 || x > kFastIlsRxMaxCost; };
  const int64_t gspan = dim->global_span_cost_coefficient();
  if (big(gspan)) return "global span coefficient";
  for (int v = 0; v < model.vehicles(); ++v) {
    const int64_t a = dim->GetSpanCostCoefficientForVehicle(v);
    const int64_t b = dim->GetSlackCostCoefficientForVehicle(v);
    if (big(a) || big(b)) return "span or slack cost coefficient";
    const int64_t cap = dim->vehicle_capacities()[v];
    if (cap < 0) return "negative capacity";
    if (twin && (a + b + gspan > 0 || dim->GetSpanUpperBoundForVehicle(v) < cap)) {
      return "linked slacks with a span cost or limit";
    }
    if (dim->GetSpanUpperBoundForVehicle(v) < 0) return "negative span upper bound";
  }
  for (int64_t i = 0; i < static_cast<int64_t>(dim->cumuls().size()); ++i) {
    if (dim->HasCumulVarPiecewiseLinearCost(i) || dim->HasCumulVarSoftUpperBound(i) ||
        dim->HasCumulVarSoftLowerBound(i)) {
      return "cumul costs";
    }
    if (!FastIlsRxFull(dim->CumulVar(i)) ||
        (i < static_cast<int64_t>(dim->forbidden_intervals().size()) &&
         dim->forbidden_intervals()[i].NumIntervals() > 0)) {
      return "several time windows";
    }
    if (dim->CumulVar(i)->Min() > kFastIlsRxMaxValue) return "values too large";
    if (i < model.Size() &&
        (!FastIlsRxFull(dim->SlackVar(i)) || dim->SlackVar(i)->Min() < 0 ||
         dim->SlackVar(i)->Min() > kFastIlsRxMaxValue)) {
      return "slack domain";
    }
  }
  for (const auto tail : dim->GetPathPrecedenceGraph().AllNodes()) {
    for ([[maybe_unused]] const auto head : dim->GetPathPrecedenceGraph()[tail]) {
      return "path precedences";
    }
  }
  return "";
}

// True if the model has one of the kinds this path is for.
bool FastIlsRxWanted(const RoutingModel& model, const FastIlsUcModel& uc) {
  if (!uc.twins.empty()) return true;
  for (const RoutingDimension* const dim : model.GetDimensions()) {
    if (!FastIlsRxWaits(model, dim)) continue;
    if (dim->global_span_cost_coefficient() != 0) return true;
    if (!dim->HasBreakConstraints()) continue;
    for (int64_t i = 0; i < model.Size(); ++i) {
      if (dim->SlackVar(i)->Max() < dim->vehicle_capacities()[0]) return true;
    }
  }
  for (const int t : uc.tops) {
    FastIlsRxAtoms atoms;
    if (FastIlsRxTopOk(uc.nodes, t, &atoms) && atoms.cum >= 0 &&
        FastIlsRxWaits(model, model.GetDimensions()[atoms.cum_dim])) {
      return true;
    }
  }
  return false;
}

}  // namespace
