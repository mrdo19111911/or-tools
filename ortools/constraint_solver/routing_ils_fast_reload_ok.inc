// Fragment of routing_ils.cc (textual include): [d22c] FastIlsReloadOk, the
// model-level checks of reload nodes (routing_ils_fast_reload_model.inc).
// First version: reloads with plain capacities, time windows, time costs,
// length limits and global span; not with pairs, breaks, multi-interval
// windows, precedences, locks, groups, multi-index disjunctions, resources.
namespace {

// [d25d] Models that these checks refuse may still go to range dimensions.
bool FastIlsReloadOk(const RoutingModel& model) {
  return FastIlsCqDims(model).empty() ? FastIlsReloadResetOk(model)
                                      : FastIlsCqOk(model);
}

bool FastIlsReloadResetOk(const RoutingModel& model) {
  const int64_t size = model.Size();
  std::vector<int64_t> cand;
  for (int64_t i = 0; i < size; ++i) {
    if (FastIlsReloadCand(model, i)) cand.push_back(i);
  }
  if (cand.empty()) return true;
  if (!model.GetPickupAndDeliveryPairs().empty()) {
    return FastIlsReloadWhy("reload with pickup and delivery pairs");
  }
  if (!model.GetResourceGroups().empty()) {
    return FastIlsReloadWhy("reload with resource groups");
  }
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (dim->HasBreakConstraints()) {
      return FastIlsReloadWhy("reload with breaks");
    }
    if (dim->HasPickupToDeliveryLimits() ||
        !dim->GetNodePrecedences().empty()) {
      return FastIlsReloadWhy(
          "reload with pickup-delivery limits or node precedences");
    }
    for (int64_t i = 0; i < size; ++i) {
      const IntVar* cu = dim->CumulVar(i);
      if (cu->Size() != static_cast<uint64_t>(cu->Max() - cu->Min() + 1) ||
          (i < static_cast<int64_t>(dim->forbidden_intervals().size()) &&
           dim->forbidden_intervals()[i].NumIntervals() > 0)) {
        return FastIlsReloadWhy("reload with multi-interval windows");
      }
    }
  }
  {
    FastIlsLocks lk;
    const char* why = nullptr;
    if (FastIlsReadLocks(model, &lk, &why) && lk.any) {
      return FastIlsReloadWhy("reload with locks");
    }
  }
  for (int k = 0; k < model.GetNumberOfDisjunctions(); ++k) {
    if (FastIlsDisjMultiK(model, k)) {
      for (const int64_t r : cand) {
        for (const auto dj : model.GetDisjunctionIndices(r)) {
          if (dj.value() == k) {
            return FastIlsReloadWhy(
                "reload node in a disjunction of several indices");
          }
        }
      }
      return FastIlsReloadWhy("reload with disjunctions of several indices");
    }
  }
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i) && model.GetSameVehicleIndicesOfIndex(i).size() > 1) {
      return FastIlsReloadWhy("reload node in a pair, group or with a visit type");
    }
  }
  // Unary dimensions: reset ones (some candidate has a negative demand) are
  // emptied at every candidate; the others must not carry a load.
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (!dim->IsUnary() || dim->GetUnaryTransitEvaluator(0) == nullptr) {
      continue;
    }
    const auto& ev = dim->GetUnaryTransitEvaluator(0);
    bool reset = false;
    for (const int64_t r : cand) reset |= ev(r) < 0;
    if (!reset) {
      for (int64_t i = 0; i < size; ++i) {
        if (!model.IsStart(i) && ev(i) != 0) {
          return FastIlsReloadWhy(
              "reload node that does not empty every capacity dimension");
        }
      }
      continue;
    }
    for (int v = 0; v < model.vehicles(); ++v) {
      if (dim->GetSlackCostCoefficientForVehicle(v) != 0 ||
          dim->GetSpanCostCoefficientForVehicle(v) != 0) {
        return FastIlsReloadWhy(
            "reload with global span or slack cost on the capacity dimension");
      }
      const auto& evv = dim->GetUnaryTransitEvaluator(v);
      if (evv == nullptr || evv(model.Start(v)) != 0) {
        return FastIlsReloadWhy("reload with a start load on the capacity dimension");
      }
    }
    if (dim->global_span_cost_coefficient() != 0) {
      return FastIlsReloadWhy(
          "reload with global span or slack cost on the capacity dimension");
    }
    const int64_t q = FastIlsReloadQmax(model, dim);
    // Every trip carries <= q: the mandatory demand needs enough trips.
    int64_t need = 0;
    int64_t room = CapProd(static_cast<int64_t>(cand.size()), q);
    for (int v = 0; v < model.vehicles(); ++v) {
      room = CapAdd(room, dim->vehicle_capacities()[v]);
    }
    for (int64_t i = 0; i < size; ++i) {
      if (!model.IsStart(i) && ev(i) > 0 && FastIlsPenalty(model, i) < 0) {
        need = CapAdd(need, ev(i));
      }
    }
    if (need > room) {
      return FastIlsReloadWhy(
          "mandatory demand above the capacity of all trips (too few reloads)");
    }
    for (const int64_t r : cand) {
      const int64_t d = ev(r);
      if (d >= 0) {
        return FastIlsReloadWhy(
            "reload node that does not empty every capacity dimension");
      }
      if (dim->SlackVar(r)->Max() < -d) {
        return FastIlsReloadWhy(
            "partial reload (slack max below the unloaded amount)");
      }
      if (CapAdd(d, q) > 0) {
        return FastIlsReloadWhy("reload unload below a vehicle capacity");
      }
      if (!FastIlsReloadNode(model, dim, r)) {
        return FastIlsReloadWhy("reload node with an unsupported slack or cumul");
      }
    }
  }
  for (const int64_t r : cand) {
    if (FastIlsDisjMultiIndex(model, r)) {
      return FastIlsReloadWhy("reload node in a disjunction of several indices");
    }
    const int64_t pen = FastIlsPenalty(model, r);
    if (pen < 0) return FastIlsReloadWhy("mandatory reload node");
    if (pen > 0) return FastIlsReloadWhy("reload node with a positive penalty");
    if (model.GetVisitType(r) >= 0) {
      return FastIlsReloadWhy("reload node in a pair, group or with a visit type");
    }
  }
  return true;
}

}  // namespace
