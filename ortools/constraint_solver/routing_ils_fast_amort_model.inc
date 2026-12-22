// Fragment of routing_ils.cc (textual include): [d23b] model checks of the
// amortized costs, path energy costs and vehicles used when empty on the
// fast path (FastIlsXcOk, called by FastIlsIsApplicable in place of the old
// refusals "vehicle used when empty" / "amortized vehicle costs").
// Data-dependent checks (reload copies, time windows of the empty routes...)
// are in FastIlsBuildXc (routing_ils_fast_amort_build.inc).
namespace {

// Largest amortized factor: quadratic * size^2 stays far from overflows.
constexpr int64_t kFastIlsMaxAmortized = int64_t{1} << 40;

// SetVehicleUsedWhenEmpty(true, v): the empty route of v is "considered" by
// CloseModel (span / slack costs, soft span bounds, global spans, breaks,
// resources, cumul costs of its start and end). The fast path keeps empty
// routes free of any constraint: it accepts used-when-empty vehicles only
// when none of these exists for them, and their empty route then costs the
// constant arc cost GetArcCostForVehicle(Start, End) (+ energy).
bool FastIlsUsedWhenEmptyOk(const RoutingModel& model, int v) {
  if (!model.GetResourceGroups().empty()) {
    return FastIlsWhy("used when empty: resource groups");
  }
  const int64_t ends[2] = {model.Start(v), model.End(v)};
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (dim->GetSpanCostCoefficientForVehicle(v) != 0 ||
        dim->GetSlackCostCoefficientForVehicle(v) != 0) {
      return FastIlsWhy("used when empty: span or slack cost");
    }
    if (dim->global_span_cost_coefficient() != 0) {
      return FastIlsWhy("used when empty: global span cost");
    }
    if (dim->HasBreakConstraints()) {
      return FastIlsWhy("used when empty: breaks");
    }
    if (dim->HasSoftSpanUpperBounds() &&
        dim->GetSoftSpanUpperBoundForVehicle(v).cost != 0) {
      return FastIlsWhy("used when empty: soft span upper bound");
    }
    if (dim->HasQuadraticCostSoftSpanUpperBounds() &&
        dim->GetQuadraticCostSoftSpanUpperBoundForVehicle(v).cost != 0) {
      return FastIlsWhy("used when empty: soft span upper bound");
    }
    if (dim->GetSpanUpperBoundForVehicle(v) < dim->vehicle_capacities()[v]) {
      return FastIlsWhy("used when empty: span upper bound");
    }
    for (const int64_t i : ends) {
      if (dim->HasCumulVarSoftUpperBound(i) ||
          dim->HasCumulVarSoftLowerBound(i) ||
          dim->HasCumulVarPiecewiseLinearCost(i)) {
        return FastIlsWhy("used when empty: cost on a start or end cumul");
      }
    }
  }
  return true;
}

bool FastIlsXcOk(const RoutingModel& model) {
  const int nv = model.vehicles();
  const auto& lin = model.GetAmortizedLinearCostFactorOfVehicles();
  const auto& quad = model.GetAmortizedQuadraticCostFactorOfVehicles();
  for (int v = 0; v < nv; ++v) {
    if (lin[v] < 0 || quad[v] < 0) {
      return FastIlsWhy("amortized: negative factor");
    }
    if (lin[v] > kFastIlsMaxAmortized ||
        quad[v] > kFastIlsMaxAmortized / std::max<int64_t>(
                                             1, model.Size() * model.Size())) {
      return FastIlsWhy("amortized: factor too large");
    }
    if (model.IsVehicleUsedWhenEmpty(v) && !FastIlsUsedWhenEmptyOk(model, v)) {
      return false;
    }
  }
  FastIlsDimensions dims;
  // Unsupported dimensions: refused later by FastIlsIsApplicable.
  if (!GetFastIlsDimensions(model, &dims)) return true;
  return FastIlsEnergyOk(model, dims);
}

}  // namespace
