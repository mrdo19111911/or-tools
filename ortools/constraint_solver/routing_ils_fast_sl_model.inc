// Fragment of routing_ils.cc (textual include, before
// routing_ils_fast_reload_model.inc): [d25e] capacity dimensions whose routes
// start with a load (CumulVar(Start(v)) fixed to S_v, some S_v > 0), e.g. a
// vehicle on its way with orders on board.
// Zero slacks, so cumul(i) = S_v + sum of the demands before i, in [0, C_v].
// - No negative demand outside pairs: the usual capacity, C_v - S_v.
// - Negative demands outside pairs (deliveries of the load on board): taken if
//   every visit outside pairs has a demand <= 0 and every pair sums to 0 with
//   a pickup >= 0. Pairs never lower the cumul below what the visits outside
//   pairs make it, so cumul >= 0 everywhere iff the sum of |demand| of the
//   visits outside pairs is <= S_v: one more capacity column; cumul <= C_v is
//   the running load with capacity C_v - S_v (routing_ils_fast_sl_build.inc).
namespace {

int64_t FastIlsSlStart(const RoutingModel& model, const RoutingDimension* dim,
                       int v) {
  return std::max<int64_t>(0, dim->CumulVar(model.Start(v))->Min());
}

// Some visit outside pairs has a negative demand on the unary dimension dim.
bool FastIlsSlDrops(const RoutingModel& model, const RoutingDimension* dim) {
  const auto& demand = dim->GetUnaryTransitEvaluator(0);
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (!model.IsStart(i) && !model.IsPickup(i) && !model.IsDelivery(i) &&
        demand(i) < 0) {
      return true;
    }
  }
  return false;
}

// True if dim (otherwise plain, see IsPlainFastIlsDimension) is such a load
// dimension.
bool FastIlsSlIs(const RoutingModel& model, const RoutingDimension* dim) {
  if (!dim->IsUnary() || dim->global_span_cost_coefficient() != 0) return false;
  bool loaded = false;
  for (int v = 0; v < model.vehicles(); ++v) {
    const int64_t start = model.Start(v), end = model.End(v);
    const int64_t cap = dim->vehicle_capacities()[v];
    const IntVar* s = dim->CumulVar(start);
    if (s->Min() != s->Max() || s->Min() < 0 || s->Min() > cap ||
        dim->SlackVar(start)->Min() != 0 || dim->SlackVar(start)->Max() != 0 ||
        dim->CumulVar(end)->Max() < cap ||
        dim->GetSpanUpperBoundForVehicle(v) < cap ||
        dim->HasCumulVarSoftUpperBound(end) ||
        dim->HasCumulVarSoftLowerBound(end) ||
        dim->GetUnaryTransitEvaluator(v) == nullptr ||
        dim->GetUnaryTransitEvaluator(v)(start) != 0) {
      return false;
    }
    loaded |= s->Min() > 0;
  }
  if (!loaded) return false;
  const auto& demand = dim->GetUnaryTransitEvaluator(0);
  std::vector<int> seen = {dim->vehicle_to_class(0)};
  for (int v = 1; v < model.vehicles(); ++v) {
    const int cls = dim->vehicle_to_class(v);
    if (std::find(seen.begin(), seen.end(), cls) != seen.end()) continue;
    seen.push_back(cls);
    const auto& other = dim->GetUnaryTransitEvaluator(v);
    for (int64_t i = 0; i < model.Size(); ++i) {
      if (!model.IsStart(i) && other(i) != demand(i)) return false;
    }
  }
  const bool drops = FastIlsSlDrops(model, dim);
  if (drops) {
    for (int64_t i = 0; i < model.Size(); ++i) {
      if (!model.IsStart(i) && !model.IsPickup(i) && !model.IsDelivery(i) &&
          demand(i) > 0) {
        return false;
      }
    }
  }
  for (const auto& pair : model.GetPickupAndDeliveryPairs()) {
    for (const int64_t p : pair.pickup_alternatives) {
      if (demand(p) < 0) return false;
      for (const int64_t d : pair.delivery_alternatives) {
        const int64_t sum = CapAdd(demand(p), demand(d));
        if (sum < 0 || (drops && sum != 0)) return false;
      }
    }
  }
  return true;
}

}  // namespace
