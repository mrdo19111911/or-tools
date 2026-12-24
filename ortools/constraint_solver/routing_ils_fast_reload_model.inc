// Fragment of routing_ils.cc (textual include): [d22c] reload nodes (several
// trips per vehicle, model of samples/cvrp_reload.py): depot copies r that
// empty a unary capacity dimension. Included before dim_kinds.inc (the
// dimension checks accept the slack of such nodes); the model-level checks
// are FastIlsReloadOk (routing_ils_fast_reload_ok.inc).
namespace {

// "fastils: reload: <why>" (ORT_ILS_FAST_WHY), false.
bool FastIlsReloadWhy(const char* why) {
  if (fastils_reload_quiet) {  // [d25d] FastIlsCqReload
    fastils_reload_reason = why;
    return false;
  }
  FastIlsNote("reload", why);  // [d25a]
  if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: reload: %s\n", why);
  }
  return false;
}

// Largest vehicle capacity of dim.
int64_t FastIlsReloadQmax(const RoutingModel& model,
                          const RoutingDimension* dim) {
  int64_t q = 0;
  for (int v = 0; v < model.vehicles(); ++v) {
    q = std::max(q, dim->vehicle_capacities()[v]);
  }
  return q;
}

// True if index i "empties" the unary dimension dim: demand d < 0, the same
// for every vehicle, d <= -(largest capacity), slack in [0, >= -d] and a
// contiguous cumul range containing [0, largest capacity]. Arriving with a
// load L in [0, Q], the slack -d - L brings the next cumul to 0, any load
// after it is feasible: the trips of a route are independent.
bool FastIlsReloadNode(const RoutingModel& model, const RoutingDimension* dim,
                       int64_t i) {
  if (!dim->IsUnary() || i < 0 || i >= model.Size() || model.IsStart(i)) {
    return false;
  }
  if (model.IsPickup(i) || model.IsDelivery(i)) return false;
  const auto& ev0 = dim->GetUnaryTransitEvaluator(0);
  if (ev0 == nullptr) return false;
  const int64_t d = ev0(i);
  if (d >= 0) return false;
  for (int v = 1; v < model.vehicles(); ++v) {
    const auto& ev = dim->GetUnaryTransitEvaluator(v);
    if (ev == nullptr || ev(i) != d) return false;
  }
  const int64_t q = FastIlsReloadQmax(model, dim);
  if (CapAdd(d, q) > 0) return false;
  const IntVar* s = dim->SlackVar(i);
  if (s->Min() != 0 || s->Max() < -d) return false;
  const IntVar* cu = dim->CumulVar(i);
  if (cu->Min() > 0 || cu->Max() < q) return false;
  return cu->Size() == static_cast<uint64_t>(cu->Max() - cu->Min() + 1);
}

// True if some index of the model is a reload candidate (negative demand of
// a unary dimension outside pickup & delivery pairs).
bool FastIlsReloadCand(const RoutingModel& model, int64_t i) {
  if (i < 0 || i >= model.Size() || model.IsStart(i)) return false;
  if (model.IsPickup(i) || model.IsDelivery(i)) return false;
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (!dim->IsUnary() || dim->GetUnaryTransitEvaluator(0) == nullptr) {
      continue;
    }
    if (dim->GetUnaryTransitEvaluator(0)(i) < 0 &&
        (dim->SlackVar(i)->Max() != 0 || !FastIlsSlIs(model, dim))) return true;  // [d25e]
  }
  return false;
}

// [d22c] Reason for a path precedence tail -> head that is not pickup ->
// delivery (FastIlsIsApplicable): End(v) <= Start(w) chains virtual vehicles
// into one vehicle doing several trips.
const char* FastIlsPrecWhy(const RoutingModel& model, int64_t tail,
                           int64_t head) {
  if (tail >= model.Size() && head >= 0 && head < model.Size() &&
      model.IsEnd(tail) && model.IsStart(head)) {
    return "trips chained by End <= Start cumul constraints (several trips "
           "per vehicle): model reloads with depot copies (cvrp_reload)";
  }
  return "path precedence other than pickup -> delivery";
}

}  // namespace
