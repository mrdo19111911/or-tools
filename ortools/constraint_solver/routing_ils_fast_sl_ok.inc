// Fragment of routing_ils.cc (textual include, before
// routing_ils_fast_applicable.inc): [d25e] what a load dimension with loaded
// starts (routing_ils_fast_sl_model.inc) is not combined with.
namespace {

bool FastIlsSlOk(const RoutingModel& model, const FastIlsDimensions& dims) {
  const auto refuse = [](const char* what) {
    return FastIlsWhy((std::string("vehicles starting with a load: not "
                                   "combined with ") + what).c_str());
  };
  for (const RoutingDimension* dim : dims.capacity) {
    if (!FastIlsSlIs(model, dim)) continue;
    if (FastIlsTdimIsBase(model, dim)) return refuse("load-dependent transits");
    if (!FastIlsEnergyCosts(model).empty()) return refuse("energy costs");
    if (!model.GetResourceGroups().empty()) return refuse("resource groups");
    FastIlsLocks locks;
    const char* unused = nullptr;
    if (!FastIlsReadLocks(model, &locks, &unused) || locks.any) {
      return refuse("locks");
    }
    for (const auto& pair : model.GetPickupAndDeliveryPairs()) {
      if (pair.pickup_alternatives.size() != 1 ||
          pair.delivery_alternatives.size() != 1) {
        return refuse("pickup and delivery alternatives");
      }
    }
    for (const RoutingDimension* other : model.GetDimensions()) {
      for (int64_t i = 0; i < model.Size(); ++i) {
        if (!model.IsStart(i) && FastIlsReloadNode(model, other, i)) {
          return refuse("reloads");
        }
      }
    }
    if (!FastIlsSlDrops(model, dim)) continue;
    for (const RoutingDimension* other : dims.capacity) {
      if (other == dim) continue;
      const auto& demand = other->GetUnaryTransitEvaluator(0);
      for (int64_t i = 0; i < model.Size(); ++i) {
        if (!model.IsStart(i) && demand(i) < 0) {
          return refuse("negative demands on another dimension");
        }
      }
    }
  }
  return true;
}

}  // namespace
