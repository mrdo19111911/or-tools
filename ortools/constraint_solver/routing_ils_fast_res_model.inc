// Fragment of routing_ils.cc (textual include): [d22b] shared resources
// (RoutingModel::ResourceGroup, e.g. drivers with shifts) on the fast path:
// model checks (FastIlsResOk) and resource classes (FastIlsResClasses).
// Semantics (routing.h, routing_constraints.cc): a vehicle that needs a
// resource is used iff it holds exactly one resource of the group, two
// vehicles never hold the same one, a vehicle only holds allowed resources;
// a held resource bounds CumulVar(Start(v)) to [start.Min, start.Max] and
// CumulVar(End(v)) to [end.Min, end.Max] of its attributes on each affected
// dimension. Resources have no cost of their own.
// Accepted: one group; attributes on the time dimension of the fast path
// (plain windows, no time cost, break, span bound or pair time rule) or
// attributes that bound nothing; at most kFastIlsResMaxClasses classes.
namespace {

constexpr int kFastIlsResMaxClasses = 12;
constexpr int64_t kFastIlsResInf = std::numeric_limits<int64_t>::max() / 4;

// Resources with the same (clamped) time attributes and the same vehicles
// allowed to hold them.
struct FastIlsResClass {
  int64_t s_lo = -kFastIlsResInf, s_hi = kFastIlsResInf;
  int64_t e_lo = -kFastIlsResInf, e_hi = kFastIlsResInf;
  std::vector<char> veh;  // per vehicle: may hold resources of the class
  std::vector<int> res;   // resource indices
};

inline int64_t FastIlsResClamp(int64_t x) {
  return std::max(-kFastIlsResInf, std::min(kFastIlsResInf, x));
}

// True if the attributes of `dim` bound no cumul of a route start or end.
inline bool FastIlsResTrivial(const RoutingDimension* dim, const Domain& s,
                              const Domain& e) {
  int64_t cap = 0;
  for (const int64_t c : dim->vehicle_capacities()) cap = std::max(cap, c);
  return s.Min() <= 0 && s.Max() >= cap && e.Min() <= 0 && e.Max() >= cap;
}

// Classes of the resources of group 0 (time: the time dimension of the
// fast path or nullptr). False (with `why`) if an attribute bounds another
// dimension.
inline bool FastIlsResClasses(const RoutingModel& model,
                              const RoutingDimension* time,
                              std::vector<FastIlsResClass>* out,
                              const char** why) {
  out->clear();
  const RoutingModel::ResourceGroup& g = *model.GetResourceGroups()[0];
  const int nv = model.vehicles();
  for (int r = 0; r < g.Size(); ++r) {
    const RoutingModel::ResourceGroup::Resource& res = g.GetResource(r);
    FastIlsResClass k;
    for (const RoutingDimension* dim : model.GetDimensions()) {
      if (!g.GetAffectedDimensionIndices().contains(dim->index())) continue;
      const auto& a = res.GetDimensionAttributes(dim->index());
      if (FastIlsResTrivial(dim, a.start_domain(), a.end_domain())) continue;
      if (dim != time) {
        *why = "resources: attributes on a dimension other than time";
        return false;
      }
      k.s_lo = FastIlsResClamp(a.start_domain().Min());
      k.s_hi = FastIlsResClamp(a.start_domain().Max());
      k.e_lo = FastIlsResClamp(a.end_domain().Min());
      k.e_hi = FastIlsResClamp(a.end_domain().Max());
    }
    k.veh.assign(nv, 0);
    for (int v = 0; v < nv; ++v) {
      k.veh[v] = g.VehicleRequiresAResource(v) &&
                 g.IsResourceAllowedForVehicle(r, v);
    }
    int found = -1;
    for (int c = 0; c < static_cast<int>(out->size()) && found < 0; ++c) {
      const FastIlsResClass& o = (*out)[c];
      if (o.s_lo == k.s_lo && o.s_hi == k.s_hi && o.e_lo == k.e_lo &&
          o.e_hi == k.e_hi && o.veh == k.veh) {
        found = c;
      }
    }
    if (found < 0) {
      if (static_cast<int>(out->size()) >= kFastIlsResMaxClasses) {
        *why = "resources: too many resource classes";
        return false;
      }
      found = out->size();
      out->push_back(std::move(k));
    }
    (*out)[found].res.push_back(r);
  }
  return true;
}

// True if some class bounds the time dimension.
inline bool FastIlsResTimed(const std::vector<FastIlsResClass>& cls) {
  for (const FastIlsResClass& k : cls) {
    if (k.s_lo > -kFastIlsResInf || k.s_hi < kFastIlsResInf ||
        k.e_lo > -kFastIlsResInf || k.e_hi < kFastIlsResInf) {
      return true;
    }
  }
  return false;
}

// What the per-route check of the fast path (earliest departure, waiting
// allowed) does not cover on a time dimension bounded by resources.
inline const char* FastIlsResTimeWhy(const RoutingModel& model,
                                     const RoutingDimension* dim) {
  if (dim->HasBreakConstraints()) return "resources with breaks";
  if (dim->global_span_cost_coefficient() > 0 ||
      dim->HasSoftSpanUpperBounds() ||
      dim->HasQuadraticCostSoftSpanUpperBounds()) {
    return "resources with time costs";
  }
  if (dim->HasPickupToDeliveryLimits() || !dim->GetNodePrecedences().empty()) {
    return "resources with pair time rules";
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (dim->GetSpanCostCoefficientForVehicle(v) > 0 ||
        dim->GetSlackCostCoefficientForVehicle(v) > 0) {
      return "resources with time costs";
    }
    if (dim->GetSpanUpperBoundForVehicle(v) < dim->vehicle_capacities()[v]) {
      return "resources with a span upper bound";
    }
  }
  for (int64_t i = 0; i < model.Size() + model.vehicles(); ++i) {
    if (dim->HasCumulVarSoftUpperBound(i) || dim->HasCumulVarSoftLowerBound(i) ||
        dim->HasCumulVarPiecewiseLinearCost(i)) {
      return "resources with time costs";
    }
    const IntVar* const cumul = dim->CumulVar(i);
    if (cumul->Max() - cumul->Min() + 1 != static_cast<int64_t>(cumul->Size())) {
      return "resources with multi-interval windows";
    }
  }
  return nullptr;
}

// [d22b] FastIlsIsApplicable part: resource groups handled by the fast path.
bool FastIlsResOk(const RoutingModel& model) {
  const auto& groups = model.GetResourceGroups();
  if (groups.empty()) return true;
  if (groups.size() > 1) return FastIlsWhy("resources: several resource groups");
  const RoutingModel::ResourceGroup& g = *groups[0];
  if (g.GetVehiclesRequiringAResource().empty()) return true;  // harmless
  if (g.Size() == 0) {
    return FastIlsWhy("resources: vehicles need a resource but the group has none");
  }
  FastIlsDimensions dims;
  if (!GetFastIlsDimensions(model, &dims)) return true;  // refused later
  std::vector<FastIlsResClass> cls;
  const char* why = nullptr;
  if (!FastIlsResClasses(model, dims.time, &cls, &why)) return FastIlsWhy(why);
  if (FastIlsResTimed(cls)) {
    why = FastIlsResTimeWhy(model, dims.time);
    if (why != nullptr) return FastIlsWhy(why);
  }
  return true;
}

}  // namespace
