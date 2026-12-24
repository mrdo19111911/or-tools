// Fragment of routing_ils.cc (textual include): [d25d] loading / unloading at
// the depot that the reloads of [d22c] refuse, as range dimensions of [d25b]:
// - unloads of a part of the load (slack max below the unloaded amount, unload
//   below a capacity), mandatory or paid unload visits, start loads, signed
//   demands without pairs;
// - start cumuls linked by "CumulVar(a, Start(v)) == CumulVar(b, Start(v)) + c"
//   (deliveries loaded at the depot + pickups).
// The model stays as it is: only the way the fast path stores it changes.
// Included right after routing_ils_fast_rg_model.inc.
namespace {

bool FastIlsReloadResetOk(const RoutingModel& model);  // reload_ok.inc

// Links between start cumuls of one vehicle: those the fast path enforces.
// Anything else must be refused by the reader of the user constraints.
bool FastIlsCqClaims(const RoutingModel& model, const FastIlsCumulLink& l) {
  return l.ia == l.ib && l.da != l.db && l.ia < model.Size() &&
         model.IsStart(l.ia) && std::abs(l.offset) <= kFastIlsRgMaxValue;
}

std::vector<FastIlsCumulLink> FastIlsCqLinks(const RoutingModel& model) {
  std::vector<FastIlsCumulLink> out;
  for (const FastIlsCumulLink& l : FastIlsCumulLinks(model)) {
    if (FastIlsCqClaims(model, l)) out.push_back(l);
  }
  return out;
}

// Unary dimension with a negative demand at some visit.
bool FastIlsCqNegative(const RoutingModel& model, const RoutingDimension* dim) {
  if (!dim->IsUnary()) return false;
  std::vector<int> seen;
  for (int v = 0; v < model.vehicles(); ++v) {
    const int cls = dim->vehicle_to_class(v);
    if (std::find(seen.begin(), seen.end(), cls) != seen.end()) continue;
    seen.push_back(cls);
    const auto& demand = dim->GetUnaryTransitEvaluator(v);
    if (demand == nullptr) return false;
    for (int64_t i = 0; i < model.Size(); ++i) {
      if (!model.IsStart(i) && demand(i) < 0) return true;
    }
  }
  return false;
}

// Opinion of the reload checks of [d22c] (nothing printed): 0 refused for a
// reason that matters to range dimensions too, 1 refused for one that does not,
// 2 accepted.
int FastIlsCqReloadOpinion(const RoutingModel& model) {
  static constexpr const char* kKnown[] = {
      "reload node that does not empty every capacity dimension",
      "reload with a start load on the capacity dimension",
      "partial reload (slack max below the unloaded amount)",
      "reload unload below a vehicle capacity",
      "reload node with an unsupported slack or cumul",
      "mandatory reload node",
      "reload node with a positive penalty",
      "reload node in a disjunction of several indices",  // see FastIlsCqOk
      "reload with disjunctions of several indices"};
  fastils_reload_quiet = true;
  fastils_reload_reason = "";
  const bool reset = FastIlsReloadResetOk(model);
  fastils_reload_quiet = false;
  if (reset) return 2;
  for (const char* const w : kKnown) {
    if (std::strcmp(w, fastils_reload_reason) == 0) return 1;
  }
  return 0;
}

// Range dimensions take every dimension with negative demands.
bool FastIlsCqReload(const RoutingModel& model, bool linked) {
  const int opinion = FastIlsCqReloadOpinion(model);
  if (opinion == 0 || (opinion == 2 && !linked)) return false;
  if (model.HasTypeRegulations()) return false;
  int count = 0;
  for (const RoutingDimension* dim : model.GetDimensions()) {
    if (!FastIlsCqNegative(model, dim)) continue;
    bool negative = false;
    if (!FastIlsRgDimOk(model, dim, &negative)) return false;
    ++count;
  }
  return count > 0 && count <= kFastIlsRgMaxDims;
}

// Transits that depend on the origin only, although not registered as unary.
bool FastIlsCqOriginOnly(const RoutingModel& model, const RoutingDimension* dim) {
  if (dim->IsUnary()) return true;
  const int64_t size = model.Size();
  for (int v = 0; v < model.vehicles(); ++v) {
    const auto& t = dim->transit_evaluator(v);
    const bool again = v > 0 && dim->vehicle_to_class(v) == dim->vehicle_to_class(0);
    for (int64_t i = 0; i < size; ++i) {
      if (model.IsStart(i) && i != model.Start(v)) continue;
      const int64_t x = t(i, model.End(v));
      if (again && i != model.Start(v)) continue;
      for (int64_t j = 0; j < size; ++j) {
        if (j != i && !model.IsStart(j) && t(i, j) != x) return false;
      }
    }
  }
  return true;
}

// Dimensions that must be range dimensions. Computed once per
// GetFastIlsDimensions.
std::vector<const RoutingDimension*> FastIlsCqDims(const RoutingModel& model) {
  const auto& dims = model.GetDimensions();
  std::vector<char> on(dims.size(), 0), neg(dims.size(), 0);
  bool linked = false, negative = false;
  for (const FastIlsCumulLink& l : FastIlsCqLinks(model)) {
    on[l.da] = on[l.db] = linked = true;
  }
  for (size_t d = 0; d < dims.size(); ++d) {
    neg[d] = FastIlsCqNegative(model, dims[d]);
    negative |= neg[d] != 0;
  }
  const bool reload = negative && FastIlsCqReload(model, linked);
  std::vector<const RoutingDimension*> out;
  for (size_t d = 0; d < dims.size(); ++d) {
    if (on[d] || (reload && neg[d])) out.push_back(dims[d]);
  }
  return out;
}

// GetFastIlsDimensions, before the other kinds of dimensions.
bool FastIlsCqTake(const RoutingModel& model, const RoutingDimension* dim,
                   FastIlsDimensions* dims) {
  bool negative = false;
  if (static_cast<int>(dims->rg.size()) >= kFastIlsRgMaxDims) {
    return FastIlsWhy("too many range dimensions");
  }
  if (!FastIlsRgDimOk(model, dim, &negative) || !FastIlsCqOriginOnly(model, dim)) {
    return FastIlsWhy("linked start cumuls or partial unloads on a dimension "
                      "with costs, breaks, precedences, gaps in its cumuls "
                      "or transits that depend on the arc");
  }
  dims->rg.push_back(dim);
  return true;
}

}  // namespace
