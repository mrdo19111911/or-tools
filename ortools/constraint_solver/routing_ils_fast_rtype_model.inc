// Fragment of routing_ils.cc (textual include): [d23a] visit types beyond the
// old masks (data: routing_ils_fast_rtype_data.inc). FastIlsRtAccept: the
// model-level checks (FastIlsApplicable, when FastIlsTypeMasks refused the
// model). FastIlsRtTables: the per-type tables.
namespace {

// Model-level twin of FastIlsRtCombos (build): the features not combined with
// the visit types yet, so that FastIlsIsApplicable already says no. Locks are
// only seen at build time (FastIlsRtCombos refuses them there).
const char* FastIlsRtModelCombos(const RoutingModel& model) {
  for (const auto& g : model.GetResourceGroups()) {
    if (!g->GetVehiclesRequiringAResource().empty()) return "resource groups";
  }
  for (int k = 0; k < model.GetNumberOfDisjunctions(); ++k) {
    if (FastIlsDisjPdAltK(model, k)) return "pickup and delivery alternatives";
    if (FastIlsDisjMultiK(model, k)) return "multi-visit disjunctions";
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i)) continue;
    if (FastIlsReloadCand(model, i)) return "reloads (negative unary demands)";
    if (model.GetSameVehicleIndicesOfIndex(i).size() > 1 &&
        !model.IsPickup(i) && !model.IsDelivery(i)) {
      return "same-vehicle groups";
    }
    const int t = model.GetVisitType(i);
    if (t < 0 ||
        model.GetVisitTypePolicy(i) ==
            RoutingModel::ADDED_TYPE_REMOVED_FROM_VEHICLE ||
        !model.GetHardTypeIncompatibilitiesOfType(t).contains(t)) {
      continue;
    }
    bool optional = model.ActiveVar(i)->Max() == 0;
    for (const auto dj : model.GetDisjunctionIndices(i)) {
      optional |= model.GetDisjunctionPenalty(dj) >= 0;
    }
    if (!optional) {
      return "mandatory visit of a type hard incompatible with itself";
    }
  }
  return nullptr;
}

// The model's types are taken iff no route start has a visit type (the
// checkers scan the start too; the end is not scanned), there are at most
// kFastIlsRtMaxTypes types and FastIlsRtModelCombos finds nothing.
bool FastIlsRtAccept(const RoutingModel& model) {
  if (!model.HasTypeRegulations()) return true;
  if (model.GetNumberOfVisitTypes() > kFastIlsRtMaxTypes) {
    return FastIlsWhy("visit types: more than 4096 types");
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (model.GetVisitType(model.Start(v)) >= 0) {
      return FastIlsWhy("visit types: start of a route with a visit type");
    }
  }
  if (const char* why = FastIlsRtModelCombos(model)) {
    FastIlsNote("visit types with", why);  // [d25a]
    if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
      fprintf(stderr, "fastils: visit types with %s\n", why);
    }
    return false;
  }
  return true;
}

void FastIlsRtAltsOf(
    const RoutingModel& model, int nt, int w,
    const std::vector<absl::flat_hash_set<int>>& (RoutingModel::*get)(int)
        const,
    FastIlsRtAlts* a) {
  a->beg.assign(1, 0);
  a->bits.clear();
  for (int t = 0; t < nt; ++t) {
    for (const absl::flat_hash_set<int>& s : (model.*get)(t)) {
      const size_t at = a->bits.size();
      a->bits.resize(at + w, 0);
      // A type out of range is never on a vehicle: left out of the set.
      for (const int u : s) {
        if (u >= 0 && u < nt) FastIlsRtSet(a->bits.data() + at, u);
      }
    }
    a->beg.push_back(a->bits.size() / w);
  }
}

// Insertion order level of each type: 0 without requirement, else 1 + the
// largest over its sets of the smallest level of the set (capped: cycles).
void FastIlsRtLevels(FastIlsRtData* r) {
  const int nt = r->nt;
  const int w = r->w;
  r->level.assign(nt, 0);
  const FastIlsRtAlts* kinds[3] = {&r->add, &r->rem, &r->sv};
  for (int round = 0; round < 32; ++round) {
    bool changed = false;
    for (int t = 0; t < nt; ++t) {
      int lv = 0;
      for (const FastIlsRtAlts* a : kinds) {
        for (int j = a->Begin(t); j < a->End(t); ++j) {
          const uint64_t* s = a->Set(j, w);
          int lo = 1 << 20;
          for (int k = 0; k < w; ++k) {
            for (uint64_t x = s[k]; x != 0; x &= x - 1) {
              int b = 0;
              for (uint64_t y = x & (~x + 1); y > 1; y >>= 1) ++b;
              const int u = k * 64 + b;
              if (u != t) lo = std::min(lo, r->level[u]);
            }
          }
          if (lo == (1 << 20)) lo = 0;
          lv = std::max(lv, std::min(lo + 1, 64));
        }
      }
      if (lv != r->level[t]) {
        r->level[t] = lv;
        changed = true;
      }
    }
    if (!changed) break;
  }
}

void FastIlsRtTables(const RoutingModel& model, FastIlsRtData* r) {
  const int nt = std::max(model.GetNumberOfVisitTypes(), 0);
  const int w = std::max(1, (nt + 63) / 64);
  r->nt = nt;
  r->w = w;
  r->hard.assign(static_cast<size_t>(nt) * w, 0);
  r->temp.assign(static_cast<size_t>(nt) * w, 0);
  r->self_hard.assign(nt, 0);
  for (int t = 0; t < nt; ++t) {
    for (const int u : model.GetHardTypeIncompatibilitiesOfType(t)) {
      if (u < 0 || u >= nt) continue;
      FastIlsRtSet(&r->hard[static_cast<size_t>(t) * w], u);
      FastIlsRtSet(&r->hard[static_cast<size_t>(u) * w], t);
      if (u == t) r->self_hard[t] = 1;
    }
    for (const int u : model.GetTemporalTypeIncompatibilitiesOfType(t)) {
      if (u >= 0 && u < nt) FastIlsRtSet(&r->temp[static_cast<size_t>(t) * w], u);
    }
  }
  FastIlsRtAltsOf(model, nt, w,
                  &RoutingModel::GetRequiredTypeAlternativesWhenAddingType,
                  &r->add);
  FastIlsRtAltsOf(model, nt, w,
                  &RoutingModel::GetRequiredTypeAlternativesWhenRemovingType,
                  &r->rem);
  FastIlsRtAltsOf(model, nt, w,
                  &RoutingModel::GetSameVehicleRequiredTypeAlternativesOfType,
                  &r->sv);
  FastIlsRtLevels(r);
}

}  // namespace
