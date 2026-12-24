// Fragment of routing_ils.cc (textual include): [d25c] what of the user
// constraints the search can check exactly (FastIlsUcOk). The search evaluates
// them on the routes, so every variable in them must be a function of the
// routes: NextVar, VehicleVar, ActiveVar, ActiveVehicleVar always; CumulVar on
// a dimension without slack, from a fixed start cumul, or with a free start
// when only differences between visits of one route are used.
namespace {

// Dimension d has no slack: 1 start cumuls fixed, 2 some start free, 0 no.
int FastIlsUcFixedDim(const RoutingModel& model, int d) {
  const RoutingDimension* const dim = model.GetDimensions()[d];
  if (dim->base_dimension() != nullptr || dim->HasBreakConstraints() ||
      dim->vehicle_to_cumul_dependent_class(0) != -1) {
    return 0;
  }
  int kind = 1;
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (dim->SlackVar(i)->Max() != 0 || dim->SlackVar(i)->Min() != 0) return 0;
    if (model.IsStart(i) && !dim->CumulVar(i)->Bound()) kind = 2;
  }
  return kind;
}

// a and b are always on the same route (both mandatory).
bool FastIlsUcTogether(const RoutingModel& model, int64_t a, int64_t b) {
  if (a == b) return true;
  const auto& same = model.GetSameVehicleIndicesOfIndex(a);
  if (std::find(same.begin(), same.end(), b) != same.end()) return true;
  for (const auto& p : model.GetPickupAndDeliveryPairs()) {
    if (p.pickup_alternatives.size() != 1 || p.delivery_alternatives.size() != 1) {
      continue;
    }
    const int64_t x = p.pickup_alternatives[0], y = p.delivery_alternatives[0];
    if ((x == a && y == b) || (x == b && y == a)) return true;
  }
  return false;
}

// Checks the cumuls below node id; `free_ok`: they are differences.
const char* FastIlsUcCumuls(const RoutingModel& model, const FastIlsUcModel& uc,
                            int id) {
  const FastIlsUcNode& x = uc.nodes[id];
  if (x.op == kUcSlack) return "SlackVar other than a pair of linked dimensions";
  if (x.op == kUcCum) {
    if (FastIlsUcFixedDim(model, x.dim) != 1) {
      return "CumulVar on a dimension with slack or a free start";
    }
    if (model.IsStart(x.a) || model.IsEnd(x.a)) return nullptr;
    // The cumul of an index left out is free in the CP model.
    if (FastIlsPenalty(model, x.a) >= 0) return "CumulVar of an optional index";
    return nullptr;
  }
  if (x.op != kUcLin) {
    for (const int y : x.kid) {
      if (const char* why = FastIlsUcCumuls(model, uc, y)) return why;
    }
    return nullptr;
  }
  std::map<int, std::pair<int64_t, int64_t>> free;  // dim -> sum, one index
  for (size_t i = 0; i < x.kid.size(); ++i) {
    const FastIlsUcNode& y = uc.nodes[x.kid[i]];
    if (y.op != kUcCum || FastIlsUcFixedDim(model, y.dim) != 2) {
      if (const char* why = FastIlsUcCumuls(model, uc, x.kid[i])) return why;
      continue;
    }
    if (model.IsStart(y.a) || model.IsEnd(y.a) || FastIlsPenalty(model, y.a) >= 0) {
      return "CumulVar of a route end or an optional index, free start";
    }
    auto [it, fresh] = free.insert({y.dim, {0, y.a}});
    if (!fresh && !FastIlsUcTogether(model, it->second.second, y.a)) {
      return "CumulVar of several routes on a dimension with a free start";
    }
    it->second.first += x.coef[i];
  }
  for (const auto& [d, sum] : free) {
    if (sum.first != 0) return "CumulVar on a dimension with a free start";
  }
  return nullptr;
}

// Largest arc cost given to an arc cut from the NextVar domains.
constexpr int64_t kFastIlsUcCutMax = int64_t{1} << 50;

bool FastIlsUcOk(const RoutingModel& model, const FastIlsDimensions& dims) {
  const auto uc = FastIlsUcGet(model);
  if (uc == nullptr || !uc->why.empty()) return FastIlsWhy("user constraints");
  if (!FastIlsCqLinksOk(model, dims)) return false;  // [d25m] cq_ok.inc
  const auto refuse = [](const std::string& why) {
    return FastIlsWhy(("user constraint: " + why).c_str());
  };
  const auto& all = model.GetDimensions();
  for (const FastIlsUcTwin& t : uc->twins) {
    const RoutingDimension* a = FastIlsUcTwinOf(model, all[t.b]);
    if (a == nullptr) a = FastIlsUcTwinOf(model, all[t.a]);
    if (a == nullptr) {
      return refuse("SlackVar(" + all[t.a]->name() + ") == SlackVar(" +
                    all[t.b]->name() + ") on dimensions that are not twins");
    }
    if (a != dims.time) return refuse("linked slacks not on the time dimension");
  }
  if (!uc->links.empty()) {
    const char* const why = FastIlsUcSpareWhy(model, *uc);
    if (why != nullptr) {
      return refuse(std::string("CumulVar linked to a free start, ") + why);
    }
    for (int64_t i = 0; i < model.Size(); ++i) {
      for (const RoutingDimension* dim : all) {
        if (!model.IsStart(i) && FastIlsReloadNode(model, dim, i)) {
          return refuse("not combined with reloads");
        }
      }
    }
  }
  int left = 0;  // constraints that no other part enforces (uc_claim_cq.inc)
  for (int t = 0; t < static_cast<int>(uc->tops.size()); ++t) {
    left += !FastIlsUcClaimed(model, *uc, t, &dims);
  }
  if (left == 0 && !uc->next_cut) return true;
  for (int t = 0; t < static_cast<int>(uc->tops.size()); ++t) {
    if (FastIlsUcClaimed(model, *uc, t, &dims)) continue;
    if (const char* why = FastIlsUcCumuls(model, *uc, uc->tops[t])) {
      return refuse(std::string(why) + ": " + uc->texts[t]);
    }
  }
  // Features whose moves do not go through the checks of the search.
  FastIlsLocks locks;
  const char* unused = nullptr;
  if (FastIlsReadLocks(model, &locks, &unused) && locks.any) {
    return refuse("not combined with locks");
  }
  for (int k = 0; k < model.GetNumberOfDisjunctions(); ++k) {
    if (FastIlsDisjMultiK(model, k)) {
      return refuse("not combined with disjunctions of several indices");
    }
  }
  if (!model.GetResourceGroups().empty()) {
    return refuse("not combined with resource groups");
  }
  if (!dims.rg.empty()) return refuse("not combined with range dimensions");
  FastIlsDockScan dock;
  if (!FastIlsDockScanModel(model, &dock) || dock.any) {
    return refuse("not combined with dock limits");
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i)) continue;
    if (model.GetSameActivityIndicesOfIndex(i).size() > 1) {
      return refuse("not combined with same-activity groups");
    }
    for (const RoutingDimension* dim : all) {
      if (FastIlsReloadNode(model, dim, i)) return refuse("not combined with reloads");
    }
  }
  for (const auto& p : model.GetPickupAndDeliveryPairs()) {
    if (p.pickup_alternatives.size() != 1 || p.delivery_alternatives.size() != 1) {
      return refuse("not combined with pickup and delivery alternatives");
    }
  }
  if (left > 0 && model.vehicles() > kFastIlsMaxMaskClasses) {
    return refuse("more than 64 vehicles");
  }
  if (!uc->next_cut) return true;
  // NextVar(i) without End(v) for some vehicles only: one arc matrix is shared
  // by vehicles with the same costs, refused.
  for (int64_t i = 0; i < model.Size(); ++i) {
    const IntVar* const next = model.NextVar(i);
    if (model.IsStart(i)) {
      const IntVar* const first = model.NextVar(model.Start(0));
      for (int64_t j = 0; j < model.Size(); ++j) {
        if (!model.IsStart(j) && next->Contains(j) != first->Contains(j)) {
          return refuse("NextVar(Start) domains that depend on the vehicle");
        }
      }
      continue;
    }
    for (int v = 1; v < model.vehicles(); ++v) {
      if (next->Contains(model.End(v)) != next->Contains(model.End(0))) {
        return refuse("NextVar domain with some route ends only");
      }
    }
  }
  return true;
}

}  // namespace
