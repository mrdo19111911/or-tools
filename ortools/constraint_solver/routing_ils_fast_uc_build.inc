// Fragment of routing_ils.cc (textual include): [d25c] FastIlsBuildUc: user
// constraints accepted by FastIlsUcOk into FastIlsData::uc (local ids), arcs
// cut from the NextVar domains into the arc costs.
namespace {

// Arcs that a NextVar domain forbids cost more than any solution.
bool FastIlsUcCutArcs(const RoutingModel& model, FastIlsData* d) {
  const int n = d->m + 1;
  const size_t nn = static_cast<size_t>(n) * n;
  int64_t big = int64_t{1} << 44;
  int64_t sum = 1;
  for (int a = 0; a < n; ++a) {
    int64_t top = std::max<int64_t>(0, d->penalty[a]);
    for (int cc = 0; cc < d->num_cost_classes; ++cc) {
      const int64_t* row = d->dist.data() + nn * cc + static_cast<size_t>(a) * n;
      top = std::max(top, *std::max_element(row, row + n));
    }
    sum = CapAdd(sum, a == 0 ? CapProd(top, d->num_vehicles) : top);
  }
  for (const int64_t f : d->fixed) sum = CapAdd(sum, std::abs(f));
  big = std::max(big, sum);
  if (big > kFastIlsUcCutMax) return false;
  for (int a = 0; a < n; ++a) {
    const IntVar* const next =
        model.NextVar(a == 0 ? model.Start(0) : d->local_to_index[a]);
    for (int b = 0; b < n; ++b) {
      if (a == b) continue;
      if (next->Contains(b == 0 ? model.End(0) : d->local_to_index[b])) continue;
      for (int cc = 0; cc < d->num_cost_classes; ++cc) {
        d->dist[nn * cc + static_cast<size_t>(a) * n + b] = big;
      }
    }
  }
  return true;
}

void FastIlsBuildUc(const RoutingModel& model, FastIlsData* d) {
  const auto uc = FastIlsUcGet(model);
  if (uc == nullptr || !d->valid) return;
  if (uc->next_cut && !FastIlsUcCutArcs(model, d)) {
    d->valid = false;
    return;
  }
  if (!uc->links.empty()) {
    const size_t num = d->num_vehicles;
    d->uc.ban.assign(num, 0);
    for (const FastIlsUcStartLink& l : uc->links) d->uc.ban[l.vehicle] = 1;
    if (!d->has_allowed) d->allowed.assign(num * (d->m + 1), 1);
    d->has_allowed = true;
    for (size_t i = num; i < d->allowed.size(); ++i) {
      if (d->uc.ban[i % num]) d->allowed[i] = 0;
    }
  }
  std::vector<int> tops;  // without those that another part enforces
  for (int t = 0; t < static_cast<int>(uc->tops.size()); ++t) {
    if (!FastIlsUcClaimed(model, *uc, t, nullptr)) tops.push_back(uc->tops[t]);
  }
  if (tops.empty()) return;
  FastIlsUc& u = d->uc;
  const int nv = d->num_vehicles;
  const int n = d->m + 1;
  u.on = true;
  u.nodes = uc->nodes;
  u.tops = tops;
  u.index_of = d->local_to_index;
  for (int v = 0; v < nv; ++v) u.end_of.push_back(model.End(v));
  const std::vector<int64_t> customers(d->local_to_index.begin() + 1,
                                       d->local_to_index.end());
  std::map<int, int> dim_of;  // model dimension -> position in u
  const auto use_dim = [&](int md) -> int {
    const auto [it, fresh] = dim_of.insert({md, u.num_dims});
    if (!fresh) return it->second;
    ++u.num_dims;
    const RoutingDimension* const dim = model.GetDimensions()[md];
    std::vector<int> group, rep, keys;
    u.arc.emplace_back();
    u.cls.emplace_back(nv, 0);
    if (!FastIlsGroupVehicles(model, customers, FastIlsTransitKey(dim),
                              FastIlsTransitFn(dim), true, &group, &rep, &keys)) {
      d->valid = false;
    } else {
      FastIlsBuildMatrices(model, d->local_to_index, group, rep, keys,
                           FastIlsTransitFn(dim), true, &u.arc.back(),
                           &u.cls.back());
    }
    u.first.emplace_back();
    u.cap.emplace_back();
    for (int v = 0; v < nv; ++v) {
      const IntVar* const start = dim->CumulVar(model.Start(v));
      u.first.back().push_back(start->Bound() ? start->Min() : 0);
      u.cap.back().push_back(dim->CumulVar(model.End(v))->Max());
    }
    u.load.emplace_back();
    if (dim->IsUnary()) {
      u.load.back().assign(n, 0);
      for (int c = 1; c < n; ++c) {
        u.load.back()[c] = dim->GetUnaryTransitEvaluator(0)(d->local_to_index[c]);
      }
    }
    return it->second;
  };
  // Atoms on local ids.
  std::vector<char> seen(u.nodes.size(), 0);
  std::function<void(int)> visit = [&](int id) {
    if (seen[id]) return;
    seen[id] = 1;
    FastIlsUcNode& x = u.nodes[id];
    for (const int y : x.kid) visit(y);
    if (x.op == kUcLin && x.ends) x.dim = use_dim(x.dim);
    if (!x.Atom()) return;
    if (x.op == kUcCum) {
      const RoutingDimension* const dim = model.GetDimensions()[x.dim];
      if (dim->CumulVar(x.a)->Bound() && model.IsStart(x.a)) {
        x.k = dim->CumulVar(x.a)->Min();
        x.op = kUcConst;
        return;
      }
      x.dim = use_dim(x.dim);
    }
    if (x.op == kUcUsed || model.IsStart(x.a) || model.IsEnd(x.a)) {
      x.a = -1 - (x.op == kUcUsed ? x.a : model.VehicleIndex(x.a));
      return;
    }
    const int c = d->index_to_local[x.a];
    if (c > 0) {
      x.a = c;
      return;
    }
    if (x.op == kUcCum) d->valid = false;  // mandatory (FastIlsUcOk)
    x.k = x.op == kUcAct ? 0 : x.op == kUcVeh ? -1 : x.a;  // left out
    x.op = kUcConst;
  };
  // Enclosing ranges of the tails of the sums, for the early stop.
  const auto any = [nv](const FastIlsUcNode& x) -> FastIlsUcRange {
    if (x.op == kUcAct || x.op == kUcUsed) return {0, 1};
    if (x.op == kUcVeh) return {-1, nv - 1};
    return {kFastIlsUcMin / 4, kFastIlsUcMax / 4};
  };
  const auto fill_rest = [&](FastIlsUcNode& x) {
    if (x.op != kUcLin || x.ends) return;
    x.rest.resize(x.kid.size());
    FastIlsUcRange r{x.k, x.k};
    for (int i = static_cast<int>(x.kid.size()) - 1; i >= 0; --i) {
      x.rest[i] = r;
      const FastIlsUcRange y = FastIlsUcScale(
          FastIlsUcEval(u.nodes, x.kid[i], any,
                        [](const FastIlsUcNode&) { return kFastIlsUcMax; }),
          x.coef[i]);
      r = {CapAdd(r.lo, y.lo), CapAdd(r.hi, y.hi)};
    }
  };
  // Vehicles are interchangeable for "same vehicle" / "other vehicle" tops.
  const auto pure = [&u](int id) {
    const FastIlsUcNode& in = u.nodes[id];
    if (in.op != kUcIn) return false;
    const FastIlsUcNode& x = u.nodes[in.kid[0]];
    return x.op == kUcLin && x.k == 0 && x.kid.size() == 2 &&
           x.coef[0] == -x.coef[1] && u.nodes[x.kid[0]].op == kUcVeh &&
           u.nodes[x.kid[1]].op == kUcVeh &&
           std::all_of(in.in.begin(), in.in.end(), [](const FastIlsUcRange& r) {
             const auto zero_or_open = [](int64_t b) {
               return std::abs(b) <= 1 || b == kFastIlsUcMin || b == kFastIlsUcMax;
             };
             return zero_or_open(r.lo) && zero_or_open(r.hi);
           }) && in.in.front().lo == -in.in.back().hi;
  };
  u.of_visit.assign(n, {});
  u.order_of_visit.assign(n, {});
  u.of_vehicle.assign(nv, {});
  u.by_gap.assign(u.tops.size(), 0);
  for (int t = 0; t < static_cast<int>(u.tops.size()); ++t) {
    visit(u.tops[t]);
    const bool same = pure(u.tops[t]);
    bool ends = false;
    std::set<int> visits, order, vehicles;
    std::function<void(int)> walk = [&](int id) {
      const FastIlsUcNode& x = u.nodes[id];
      ends |= x.op == kUcLin && x.ends;
      for (const int y : x.kid) walk(y);
      if (!x.Atom()) return;
      u.next |= x.op == kUcNext;
      if (x.a < 0) {
        vehicles.insert(-1 - x.a);
        u.distinct = true;
        u.by_gap[t] |= x.op == kUcNext || (x.op == kUcCum && u.load[x.dim].empty());
        return;
      }
      visits.insert(x.a);
      u.distinct |= x.op == kUcNext || (x.op == kUcVeh && !same);
      if (x.op == kUcCum || x.op == kUcNext) {
        order.insert(x.a);
        u.by_gap[t] = 1;
      }
    };
    walk(u.tops[t]);
    for (const int c : visits) u.of_visit[c].push_back(t);
    for (const int c : order) u.order_of_visit[c].push_back(t);
    for (const int v : vehicles) u.of_vehicle[v].push_back(t);
    if (ends || !vehicles.empty()) u.end_sums.push_back(t);
  }
  for (FastIlsUcNode& x : u.nodes) fill_rest(x);
}

}  // namespace
