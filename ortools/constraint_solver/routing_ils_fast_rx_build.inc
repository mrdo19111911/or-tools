// Fragment of routing_ils.cc (textual include): [d25g] builds FastIlsRx from a
// model (FastIlsRxBuild) and decides whether this path takes it (FastIlsRxTake).
namespace {

using FastIlsRxArcFn = std::function<int64_t(int, int, int)>;  // v, from, to

// Matrices of f, one per key(v); rows of the starts and columns of the ends
// belong to one vehicle each. False if a value is out of range.
bool FastIlsRxMatrices(const FastIlsRx& d, const std::function<int(int)>& key,
                       const FastIlsRxArcFn& f, std::vector<int>* cls,
                       std::vector<std::vector<int64_t>>* mats, int64_t* cells) {
  std::map<int, int> of;
  std::vector<char> visit(d.n, 0);
  for (const int i : d.visits) visit[i] = 1;
  const size_t n = d.n;
  cls->assign(d.nv, 0);
  bool ok = true;
  for (int v = 0; v < d.nv; ++v) {
    const auto [it, fresh] = of.insert({key(v), static_cast<int>(mats->size())});
    (*cls)[v] = it->second;
    if (fresh) {
      *cells += static_cast<int64_t>(n * n);
      if (*cells > kFastIlsRxMaxCells) return false;
      mats->emplace_back(n * n, 0);
    }
    std::vector<int64_t>& m = mats->back();
    std::vector<int64_t>& mv = fresh ? m : (*mats)[it->second];
    const auto put = [&](int a, int b) {
      const int64_t x = f(v, a, b);
      ok &= x <= kFastIlsRxMaxValue && x >= -kFastIlsRxMaxValue;
      mv[a * n + b] = x;
    };
    if (fresh) {
      for (const int a : d.visits) {
        for (const int b : d.visits) {
          if (a != b) put(a, b);
        }
      }
    }
    for (const int a : d.visits) {
      put(d.start[v], a);
      put(a, d.end[v]);
    }
    put(d.start[v], d.end[v]);
  }
  return ok;
}

std::string FastIlsRxBuildDim(const RoutingModel& model, int k, FastIlsRx* d,
                              FastIlsRxDim* out, int64_t* cells) {
  const RoutingDimension* const dim = model.GetDimensions()[k];
  out->dim = k;
  out->cap = dim->vehicle_capacities();
  for (int i = 0; i < d->n; ++i) {
    const IntVar* const c = dim->CumulVar(i);
    out->lo.push_back(std::max<int64_t>(0, c->Min()));
    out->hi.push_back(std::min(c->Max(), kFastIlsRxInf));
    if (i >= d->size) continue;
    out->s0.push_back(dim->SlackVar(i)->Min());
    out->s1.push_back(std::min(dim->SlackVar(i)->Max(), kFastIlsRxInf));
  }
  if (!FastIlsRxMatrices(
          *d, [dim](int v) { return dim->vehicle_to_class(v); },
          [dim](int v, int a, int b) { return dim->transit_evaluator(v)(a, b); },
          &out->cls, &out->mat, cells)) {
    return "transits too large";
  }
  return "";
}

std::string FastIlsRxBuildBreaks(const RoutingModel& model, const FastIlsRx& d,
                                 FastIlsRxChain* c) {
  const RoutingDimension* const dim = model.GetDimensions()[c->t.dim];
  c->brk_of.assign(d.nv, -1);
  if (!dim->HasBreakConstraints()) return "";
  for (int v = 0; v < d.nv; ++v) {
    FastIlsBreaks b;
    int why = 0;
    if (!FastIlsBreaksOfVehicle(model, dim, v, &b, &why)) return "breaks of this kind";
    if (b.xlim >= 0) return "interbreak rules";
    if (b.Empty()) continue;
    for (const int64_t x : b.dur) {
      if (x <= 0) return "break without duration";
    }
    b.svc.assign(d.n, 0);
    const int ev = dim->GetPreTravelEvaluatorOfVehicle(v);
    if (ev >= 0) {  // visit transits: of the "from" index only
      const auto& cb = model.TransitCallback(ev);
      for (int i = 0; i < d.size; ++i) {
        b.svc[i] = cb(i, d.end[v]);
        if (b.svc[i] < 0 || b.svc[i] > kFastIlsRxMaxValue) return "visit transits";
        for (const int j : d.visits) {
          if (j != i && cb(i, j) != b.svc[i]) return "visit transits depending on the next visit";
        }
      }
      // A visit longer than its transit may end after the next one: CP then
      // depends on the order of its propagations (routing_breaks.cc).
      const auto longer = [&](int i, int j) { return b.svc[i] > c->t.Transit(d.n, v, i, j); };
      bool bad = longer(d.start[v], d.end[v]);
      for (const int i : d.visits) {
        bad |= longer(d.start[v], i) || longer(i, d.end[v]);
        for (const int j : d.visits) bad |= i != j && longer(i, j);
      }
      if (bad) return "visit transits longer than transits";
    }
    for (int k = 0; k < static_cast<int>(c->brk.size()) && c->brk_of[v] < 0; ++k) {
      if (c->brk[k].SameAs(b)) c->brk_of[v] = k;
    }
    if (c->brk_of[v] >= 0) continue;
    c->brk_of[v] = c->brk.size();
    b.Build();
    c->brk.push_back(b);
  }
  return "";
}

std::string FastIlsRxBuildChains(const RoutingModel& model, const FastIlsUcModel& uc,
                                 FastIlsRx* d, int64_t* cells) {
  const auto& dims = model.GetDimensions();
  const int num = dims.size();
  std::vector<int> other(num, -1);
  for (const FastIlsUcTwin& t : uc.twins) {
    if (t.a == t.b) continue;
    if ((other[t.a] >= 0 && other[t.a] != t.b) || (other[t.b] >= 0 && other[t.b] != t.a)) {
      return "slacks linked between more than two dimensions";
    }
    other[t.a] = t.b;
    other[t.b] = t.a;
  }
  d->dim_chain.assign(num, {-1, false});
  for (int k = 0; k < num; ++k) {
    const std::string why = FastIlsRxDimWhy(model, dims[k], other[k] >= 0);
    if (!why.empty()) return why + " on " + dims[k]->name();
    if (d->dim_chain[k].first >= 0) continue;
    const int o = other[k];
    const bool swap = o >= 0 && dims[o]->HasBreakConstraints();
    if (swap && dims[k]->HasBreakConstraints()) return "breaks on two linked dimensions";
    FastIlsRxChain c;
    const int main = swap ? o : k, twin = swap ? k : o;
    std::string bad = FastIlsRxBuildDim(model, main, d, &c.t, cells);
    d->dim_chain[main] = {static_cast<int>(d->chains.size()), false};
    if (bad.empty()) bad = FastIlsRxBuildBreaks(model, *d, &c);
    if (bad.empty() && twin >= 0) {
      bad = FastIlsRxBuildDim(model, twin, d, &c.y, cells);
      d->dim_chain[twin] = {static_cast<int>(d->chains.size()), true};
      c.linked.assign(d->size, 0);
      for (const FastIlsUcTwin& t : uc.twins) {
        if (t.a == main || t.b == main) c.linked[t.i] = 1;
      }
    }
    if (!bad.empty()) return bad + " on " + dims[main]->name();
    const RoutingDimension* const dim = dims[main];
    // One vehicle: CP costs the transits of the route, slacks included.
    const int64_t g = dim->global_span_cost_coefficient();
    c.gspan = d->nv > 1 ? g : 0;
    const int64_t g1 = d->nv > 1 ? 0 : g;
    bool any = false;
    for (int v = 0; v < d->nv; ++v) {
      const int64_t w = dim->GetSpanCostCoefficientForVehicle(v) +
                        dim->GetSlackCostCoefficientForVehicle(v);
      c.wage.push_back(w + g1);
      c.per_transit.push_back(-w);  // the arc costs have span coef x transits
      any |= w + g1 != 0;
      c.span_ub.push_back(dim->GetSpanUpperBoundForVehicle(v));
      c.clock |= c.span_ub[v] < c.t.cap[v];
    }
    if (!any) c.wage.clear(), c.per_transit.clear();
    c.clock |= c.Costs();
    d->chains.push_back(std::move(c));
  }
  return "";
}

std::string FastIlsRxBuildRules(const RoutingModel& model, FastIlsRx* d);

double FastIlsRxCostBound(const FastIlsRx& d);  // routing_ils_fast_rx_rules.inc

// Empty string: *d is complete.
std::string FastIlsRxBuild(const RoutingModel& model,
                           const std::shared_ptr<const FastIlsUcModel>& uc,
                           FastIlsRx* d) {
  std::string why = FastIlsRxModelWhy(model, *uc);
  if (!why.empty()) return why;
  d->uc = uc;
  d->size = model.Size();
  d->nv = model.vehicles();
  d->n = d->size + d->nv;
  d->max_active = std::min(d->nv, model.GetMaximumNumberOfActiveVehicles());
  d->penalty.assign(d->n, 0);
  for (int v = 0; v < d->nv; ++v) {
    d->start.push_back(model.Start(v));
    d->end.push_back(model.End(v));
    d->fixed.push_back(model.GetFixedCostOfVehicle(v));
    if (d->fixed[v] < 0) return "negative fixed cost";
  }
  d->allowed.assign(static_cast<size_t>(d->nv) * d->n, 0);
  for (int i = 0; i < d->size; ++i) {
    if (model.IsStart(i)) continue;
    d->penalty[i] = FastIlsPenalty(model, i);
    if (FastIlsInactive(model, i)) {
      if (d->penalty[i] < 0) return "mandatory inactive index";
      d->offset += d->penalty[i];
      continue;
    }
    d->visits.push_back(i);
    for (int v = 0; v < d->nv; ++v) {
      d->allowed[static_cast<size_t>(v) * d->n + i] = FastIlsVehicleAllowed(model, v, i);
    }
  }
  if (d->visits.empty()) return "no visit";
  int64_t cells = 0;
  if (!FastIlsRxMatrices(
          *d, FastIlsCostKey(model),
          [f = FastIlsCostFn(model)](int v, int a, int b) { return f(v, a, b); },
          &d->cost_cls, &d->cost, &cells)) {
    return "arc costs too large";
  }
  if (uc->next_cut) {
    d->ban.assign(static_cast<size_t>(d->n) * d->n, 0);
    for (int a = 0; a < d->size; ++a) {
      for (int b = 0; b < d->n; ++b) {
        d->ban[static_cast<size_t>(a) * d->n + b] = !model.NextVar(a)->Contains(b);
      }
    }
  }
  why = FastIlsRxBuildChains(model, *uc, d, &cells);
  if (why.empty()) why = FastIlsRxBuildRules(model, d);
  if (why.empty() && FastIlsRxCostBound(*d) > kFastIlsRxMaxTotal) return "costs too large for int64";
  return why;
}

}  // namespace

// Tries a model that the rest of the fast path refused.
bool FastIlsRxTake(const RoutingModel& model) {
  FastIlsModelState& state = FastIlsState(&model);
  state.rx.reset();
  if (model.vehicles() == 0 || model.nodes() == 0) return false;
  const auto uc = FastIlsUcGet(model);
  if (uc == nullptr || !uc->why.empty() || !FastIlsRxWanted(model, *uc)) return false;
  const std::string first = FastIlsLastWhy();
  auto d = std::make_shared<FastIlsRx>();
  const std::string why = FastIlsRxBuild(model, uc, d.get());
  if (!why.empty()) {
    FastIlsWhy(absl::StrCat(first, "; exact routes: ", why).c_str());
    return false;
  }
  if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: taken by the exact routes path\n");
  }
  state.rx = std::move(d);
  return true;
}

bool FastIlsIsApplicable(const RoutingModel& model) {
  FastIlsState(&model).rx.reset();
  return FastIlsCoreApplicable(model) || FastIlsRxTake(model);
}
