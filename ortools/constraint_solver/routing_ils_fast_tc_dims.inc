// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: dimensions (one
// for the time, the others loads or a count of the visits), their
// costs and bounds.
namespace {

// Costs and rules that no dimension of such a model may have. "": none.
std::string FastIlsTcDimExtra(const FastIlsTc& m, const RoutingDimension& dim, bool time) {
  const RoutingModel& model = m.model;
  if (dim.base_dimension() != nullptr || dim.vehicle_to_cumul_dependent_class(0) != -1) {
    return "transits depending on a cumul";
  }
  if (dim.HasPickupToDeliveryLimits()) return "pickup to delivery limits";
  if (dim.HasSoftSpanUpperBounds() || dim.HasQuadraticCostSoftSpanUpperBounds()) {
    return "soft span upper bounds";
  }
  if (dim.global_span_cost_coefficient() != 0) return "global span cost";
  for (int v = 0; v < model.vehicles(); ++v) {
    if (dim.GetSlackCostCoefficientForVehicle(v) != 0) return "slack cost";
    if (dim.GetSpanUpperBoundForVehicle(v) < dim.vehicle_capacities()[v]) {
      return "span upper bound";
    }
    if (!time && dim.GetSpanCostCoefficientForVehicle(v) != 0) return "span cost";
    if (dim.GetSpanCostCoefficientForVehicle(v) < 0) return "negative span cost";
  }
  if (!time && dim.HasBreakConstraints()) return "breaks";
  if (!time && !dim.GetNodePrecedences().empty()) return "precedences";
  for (int64_t i = 0; i < static_cast<int64_t>(dim.cumuls().size()); ++i) {
    if (dim.HasCumulVarPiecewiseLinearCost(i) || dim.HasCumulVarSoftLowerBound(i) ||
        (dim.HasCumulVarSoftUpperBound(i) && !(time && model.IsEnd(i)))) {
      return "cumul costs";
    }
  }
  for (int64_t i = 0; i < static_cast<int64_t>(dim.forbidden_intervals().size()); ++i) {
    if (dim.forbidden_intervals()[i].NumIntervals() == 0) continue;
    if (!time || i >= model.Size() || model.IsStart(i)) return "forbidden values";
  }
  for (const auto tail : dim.GetPathPrecedenceGraph().AllNodes()) {
    for (const auto head : dim.GetPathPrecedenceGraph()[tail]) {
      // From cumul(drop) <= cumul(take); FastIlsTcAudit checks the routes.
      const int64_t last = model.Size() - 1;
      if (time && tail <= last && head <= last && m.role[tail].order >= 0 &&
          m.role[tail].kind == kTcU && m.role[head].kind == kTcL &&
          m.role[tail].order == m.role[head].order && m.role[tail].hub == m.role[head].hub) {
        continue;
      }
      return "order of two visits on a route";
    }
  }
  return "";
}

// Visits of one route, at most: each order leaves its other choices out.
int64_t FastIlsTcMostVisits(const FastIlsTc& m) {
  int64_t most = 0;
  for (const FastIlsTcOrder& o : m.orders) most += o.u.empty() ? 2 : 4;
  return most;
}

// Another dimension that nothing limits (kilometers with a capacity never
// reached). Arcs are read on samples: the final check reads those used.
bool FastIlsTcFreeDim(FastIlsTc& m, const RoutingDimension& dim) {
  const RoutingModel& model = m.model;
  const auto& caps = dim.vehicle_capacities();
  int64_t least = *std::min_element(caps.begin(), caps.end());
  for (int64_t i = 0; i < model.Size() + model.vehicles(); ++i) {
    const IntVar* const c = dim.CumulVar(i);
    if (c->Min() != 0 || !FastIlsRxFull(c)) return false;
    if (i < model.Size() && dim.SlackVar(i)->Min() != 0) return false;
    if (!model.IsStart(i)) least = std::min(least, c->Max());
  }
  int64_t most = 0;
  const int64_t n = model.Size();
  std::vector<int> reps;
  std::set<int> seen;
  for (int v = 0; v < model.vehicles(); ++v) {
    if (seen.insert(dim.vehicle_to_class(v)).second) reps.push_back(v);
  }
  const auto see = [&](int v, int64_t i, int64_t j) {
    if (i == j || model.IsStart(j)) return true;
    const int64_t t = dim.transit_evaluator(v)(i, j);
    most = std::max(most, t);
    return t >= 0;
  };
  std::mt19937 rnd(1);
  const bool all = n * n <= 4096;
  for (const int v : reps) {
    for (int64_t k = 0; k < (all ? n * n : 1024); ++k) {
      const int64_t i = all ? k / n : rnd() % n, j = all ? k % n : rnd() % n;
      if (!see(v, i, j) || !see(v, i, model.End(v)) || !see(v, model.Start(v), j)) return false;
    }
  }
  if (CapProd(most, FastIlsTcMostVisits(m) + 1) > least) return false;
  m.unsure |= !all;
  return true;
}

// Load of the orders, or count of the visits: no slack, from 0, no bound but
// the capacities.
std::string FastIlsTcUnaryDim(FastIlsTc* m, int k, bool* position) {
  const RoutingModel& model = m->model;
  const RoutingDimension& dim = *model.GetDimensions()[k];
  const auto& caps = dim.vehicle_capacities();
  const int64_t cap = *std::max_element(caps.begin(), caps.end());
  for (int64_t i = 0; i < model.Size() + model.vehicles(); ++i) {
    const IntVar* const c = dim.CumulVar(i);
    if (i < model.Size() && (dim.SlackVar(i)->Max() != 0 || dim.SlackVar(i)->Min() != 0)) {
      return "slack on a load";
    }
    if (model.IsStart(i) ? c->Max() != 0 || c->Min() != 0
                         : c->Min() > 0 || !FastIlsRxFull(c) ||
                               c->Max() < (model.IsEnd(i) ? caps[model.VehicleIndex(i)] : cap)) {
      return "bounds on a load";
    }
  }
  std::vector<int> reps;
  std::set<int> seen;
  for (int v = 0; v < model.vehicles(); ++v) {
    if (seen.insert(dim.vehicle_to_class(v)).second) reps.push_back(v);
  }
  const int64_t step = dim.GetUnaryTransitEvaluator(0)(model.Start(0));
  *position = step > 0;
  std::vector<int64_t> q(m->orders.size(), 0);
  for (const int v : reps) {
    const auto& f = dim.GetUnaryTransitEvaluator(v);
    for (int s = 0; s < model.vehicles(); ++s) {
      if (f(model.Start(s)) != step) return "load at a start";
    }
    for (const int64_t i : m->visits) {
      const FastIlsTcRole& r = m->role[i];
      const int64_t t = f(i);
      if (*position) {
        if (t != step) return "transits of neither a load nor a count";
        continue;
      }
      const int64_t in = r.kind == kTcU || r.kind == kTcD ? CapOpp(t) : t;
      if (i == m->orders[r.order].load() && v == reps[0]) q[r.order] = in;
      if (in != q[r.order] || in < 0) return "load of " + FastIlsTcName(*m, i);
    }
  }
  if (*position) {
    const int64_t least = *std::min_element(caps.begin(), caps.end());
    return step != 1 || least <= FastIlsTcMostVisits(*m) ? "count of the visits that is limited"
                                                         : "";
  }
  m->loads.push_back(&dim);
  m->d.quantity.insert(m->d.quantity.end(), q.begin(), q.end());  // by dimension
  return "";
}

bool FastIlsTcWaits(const RoutingModel& model, const RoutingDimension& dim) {
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (dim.SlackVar(i)->Max() > 0) return true;
  }
  return false;
}
// The time dimension if no dimension has slack (slack_max 0: nobody waits): the
// one with precedences, else the only one with arcs. -1: some has, or unclear.
int FastIlsTcNoWait(const RoutingModel& model) {
  const auto& dims = model.GetDimensions();
  int with = -1, only = -1, count = 0;
  for (int k = 0; k < static_cast<int>(dims.size()); ++k) {
    if (FastIlsTcWaits(model, *dims[k])) return -1;
    if (dims[k]->IsUnary()) continue;
    if (!dims[k]->GetNodePrecedences().empty()) with = k;
    only = ++count == 1 ? k : -1;
  }
  return with >= 0 ? with : only;
}

bool FastIlsTcDims(FastIlsTc* m) {
  const auto& dims = m->model.GetDimensions();
  const int still = FastIlsTcNoWait(m->model);
  for (int k = 0; k < static_cast<int>(dims.size()); ++k) {
    const RoutingDimension& dim = *dims[k];
    const bool slack = k == still || FastIlsTcWaits(m->model, dim);
    std::string why = FastIlsTcDimExtra(*m, dim, slack);
    bool position = false;
    if (why.empty() && slack && m->time != nullptr) why = "second time dimension";
    if (why.empty() && !slack) {
      why = dim.IsUnary() ? FastIlsTcUnaryDim(m, k, &position)
                          : "distance with a limit that may be reached";
      if (!why.empty() && FastIlsTcFreeDim(*m, dim)) {
        why.clear();
        position = false;
      }
    }
    if (!why.empty()) {
      return m->Fail(absl::StrCat("dimension ", dim.name(), ": ", why));
    }
    if (slack) {
      m->time = &dim;
      m->time_dim = k;
    } else if (position) {
      m->position_dim = k;
    }
  }
  if (m->time == nullptr) return m->Fail("no time dimension");
  // [dimension][order] -> [order][dimension].
  const size_t n = m->orders.size(), nd = m->loads.size();
  std::vector<int64_t> q(n * nd);
  for (size_t k = 0; k < nd; ++k) {
    for (size_t o = 0; o < n; ++o) q[o * nd + k] = m->d.quantity[k * n + o];
  }
  m->d.quantity = std::move(q);
  m->d.num_dims = static_cast<int>(nd);
  return true;
}

}  // namespace
