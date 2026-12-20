// Fragment of routing_ils.cc (textual include), [d22a]: which time-dependent
// (cumul-dependent) transits the fast path accepts. Included before
// routing_ils_fast_dims.inc (IsTimeFastIlsDimension calls FastIlsTdtDimOk).
//
// Accepted only on the time dimension, with every function: >= 2 anchors,
// strictly increasing x, x_0 <= 0 and x_last >= the largest vehicle capacity
// (no extrapolation inside the cumul range), 0 <= y <= 2^40, FIFO per segment
// (dy > -dx, so t + f(t) never decreases on the integers even after
// rounding), the vehicles of one transit class in one cumul-dependent class.
// Not with: breaks, span costs / bounds, soft bounds, slack costs, global
// span, cumul piecewise costs, windows with gaps, pickup-delivery pairs,
// pickup-to-delivery limits, node precedences. Waiting must be free
// (slack max >= capacity: checked by IsTimeFastIlsDimension).
namespace {

// RoutingDimension keeps the evaluator of each cumul-dependent class private
// (cumul_dependent_class_evaluators_); explicit instantiation may name a
// private member, which gives its pointer. Clean alternative: a public getter
// in routing.h (see par/d22a/HOOKS.md).
template <typename Tag, typename Tag::type M>
struct FastIlsTdtRob {
  friend typename Tag::type FastIlsTdtGet(Tag) { return M; }
};
struct FastIlsTdtTag {
  typedef std::vector<int> RoutingDimension::*type;
  friend type FastIlsTdtGet(FastIlsTdtTag);
};
template struct FastIlsTdtRob<FastIlsTdtTag,
                              &RoutingDimension::cumul_dependent_class_evaluators_>;

// Cumul-dependent callback of vehicle v, nullptr if none.
const RoutingModel::CumulDependentTransitCallback2* FastIlsTdtCb(
    const RoutingModel& model, const RoutingDimension* dim, int v) {
  const int cls = dim->vehicle_to_cumul_dependent_class(v);
  if (cls < 0) return nullptr;
  const std::vector<int>& ev = dim->*FastIlsTdtGet(FastIlsTdtTag());
  if (cls >= static_cast<int>(ev.size())) return nullptr;
  return &model.CumulDependentTransitCallback(ev[cls]);
}
int FastIlsTdtEvaluator(const RoutingDimension* dim, int v) {
  const int cls = dim->vehicle_to_cumul_dependent_class(v);
  if (cls < 0) return -1;
  const std::vector<int>& ev = dim->*FastIlsTdtGet(FastIlsTdtTag());
  return cls < static_cast<int>(ev.size()) ? ev[cls] : -1;
}

constexpr int64_t kFastIlsTdtMaxY = int64_t{1} << 40;

// One function (nullptr = 0 is fine).
const char* FastIlsTdtFnBad(const FloatSlopePiecewiseLinearFunction* f,
                            int64_t cap_max) {
  if (f == nullptr) return nullptr;
  const auto& x = f->x_anchors();
  const auto& y = f->y_anchors();
  if (x.size() < 2 || y.size() != x.size()) return "with fewer than 2 anchors";
  if (x[0] > 0 || x.back() < cap_max) {
    return "whose anchors do not cover the time range";
  }
  for (size_t k = 0; k < x.size(); ++k) {
    if (y[k] < 0 || y[k] > kFastIlsTdtMaxY) return "with negative or huge values";
    if (k == 0) continue;
    if (x[k] <= x[k - 1]) return "with non-increasing anchors";
    if (x[k] - x[k - 1] > kFastIlsTdtMaxY) return "with a huge segment";
    if (y[k] - y[k - 1] <= -(x[k] - x[k - 1])) return "that is not FIFO";
  }
  return nullptr;
}

// Other features of the dimension / model that the time-dependent schedule
// does not handle.
const char* FastIlsTdtComboBad(const RoutingModel& model,
                               const RoutingDimension* dim) {
  if (dim->HasBreakConstraints()) return "with breaks";
  if (dim->global_span_cost_coefficient() != 0) return "with a global span cost";
  if (dim->HasSoftSpanUpperBounds() ||
      dim->HasQuadraticCostSoftSpanUpperBounds()) {
    return "with soft span bounds";
  }
  if (dim->HasPickupToDeliveryLimits() || !dim->GetNodePrecedences().empty()) {
    return "with pickup-delivery limits or precedences";
  }
  if (!model.GetPickupAndDeliveryPairs().empty()) {
    return "with pickup-delivery pairs";
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (dim->GetSpanCostCoefficientForVehicle(v) != 0 ||
        dim->GetSpanUpperBoundForVehicle(v) <
            std::numeric_limits<int64_t>::max() ||
        dim->GetSlackCostCoefficientForVehicle(v) != 0) {
      return "with span or slack costs / bounds";
    }
  }
  int64_t cap_max = 0;
  for (const int64_t c : dim->vehicle_capacities()) cap_max = std::max(cap_max, c);
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (dim->SlackVar(i)->Min() != 0 || dim->SlackVar(i)->Max() < cap_max) {
      return "with limited waiting (slack max < capacity)";
    }
  }
  const int64_t num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls; ++i) {
    if (dim->HasCumulVarSoftUpperBound(i) || dim->HasCumulVarSoftLowerBound(i) ||
        dim->HasCumulVarPiecewiseLinearCost(i)) {
      return "with soft bounds";
    }
    const IntVar* c = dim->CumulVar(i);
    if (c->Size() != static_cast<uint64_t>(c->Max() - c->Min() + 1) ||
        (i < static_cast<int64_t>(dim->forbidden_intervals().size()) &&
         dim->forbidden_intervals()[i].NumIntervals() > 0)) {
      return "with windows with gaps";
    }
  }
  return nullptr;
}

// True if dim has no cumul-dependent transit, or one the fast path handles.
bool FastIlsTdtDimOk(const RoutingModel& model, const RoutingDimension* dim) {
  const int nv = model.vehicles();
  bool any = false;
  for (int v = 0; v < nv; ++v) any |= dim->vehicle_to_cumul_dependent_class(v) >= 0;
  if (!any) return true;
  auto why = [](const char* w) {
    std::string s = std::string("cumul-dependent transit ") + w;
    return FastIlsWhy(s.c_str());
  };
  if (const char* w = FastIlsTdtComboBad(model, dim)) return why(w);
  int64_t cap_max = 0;
  for (const int64_t c : dim->vehicle_capacities()) cap_max = std::max(cap_max, c);
  // Same transit class -> same cumul-dependent evaluator.
  std::vector<int> ev_of_class;
  for (int v = 0; v < nv; ++v) {
    const int cls = dim->vehicle_to_class(v);
    if (cls >= static_cast<int>(ev_of_class.size())) ev_of_class.resize(cls + 1, -2);
    const int e = FastIlsTdtEvaluator(dim, v);
    if (ev_of_class[cls] == -2) ev_of_class[cls] = e;
    if (ev_of_class[cls] != e) return why("differing inside a transit class");
  }
  // Every function reachable on a route (customers x customers per
  // evaluator, start / end arcs per vehicle), each one checked once.
  const int64_t size = model.Size();
  std::vector<int64_t> customers;
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i)) customers.push_back(i);
  }
  std::unordered_map<const FloatSlopePiecewiseLinearFunction*, char> seen;
  const char* bad = nullptr;
  auto check = [&](const FloatSlopePiecewiseLinearFunction* f) {
    if (f == nullptr || bad != nullptr || !seen.emplace(f, 1).second) return;
    bad = FastIlsTdtFnBad(f, cap_max);
  };
  std::vector<int> done_ev;
  for (int v = 0; v < nv && bad == nullptr; ++v) {
    const auto* cb = FastIlsTdtCb(model, dim, v);
    if (cb == nullptr) continue;
    const int64_t s = model.Start(v), e = model.End(v);
    check((*cb)(s, e));
    for (const int64_t i : customers) {
      check((*cb)(s, i));
      check((*cb)(i, e));
    }
    const int ev = FastIlsTdtEvaluator(dim, v);
    if (std::find(done_ev.begin(), done_ev.end(), ev) != done_ev.end()) continue;
    done_ev.push_back(ev);
    for (const int64_t i : customers) {
      for (const int64_t j : customers) {
        if (i != j) check((*cb)(i, j));
      }
    }
  }
  if (bad != nullptr) return why(bad);
  return true;
}

}  // namespace
