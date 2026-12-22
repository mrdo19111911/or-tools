// Fragment of routing_ils.cc (textual include), [d23d]: which dimension-
// dependent transits (AddDimensionDependentDimensionWithVehicleCapacity +
// RegisterStateDependentTransitCallback) the fast path accepts. Included after
// routing_ils_fast_tdt_model.inc (reuses FastIlsTdtComboBad) and before
// routing_ils_fast_dims.inc (IsTimeFastIlsDimension calls FastIlsDepDimOk).
//
// Semantics (routing.cc, InitializeTransitVariables): if j = next(i) on
// vehicle v, cumul_B(j) = cumul_B(i) + pure_v(i, j) + slack_B(i) +
// f_{v,ij}(cumul_A(i)), f = StateDependentTransitCallback(ev_v)(i, j).transit
// and A = base_dimension(). Accepted: B is the time dimension of the fast
// path, A != B a load dimension (unary, demands >= 0, zero slacks, start cumul
// minimum 0, customer cumuls covering [0, largest capacity]); every function
// reachable on a route has 0 <= f <= 2^40 on [0, largest capacity of A] (the
// start arcs at load 0). Any shape: non-decreasing ones (heavier = slower)
// are pruned best. Not with: self-based dimensions, cumul-dependent transits
// on B, the features listed by FastIlsTdtComboBad, resource groups, an empty
// route made infeasible by f.
namespace {

// RoutingDimension keeps the dependent classes private; explicit
// instantiation may name a private member (same trick as FastIlsTdtRob).
// Clean alternative: public getters in routing.h (see par/d23d/HOOKS.md).
template <typename Tag, typename Tag::type M>
struct FastIlsDepRob {
  friend typename Tag::type FastIlsDepGet(Tag) { return M; }
};
struct FastIlsDepEvTag {
  typedef std::vector<int> RoutingDimension::*type;
  friend type FastIlsDepGet(FastIlsDepEvTag);
};
struct FastIlsDepClsTag {
  typedef std::vector<int> RoutingDimension::*type;
  friend type FastIlsDepGet(FastIlsDepClsTag);
};
template struct FastIlsDepRob<FastIlsDepEvTag,
                              &RoutingDimension::state_dependent_class_evaluators_>;
template struct FastIlsDepRob<FastIlsDepClsTag,
                              &RoutingDimension::state_dependent_vehicle_to_class_>;

constexpr int64_t kFastIlsDepMaxF = int64_t{1} << 40;
// Largest number of (evaluator, from, to) functions checked by
// FastIlsDepDimOk.
constexpr int64_t kFastIlsDepMaxChecks = int64_t{60} << 20;

// True if dim takes transits from another dimension's cumuls.
bool FastIlsDepIs(const RoutingDimension* dim) {
  return dim->base_dimension() != nullptr && dim->base_dimension() != dim;
}

// State-dependent evaluator of vehicle v as CP uses it (one class: for all
// vehicles), -1 if none (no dependent transit).
int FastIlsDepEval(const RoutingDimension* dim, int v) {
  if (dim->base_dimension() == nullptr) return -1;
  const std::vector<int>& ev = dim->*FastIlsDepGet(FastIlsDepEvTag());
  if (ev.size() == 1) return ev[0];
  const std::vector<int>& cls = dim->*FastIlsDepGet(FastIlsDepClsTag());
  if (v < 0 || v >= static_cast<int>(cls.size())) return -1;
  const int c = cls[v];
  return c >= 0 && c < static_cast<int>(ev.size()) ? ev[c] : -1;
}

// Function of arc (i, j) under evaluator ev (callback cached by the model).
const RangeIntToIntFunction* FastIlsDepFn(const RoutingModel& model, int ev,
                                          int64_t i, int64_t j) {
  if (ev < 0) return nullptr;
  return model.StateDependentTransitCallback(ev)(i, j).transit;
}

// Largest load of the base dimension (functions are read on [0, lmax]).
int64_t FastIlsDepLmax(const RoutingDimension* a) {
  int64_t lmax = 0;
  for (const int64_t c : a->vehicle_capacities()) lmax = std::max(lmax, c);
  return lmax;
}

// Base dimension a of dim: a load dimension the schedule can follow.
const char* FastIlsDepBaseBad(const RoutingModel& model,
                              const RoutingDimension* a) {
  if (!a->IsUnary() || a->base_dimension() != nullptr ||
      a->vehicle_to_cumul_dependent_class(0) != -1) {
    return "on a base dimension that is not a load";
  }
  const int64_t size = model.Size();
  const int64_t lmax = FastIlsDepLmax(a);
  for (int v = 0; v < model.vehicles(); ++v) {
    if (a->CumulVar(model.Start(v))->Min() != 0) {
      return "on a base dimension with a start cumul above 0";
    }
    const auto& ev = a->GetUnaryTransitEvaluator(v);
    if (ev == nullptr) return "on a base dimension that is not a load";
    for (int64_t i = 0; i < size; ++i) {
      if (ev(i) < 0) return "on a base dimension with negative demands";
    }
  }
  for (int64_t i = 0; i < size; ++i) {
    if (a->SlackVar(i)->Max() != 0) return "on a base dimension with slacks";
    if (!model.IsStart(i) &&
        (a->CumulVar(i)->Min() > 0 || a->CumulVar(i)->Max() < lmax)) {
      return "on a base dimension with restricted cumuls";
    }
  }
  return nullptr;
}

// Every function reachable on a route: 0 <= f <= 2^40 on [0, lmax], start
// arcs at load 0; each distinct pointer checked once.
const char* FastIlsDepFnsBad(const RoutingModel& model,
                             const RoutingDimension* dim, int64_t lmax) {
  const int nv = model.vehicles();
  const int64_t size = model.Size();
  std::vector<int64_t> customers;
  for (int64_t i = 0; i < size; ++i) {
    if (!model.IsStart(i)) customers.push_back(i);
  }
  std::vector<int> evs;
  for (int v = 0; v < nv; ++v) {
    const int e = FastIlsDepEval(dim, v);
    if (e >= 0 && std::find(evs.begin(), evs.end(), e) == evs.end()) {
      evs.push_back(e);
    }
  }
  const int64_t nc = customers.size();
  if (static_cast<int64_t>(evs.size()) * nc * nc > kFastIlsDepMaxChecks) {
    return "with too many functions to check";
  }
  absl::flat_hash_set<const RangeIntToIntFunction*> seen;
  auto range_bad = [&](const RangeIntToIntFunction* f) -> const char* {
    if (f == nullptr) return "with a missing function";
    if (!seen.insert(f).second) return nullptr;
    if (f->RangeMin(0, lmax + 1) < 0) return "with negative values";
    if (f->RangeMax(0, lmax + 1) > kFastIlsDepMaxF) return "with huge values";
    return nullptr;
  };
  for (const int e : evs) {
    for (const int64_t i : customers) {
      for (const int64_t j : customers) {
        if (i == j) continue;
        if (const char* w = range_bad(FastIlsDepFn(model, e, i, j))) return w;
      }
    }
  }
  for (int v = 0; v < nv; ++v) {
    const int e = FastIlsDepEval(dim, v);
    if (e < 0) continue;
    const int64_t s = model.Start(v), t = model.End(v);
    for (const int64_t i : customers) {
      if (const char* w = range_bad(FastIlsDepFn(model, e, i, t))) return w;
    }
    customers.push_back(t);
    for (const int64_t j : customers) {
      const RangeIntToIntFunction* f = FastIlsDepFn(model, e, s, j);
      if (f == nullptr) return "with a missing function";
      const int64_t y = f->Query(0);
      if (y < 0 || y > kFastIlsDepMaxF) return "with negative or huge values";
    }
    customers.pop_back();
  }
  return nullptr;
}

// B = dim (base_dimension() != nullptr): true if the fast path handles it as
// its time dimension (the checks of IsTimeFastIlsDimension follow).
bool FastIlsDepDimOk(const RoutingModel& model, const RoutingDimension* dim) {
  auto why = [](const char* w) {
    std::string s = std::string("dimension-dependent transit ") + w;
    return FastIlsWhy(s.c_str());
  };
  const RoutingDimension* a = dim->base_dimension();
  if (a == dim) return why("on itself (self-based dimension)");
  for (int v = 0; v < model.vehicles(); ++v) {
    if (dim->vehicle_to_cumul_dependent_class(v) >= 0) {
      return why("with cumul-dependent transits too");
    }
  }
  if (!model.GetResourceGroups().empty()) return why("with resource groups");
  if (const char* w = FastIlsTdtComboBad(model, dim)) return why(w);
  if (const char* w = FastIlsDepBaseBad(model, a)) return why(w);
  const int64_t lmax = FastIlsDepLmax(a);
  if (lmax >= kFastIlsDepMaxF) return why("with a huge base capacity");
  if (const char* w = FastIlsDepFnsBad(model, dim, lmax)) return why(w);
  // Empty routes stay feasible (f of the start -> end arc at load 0).
  for (int v = 0; v < model.vehicles(); ++v) {
    const int64_t s = model.Start(v), e = model.End(v);
    const RangeIntToIntFunction* f =
        FastIlsDepFn(model, FastIlsDepEval(dim, v), s, e);
    const int64_t t0 = std::max<int64_t>(0, dim->CumulVar(s)->Min());
    const int64_t t1 =
        std::min(dim->vehicle_capacities()[v], dim->CumulVar(e)->Max());
    const int64_t t = CapAdd(CapAdd(t0, dim->GetTransitValue(s, e, v)),
                             f == nullptr ? 0 : f->Query(0));
    if (t > t1) return why("with an infeasible empty route");
  }
  return true;
}

}  // namespace
