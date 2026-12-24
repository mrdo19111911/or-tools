// Fragment of routing_ils.cc (textual include): fast-path dimensions, breaks
// and time dimension checks.
namespace {

// Dimensions handled by the fast path: pure capacity dimensions (unary
// transits) and at most one "route length" dimension (binary non-negative
// transits whose total along a route is bounded per vehicle).
struct FastIlsDimensions {
  std::vector<const RoutingDimension*> capacity;
  const RoutingDimension* length = nullptr;
  // Optional "time" dimension: binary transits, waiting allowed (slack up to
  // the horizon), hard cumul ranges per customer and per route start/end.
  const RoutingDimension* time = nullptr;
  // [patch bal] Optional dimension with a global span cost (route length kind:
  // binary transits >= 0, zero slacks, start cumuls fixed to 0): the cost is
  // then coefficient x the length of the longest non-empty route. Either the
  // length dimension itself, or a dimension whose bounds can never be reached.
  const RoutingDimension* gspan = nullptr;
  std::vector<const RoutingDimension*> xlen;  // [d24a] extra length limits
  const RoutingDimension* time2 = nullptr;    // [d24a] second time dimension
  std::vector<const RoutingDimension*> rg;    // [d25b] range dimensions (fuel)
};

bool IsLengthFastIlsDimension(const RoutingModel& model,
                              const RoutingDimension* dim);

// [patch brk] Breaks handled by the fast path (see FastIlsBreaks), with the
// time dimension `dim`: per vehicle mandatory breaks of fixed duration with
// ordered disjoint start ranges, visit transits from SetBreakIntervalsOfVehicle
// (pre-travel evaluator depending on the "from" node only, checked on a
// sample of "to" nodes; no post-travel evaluator), [dot15] interbreak limits
// as in FastIlsBdOfVehicle, no soft upper bound ([dot12] span costs allowed); every empty route feasible.
// FastIlsBreaksOfVehicle sets the breaks of vehicle v (a, b, dur sorted by
// start) and returns false if they are not handled.
bool FastIlsBreaksOfVehicle(const RoutingModel& model,
                            const RoutingDimension* dim, int v,
                            FastIlsBreaks* out, int* why = nullptr) {
  const auto& intervals = dim->GetBreakIntervalsOfVehicle(v);
  out->a.clear();
  out->b.clear();
  out->dur.clear();
  // [dot15] Interbreak limit: one rule, mandatory breaks in index order
  // (x*, see routing_ils_fast_brkdist.inc), no relaxation.
  int dummy = 0;
  if (why == nullptr) why = &dummy;
  if (!FastIlsBdOfVehicle(dim, v, out, why)) return false;
  if (dim->GetPostTravelEvaluatorOfVehicle(v) != -1) return false;
  if (out->xlim >= 0) return true;  // [dot15] exact check only (BdFits)
  constexpr int64_t kMaxTime = int64_t{1} << 50;
  std::vector<std::pair<int64_t, int>> order;
  for (int k = 0; k < static_cast<int>(intervals.size()); ++k) {
    const IntervalVar* iv = intervals[k];
    if (!iv->MustBePerformed()) return false;
    if (iv->DurationMin() != iv->DurationMax() || iv->DurationMin() < 0) {
      return false;
    }
    if (iv->StartMin() > iv->StartMax() || iv->StartMin() < -kMaxTime ||
        iv->StartMax() > kMaxTime || iv->DurationMin() > kMaxTime) {
      return false;
    }
    order.push_back({iv->StartMin(), k});
  }
  std::sort(order.begin(), order.end());
  for (const auto& [smin, k] : order) {
    const IntervalVar* iv = intervals[k];
    if (!out->a.empty() && out->b.back() + out->dur.back() > iv->StartMin()) {
      return false;
    }
    out->a.push_back(iv->StartMin());
    out->b.push_back(iv->StartMax());
    out->dur.push_back(iv->DurationMin());
  }
  return true;
}

bool FastIlsBreaksSupportedImpl(const RoutingModel& model,
                                const RoutingDimension* dim, int* why);
bool FastIlsBreaksSupported(const RoutingModel& model,
                            const RoutingDimension* dim) {
  int why = 0;
  const bool ok = FastIlsBreaksSupportedImpl(model, dim, &why);
  if (!ok) FastIlsNote("breaks not supported", FastIlsBdWhy(why));  // [d25a]
  if (!ok && std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: breaks not supported (reason %d%s)\n", why,
            FastIlsBdWhy(why));
  }
  return ok;
}
bool FastIlsBreaksSupportedImpl(const RoutingModel& model,
                                const RoutingDimension* dim, int* why) {
  const int num_vehicles = model.vehicles();
  const int64_t size = model.Size();
  // [dot12] Span costs (wage) are handled with breaks (FastIlsBrkSpan),
  // [dot18] soft upper bounds (lateness) too ([dot18b] FastIlsBrkDp, any
  // number of breaks: no more reason 12), but not with an interbreak rule
  // (reason 2).
  const int num_cumuls = dim->cumuls().size();
  bool soft = false;
  for (int64_t i = 0; i < num_cumuls; ++i) {
    soft |= dim->HasCumulVarSoftUpperBound(i);
  }
  std::vector<int64_t> sample;
  for (int64_t i = 0; i < size && sample.size() < 64; ++i) {
    if (!model.IsStart(i)) sample.push_back(i);
  }
  std::vector<int> checked;
  FastIlsBreaks br;
  bool any_bd = false, any_span = false;  // [dot15]
  for (int v = 0; v < num_vehicles; ++v) {
    int sub = 0;
    if (!FastIlsBreaksOfVehicle(model, dim, v, &br, &sub)) {
      *why = sub > 0 ? sub : 3;
      return false;
    }
    any_bd |= br.xlim >= 0;
    if (soft && br.xlim >= 0) {
      *why = 2;  // [dot18]
      return false;
    }
    any_span |= dim->GetSpanCostCoefficientForVehicle(v) != 0;
    if (any_bd && any_span) {
      *why = 10;
      return false;
    }
    if (br.Empty()) continue;
    const int ev = dim->GetPreTravelEvaluatorOfVehicle(v);
    // Visit transits depending on the "from" node only.
    if (ev >= 0 &&
        std::find(checked.begin(), checked.end(), ev) == checked.end()) {
      checked.push_back(ev);
      const auto& cb = model.TransitCallback(ev);
      for (int64_t i = 0; i < size; ++i) {
        const int64_t x = cb(i, model.End(v));
        if (x < 0) {
          *why = 4;
          return false;
        }
        for (const int64_t j : sample) {
          if (j != i && cb(i, j) != x) {
            *why = 5;
            return false;
          }
        }
      }
    }
    // Empty route feasible: departure, leg start -> end, end.
    const IntVar* start_cumul = dim->CumulVar(model.Start(v));
    const IntVar* end_cumul = dim->CumulVar(model.End(v));
    const int64_t cap = dim->vehicle_capacities()[v];
    br.smax = std::min(cap, start_cumul->Max());
    br.emin = end_cumul->Min();
    br.svc.assign(1, ev >= 0 ? model.TransitCallback(ev)(model.Start(v),
                                                         model.End(v))
                             : 0);
    br.Build();
    const int K = br.nb + 1;
    std::vector<int64_t> e0(K), e1(K);
    int lo = 0, hi = 0;
    if (!br.Start(std::max<int64_t>(0, start_cumul->Min()), e0.data(), &lo,
                  &hi) ||
        !br.Leg(e0.data(), lo, hi, br.svc[0],
                dim->GetTransitValue(model.Start(v), model.End(v), v),
                br.emin, std::min(cap, end_cumul->Max()), 0, e1.data(), &lo,
                &hi) ||
        !FastIlsBdEmptyOk(model, dim, v, br)) {
      *why = 6;
      return false;
    }
  }
  return true;
}

// Time dimension: no cost, no soft bound, [patch brk] breaks only as in
// FastIlsBreaksSupported, no precedence, unbounded waiting (slack in [0,
// >= max capacity] everywhere), contiguous route start / end cumul domains
// ([dot12] visit domains may have gaps, see FastIlsBuildWindows),
// transits as for a length dimension. Customer windows must not depend on the
// vehicle (all capacities >= every customer closing time, or all equal).
bool IsTimeFastIlsDimension(const RoutingModel& model,
                            const RoutingDimension* dim) {
  const int num_vehicles = model.vehicles();
  const int64_t size = model.Size();
  if (dim->IsUnary() && !FastIlsDepIs(dim)) return false;  // [d23d]
  if (dim->base_dimension() != nullptr && !FastIlsDepDimOk(model, dim)) {  // [d23d]
    return false;
  }
  // [patch brk] Driver breaks: see FastIlsBreaksSupported.
  if (dim->HasBreakConstraints() && !FastIlsBreaksSupported(model, dim)) {
    return false;
  }
  if (!FastIlsPdLimitDimOk(model, dim) || !FastIlsPrecDimOk(model, dim) ||
      !FastIlsContraDimOk(model, dim)) {
    return false;  // [c21]
  }
  int64_t cap_min = std::numeric_limits<int64_t>::max();
  int64_t cap_max = 0;
  for (const int64_t c : dim->vehicle_capacities()) {
    cap_min = std::min(cap_min, c);
    cap_max = std::max(cap_max, c);
  }
  if (cap_min < 0) return false;
  // [dot19] Early arrival, start / end soft bounds, overtime, waiting limits
  // and cost (routing_ils_fast_dims19.inc), global span.
  bool x19 = false, early = false;
  if (!FastIlsTime19Ok(model, dim, cap_max, &x19, &early)) return false;
  if (!FastIlsTimeGspanOk(model, dim, x19)) return false;
  (void)early;
  auto contiguous = [](const IntVar* var) {
    return var->Size() == static_cast<uint64_t>(var->Max() - var->Min() + 1);
  };
  // [dot12] Visits with gaps (several windows): not with breaks (they
  // assume one window) nor soft upper bounds (CP's own cumul optimizer is not
  // exact there: its objective differs from the best schedule); [dot17] span
  // costs and span upper bounds: GapScan.
  bool timed = dim->HasBreakConstraints();
  for (int v = 0; v < num_vehicles; ++v) {
    if (v == 0 && !FastIlsTdtDimOk(model, dim)) return false;  // [d22a]
    // [patch soft] Span cost (wage over the route duration, waiting
    // included): the departure time is then optimized by the fast path.
    if (dim->GetSpanCostCoefficientForVehicle(v) < 0) return false;
    const int64_t cap = dim->vehicle_capacities()[v];
    const IntVar* start_cumul = dim->CumulVar(model.Start(v));
    const IntVar* end_cumul = dim->CumulVar(model.End(v));
    if (!contiguous(start_cumul) || !contiguous(end_cumul)) return false;
    // [patch soft] With a span cost the end cumul must not force waiting at
    // the end ([dot19] unless handled with the extra time costs).
    // [dot19] Both handled with the extra time costs.
    if (!x19 && dim->GetSpanCostCoefficientForVehicle(v) > 0 &&
        end_cumul->Min() > std::max<int64_t>(0, start_cumul->Min())) {
      return false;
    }
    // Empty route feasible.
    const int64_t t0 = std::max<int64_t>(0, start_cumul->Min());
    const int64_t t1 = std::min(cap, end_cumul->Max());
    if (t0 > std::min(cap, start_cumul->Max())) return false;
    if (CapAdd(t0, dim->GetTransitValue(model.Start(v), model.End(v), v)) >
            t1 ||
        end_cumul->Min() > t1) {
      return false;
    }
  }
  const int num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls; ++i) {
    if (dim->HasCumulVarPiecewiseLinearCost(i)) return false;
    // [patch soft] Soft upper bounds (lateness cost) on visits, coefficient
    // >= 0 (route start / end rejected above).
    if (dim->HasCumulVarSoftUpperBound(i) &&
        dim->GetCumulVarSoftUpperBoundCoefficient(i) < 0) {
      return false;
    }
    timed |= dim->HasCumulVarSoftUpperBound(i);
    if (i < static_cast<int64_t>(dim->forbidden_intervals().size()) &&
        dim->forbidden_intervals()[i].NumIntervals() > 0) {
      return false;
    }
  }
  for (int64_t i = 0; i < size; ++i) {
    const IntVar* slack = dim->SlackVar(i);
    if (slack->Min() != 0 || (!x19 && slack->Max() < cap_max)) return false;
    if (model.IsStart(i)) continue;
    const IntVar* cumul = dim->CumulVar(i);
    if (!contiguous(cumul) && timed) {
      FastIlsNote("multi-interval time windows with breaks or soft upper "  // [d25a]
                  "bounds", "unsupported");
      if (std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
        fprintf(stderr, "fastils: multi-interval time windows with breaks or "
                        "soft upper bounds unsupported\n");
      }
      return false;
    }
    if (cap_min != cap_max && cumul->Max() > cap_min) return false;
    if (cumul->Min() > std::min(cumul->Max(), cap_min)) return false;
  }
  // [dot13] Route duration limits (SetSpanUpperBoundForVehicle).
  if (!FastIlsSpanUbSupported(model, dim)) return false;
  return IsLengthFastIlsDimension(model, dim);
}

}  // namespace
