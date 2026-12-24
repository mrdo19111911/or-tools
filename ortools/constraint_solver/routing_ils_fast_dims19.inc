// Fragment of routing_ils.cc (textual include): [dot19] model checks of the
// extra time costs of the time dimension (early arrival, start / end soft
// bounds, overtime, waiting limits and waiting cost) and of a global span cost
// on the time dimension. See routing_ils_fast_tcost19.inc.
namespace {

// [dot19] With one vehicle in the model CP's global span cost is coef x the
// sum of transits_ (fixed transits + slacks) = coef x the route duration
// (routing.cc SetupGlobalSpanCost): the transit part is in the gs matrices,
// the waiting part a span cost (wage) handled with the extra time costs.
int64_t FastIlsGspan1(const RoutingModel& model, const RoutingDimension* dim) {
  return model.vehicles() == 1
             ? std::max<int64_t>(0, dim->global_span_cost_coefficient())
             : 0;
}

// True if some extra time cost / limit of dim is set (*early: some cost
// decreasing in a visit or end time); false with a "fastils: ..." reason if
// one is not handled. cap_max: the largest vehicle capacity.
bool FastIlsTime19Ok(const RoutingModel& model, const RoutingDimension* dim,
                     int64_t cap_max, bool* x19, bool* early) {
  *x19 = false;
  *early = false;
  bool ot = false;
  if (dim->HasQuadraticCostSoftSpanUpperBounds()) {
    return FastIlsWhy("quadratic soft span upper bounds");
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (dim->GetSlackCostCoefficientForVehicle(v) < 0) {
      return FastIlsWhy("negative slack cost");
    }
    *x19 |= dim->GetSlackCostCoefficientForVehicle(v) > 0;
    if (dim->HasSoftSpanUpperBounds()) {
      const auto bc = dim->GetSoftSpanUpperBoundForVehicle(v);
      if (bc.cost < 0 || bc.bound < 0) {
        return FastIlsWhy("negative soft span upper bound");
      }
      ot |= bc.cost > 0 && bc.bound < std::numeric_limits<int64_t>::max();
    }
    const int64_t span_cost =
        CapAdd(CapAdd(dim->GetSpanCostCoefficientForVehicle(v),
                      dim->GetSlackCostCoefficientForVehicle(v)),
               FastIlsGspan1(model, dim));
    *x19 |= FastIlsGspan1(model, dim) > 0;
    const IntVar* start = dim->CumulVar(model.Start(v));
    const IntVar* end = dim->CumulVar(model.End(v));
    // A waiting cost with an end cumul min forcing waiting at the end.
    if (span_cost > 0 && end->Min() > std::max<int64_t>(0, start->Min())) {
      *x19 = true;
    }
    // Empty route: the start waiting limit must reach the end cumul min.
    const int64_t w0 = dim->SlackVar(model.Start(v))->Max();
    if (CapAdd(CapAdd(start->Max(), w0),
               dim->GetTransitValue(model.Start(v), model.End(v), v)) <
        end->Min()) {
      return FastIlsWhy("empty route infeasible (start waiting limit)");
    }
    for (const int64_t i : {model.Start(v), model.End(v)}) {
      if (dim->HasCumulVarSoftUpperBound(i)) {
        if (dim->GetCumulVarSoftUpperBoundCoefficient(i) < 0) {
          return FastIlsWhy("negative soft upper bound coefficient");
        }
        *x19 = true;
      }
    }
  }
  *x19 |= ot;
  const int num_cumuls = dim->cumuls().size();
  for (int64_t i = 0; i < num_cumuls; ++i) {
    if (!dim->HasCumulVarSoftLowerBound(i)) continue;
    const int64_t coef = dim->GetCumulVarSoftLowerBoundCoefficient(i);
    if (coef < 0) return FastIlsWhy("negative soft lower bound coefficient");
    if (coef == 0) continue;
    *x19 = true;
    if (!model.IsStart(i)) *early = true;  // visit or route end
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    const IntVar* slack = dim->SlackVar(i);
    if (slack->Min() != 0) return FastIlsWhy("slack min > 0");
    if (slack->Max() < cap_max) *x19 = true;  // waiting limit
  }
  if (!*x19) return true;
  if (dim->HasBreakConstraints()) {
    return FastIlsWhy(
        "breaks with early-arrival / overtime / waiting costs or limits");
  }
  bool sub = false;
  for (int v = 0; v < model.vehicles(); ++v) {
    sub |= FastIlsUcSpanUb(model, dim, v) < dim->vehicle_capacities()[v];  // [d25c]
  }
  if (*early && (ot || sub)) {
    return FastIlsWhy(
        "soft lower bounds with overtime or a route duration limit");
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i)) continue;
    const IntVar* c = dim->CumulVar(i);
    if (c->Size() != static_cast<uint64_t>(c->Max() - c->Min() + 1)) {
      return FastIlsWhy(
          "multi-interval time windows with early-arrival / overtime / "
          "waiting costs or limits");
    }
  }
  return true;
}

// Global span cost on the time dimension: with one vehicle the model costs
// coefficient x the route transits (RoutingDimension::SetupGlobalSpanCost),
// otherwise max end - min start over the used routes, handled only when the
// windows never bind (every visit window contains [s, max end max], all
// routes may start at s = the common start cumul min, end min <= s) and
// without any other time cost or limit: every route then runs without
// waiting from s and the global span is the longest route duration.
bool FastIlsTimeGspanOk(const RoutingModel& model, const RoutingDimension* dim,
                        bool x19) {
  if (dim->global_span_cost_coefficient() == 0) return true;
  if (dim->global_span_cost_coefficient() < 0) {
    return FastIlsWhy("negative global span cost");
  }
  if (model.vehicles() == 1) {
    if (dim->HasBreakConstraints()) {
      return FastIlsWhy("global span on the time dimension with breaks");
    }
    return true;
  }
  const char* why = "global span on the time dimension with time windows";
  if (x19 || dim->HasBreakConstraints()) {
    return FastIlsWhy("global span on the time dimension with other time costs");
  }
  const int64_t s = std::max<int64_t>(0, dim->CumulVar(model.Start(0))->Min());
  int64_t end_max = 0;
  for (int v = 0; v < model.vehicles(); ++v) {
    const IntVar* start = dim->CumulVar(model.Start(v));
    const IntVar* end = dim->CumulVar(model.End(v));
    if (std::max<int64_t>(0, start->Min()) != s || start->Max() < s ||
        end->Min() > s) {
      return FastIlsWhy(why);
    }
    end_max = std::max(end_max, std::min(end->Max(), dim->vehicle_capacities()[v]));
  }
  for (int64_t i = 0; i < model.Size(); ++i) {
    if (model.IsStart(i)) continue;
    const IntVar* c = dim->CumulVar(i);
    if (c->Min() > s || c->Max() < end_max) return FastIlsWhy(why);
    if (dim->HasCumulVarSoftUpperBound(i)) return FastIlsWhy(why);
  }
  return true;  // no waiting: any span cost is in the arc costs
}

}  // namespace
