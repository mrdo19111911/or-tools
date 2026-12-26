// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: shifts, breaks and
// costs of the vehicles, and the features of the model outside the dimensions.
namespace {

// Start, end and begin of the break of vehicle v if unused. False: impossible.
bool FastIlsTcEmpty(const FastIlsTc& m, int v, std::array<int64_t, 3>* out) {
  const RoutingModel& model = m.model;
  const RoutingDimension& t = *m.time;
  const int64_t start = model.Start(v), end = model.End(v);
  const IntVar *const cs = t.CumulVar(start), *const ce = t.CumulVar(end);
  const int64_t way = FastIlsTcWay(m, v, start, end);
  const int64_t last = std::min(ce->Max(), t.vehicle_capacities()[v]);
  const int64_t most = CapAdd(way, t.SlackVar(start)->Max());
  const IntervalVar* const b =
      t.HasBreakConstraints() && !t.GetBreakIntervalsOfVehicle(v).empty()
          ? t.GetBreakIntervalsOfVehicle(v)[0]
          : nullptr;
  if (b == nullptr || !b->MayBePerformed()) {
    const int64_t e = std::max(ce->Min(), CapAdd(cs->Min(), way));
    *out = {cs->Min(), e, 0};
    return e <= last && e - cs->Min() <= most;
  }
  const int64_t lo = b->StartMin(), hi = b->StartMax(), dur = b->DurationMin();
  const int before = t.GetPreTravelEvaluatorOfVehicle(v);
  const int64_t pre = before < 0 ? 0 : model.TransitCallback(before)(start, end);
  // Break after the end, before the start, on the way: as early as can be.
  for (const int64_t s0 : {cs->Min(), CapAdd(lo, dur), CapSub(lo, way), CapSub(lo, pre), cs->Max()}) {
    const int64_t s = std::clamp(s0, cs->Min(), cs->Max());
    for (const int64_t e0 : {CapAdd(s, way), CapAdd(CapAdd(s, way), dur), CapAdd(CapAdd(s, pre), dur),
                             CapAdd(lo, dur)}) {
      const int64_t e = std::max({ce->Min(), CapAdd(s, way), e0});
      if (e > last || e - s > most) continue;
      for (const int64_t at : {lo, e, CapAdd(s, pre)}) {
        const int64_t x = std::clamp(at, lo, hi);
        if (dur == 0 ? x <= s || x >= CapAdd(s, pre)
                     : CapAdd(x, dur) <= s || x >= e ||
                           (x >= CapAdd(s, pre) && CapAdd(x, dur) <= e && e - s >= way + dur)) {
          *out = {s, e, x};
          return true;
        }
      }
    }
  }
  return false;
}

// Break of vehicle v. waits: the vehicle waits at its start as long as it wants;
// fixed: the start is.
bool FastIlsTcBreak(FastIlsTc* m, int v, bool waits, bool fixed) {
  const RoutingDimension& t = *m->time;
  const std::string name = absl::StrCat("vehicle ", v, ": ");
  TcVehicle& out = m->d.vehicles[v];
  const int64_t from = t.CumulVar(m->model.Start(v))->Min();
  const int64_t last = std::min(t.CumulVar(m->model.End(v))->Max(), std::max(from, kFastIlsTcFar));
  if (!t.HasBreakConstraints()) return true;
  const auto& breaks = t.GetBreakIntervalsOfVehicle(v);
  if (!t.GetBreakDistanceDurationOfVehicle(v).empty()) {
    return m->Fail(name + "breaks after a time without one");
  }
  if (breaks.empty()) return true;
  const IntervalVar* const b = breaks[0];
  if (!m->breaks.insert({b, v}).second) return m->Fail(name + "break shared with another");
  if (breaks.size() > 1) return m->Fail(name + "several breaks");
  if (!FastIlsTcPlain(b)) return m->Fail(name + "break made from another interval");
  if (!b->MustBePerformed() || b->DurationMin() != b->DurationMax()) {
    return m->Fail(name + "optional break or variable duration");
  }
  out.has_break = b->DurationMin() > 0;
  out.brk_dur = b->DurationMin();
  out.brk_lo = b->StartMin();
  out.brk_hi = std::min(b->StartMax(), std::max(last, out.brk_lo));
  if (t.GetPostTravelEvaluatorOfVehicle(v) != -1) return m->Fail(name + "post-travel times");
  if (!out.has_break) return true;
  if (waits && out.brk_lo < from) {
    // Over before the start, else inside the route: it is not left later.
    if (out.brk_lo + out.brk_dur <= from) {
      out.has_break = false;
    } else if (fixed && out.brk_hi >= from) {
      out.brk_lo = from;
    } else {
      return m->Fail(name + "break around a bounded start");
    }
  }
  return true;
}

// Shift, costs and break of vehicle v; the arcs are set later.
bool FastIlsTcVehicle(FastIlsTc* m, int v) {
  const RoutingModel& model = m->model;
  const RoutingDimension& t = *m->time;
  const IntVar* const start = t.CumulVar(model.Start(v));
  const IntVar* const end = t.CumulVar(model.End(v));
  const std::string name = absl::StrCat("vehicle ", v, ": ");
  TcVehicle& out = m->d.vehicles[v];
  if (!FastIlsRxFull(start) || !FastIlsRxFull(end)) return m->Fail(name + "shift with holes");
  if (end->Min() > start->Min()) return m->Fail(name + "earliest end after the earliest start");
  const int64_t from = start->Min(), to = start->Max();
  const int64_t last = std::min(end->Max(), std::max(from, kFastIlsTcFar));
  // The start can be fixed (fix_start_cumul_to_zero) or bounded: the vehicle then
  // waits there, and leaves (TcRoute::leave) when it wants. Unless that wait is
  // limited or paid: then it leaves at its start.
  const bool waits = to < last;
  const IntVar* const slack = t.SlackVar(model.Start(v));
  if (slack->Min() != 0 || !FastIlsRxFull(slack)) return m->Fail(name + "waiting forced at the start");
  const bool limited = slack->Max() < last - from;
  out.shift_lo = from;
  out.shift_hi = last;
  out.fixed_cost = model.GetFixedCostOfVehicle(v);
  out.time_cost = t.GetSpanCostCoefficientForVehicle(v);
  const bool late = t.HasCumulVarSoftUpperBound(model.End(v));
  const bool fixed_pay = waits && out.time_cost > 0 && from == to && !late;
  const bool exact = limited || (waits && out.time_cost > 0 && !fixed_pay);
  if (limited) out.slack_start = slack->Max();
  if (exact && waits) out.leave_hi = to;
  if (fixed_pay) {  // paid from the start on, whenever it leaves
    out.ot_max = out.shift_hi - from;
    out.ot_cost = std::exchange(out.time_cost, 0);
    out.shift_hi = from;
  } else if (late) {
    const int64_t from = t.GetCumulVarSoftUpperBound(model.End(v));
    out.ot_cost = t.GetCumulVarSoftUpperBoundCoefficient(model.End(v));
    if (from < start->Min() || out.ot_cost < 0) return m->Fail(name + "soft end bound");
    if (from < out.shift_hi && out.ot_cost > 0) {
      out.ot_max = out.shift_hi - from;
      out.shift_hi = from;
    } else {
      out.ot_cost = 0;
    }
  }
  m->last = std::max(m->last, last);
  m->first = v == 0 ? from : std::min(m->first, from);
  // An unused vehicle costs nothing here, but must have a schedule.
  if (!FastIlsTcEmpty(*m, v, &m->empty.emplace_back())) {
    return m->Fail(name + "no schedule for the empty route");
  }
  for (const RoutingDimension* const dim : m->loads) {
    m->d.capacity.push_back(dim->vehicle_capacities()[v]);
  }
  return FastIlsTcBreak(m, v, waits && !exact, from == to);
}

// Features of the model outside the dimensions.
bool FastIlsTcFeatures(FastIlsTc* m) {
  const RoutingModel& model = m->model;
  if (model.HasTypeRegulations()) return m->Fail("visit type rules");
  if (!model.GetResourceGroups().empty()) return m->Fail("resource groups");
  if (model.GetNumberOfSoftSameVehicleConstraints() != 0) return m->Fail("soft same vehicle");
  if (!model.GetOrderedActivityGroups().empty()) return m->Fail("ordered activity groups");
  if (!(model.*FastIlsRxRouteMember(FastIlsRxRouteTag{})).empty()) {
    return m->Fail("route constraints");
  }
  for (const auto& [name, costs] : FastIlsEnergyCosts(model)) {
    if (FastIlsEnergyActive(costs)) return m->Fail("energy costs");
  }
  FastIlsLocks locks;
  const char* unused = nullptr;
  if (!FastIlsReadLocks(model, &locks, &unused) || locks.any) return m->Fail("locks");
  if (model.GetMaximumNumberOfActiveVehicles() < model.vehicles()) {
    return m->Fail("limit on the number of vehicles");
  }
  for (int v = 0; v < model.vehicles(); ++v) {
    if (model.IsVehicleUsedWhenEmpty(v)) return m->Fail("vehicle used when empty");
    if (model.GetAmortizedLinearCostFactorOfVehicles()[v] != 0 ||
        model.GetAmortizedQuadraticCostFactorOfVehicles()[v] != 0) {
      return m->Fail("amortized vehicle costs");
    }
  }
  return true;
}

}  // namespace
