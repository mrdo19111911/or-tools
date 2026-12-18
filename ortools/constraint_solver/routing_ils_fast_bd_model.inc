// Fragment of routing_ils.cc (textual include): [dot15] interbreak limits
// (SetBreakDistanceDurationOfVehicle) read from the model.
namespace {

// Rejection reasons of FastIlsBreaksSupported (ORT_ILS_FAST_WHY).
const char* FastIlsBdWhy(int why) {
  switch (why) {
    case 2:
      return ": breaks with soft upper bounds and a break distance";
    case 7:
      return ": several break distance rules on a vehicle";
    case 8:
      return ": break distance limit out of range";
    case 9:
      return ": break with variable duration or invalid start range";
    case 10:
      return ": break distance with span costs";
    case 11:
      return ": optional breaks with a break distance";
    case 12:
      return ": breaks with soft upper bounds, more than 3 on a vehicle";
    default:
      return "";
  }
}

// Interbreak rule of vehicle v (one at most, reason 7): out->xlim and the
// breaks in index order (x*, see FastIlsBreaks). Breaks must be mandatory
// (reason 11): with an optional one the cumul scheduler drops the rule
// (routing_lp_scheduling.cc, "support optional intervals"), so solutions
// would not be restored reliably. The relaxation (a, b, dur) stays empty.
bool FastIlsBdOfVehicle(const RoutingDimension* dim, int v,
                        FastIlsBreaks* out, int* why) {
  out->xlim = -1;
  for (auto* x : {&out->xa, &out->xb, &out->xdur}) x->clear();
  out->xopt.clear();
  out->xel.clear();
  const auto& rules = dim->GetBreakDistanceDurationOfVehicle(v);
  if (rules.empty()) return true;
  if (rules.size() > 1) {
    *why = 7;
    return false;
  }
  constexpr int64_t kMaxTime = int64_t{1} << 50;
  const auto [limit, min_dur] = rules[0];
  if (limit < 0 || limit > kMaxTime) {
    *why = 8;
    return false;
  }
  for (const IntervalVar* iv : dim->GetBreakIntervalsOfVehicle(v)) {
    if (!iv->MustBePerformed()) {
      *why = 11;
      return false;
    }
    if (iv->DurationMin() != iv->DurationMax() || iv->DurationMin() < 0 ||
        iv->DurationMin() > kMaxTime || iv->StartMin() > iv->StartMax() ||
        iv->StartMin() < -kMaxTime || iv->StartMax() > kMaxTime) {
      *why = 9;
      return false;
    }
    const bool opt = false;
    const bool el = iv->DurationMax() >= min_dur;
    out->xa.push_back(iv->StartMin());
    out->xb.push_back(iv->StartMax());
    out->xdur.push_back(iv->DurationMin());
    out->xopt.push_back(opt);
    out->xel.push_back(el);
  }
  out->xlim = limit;
  return true;
}

// Empty route of vehicle v (start -> end) feasible with its interbreak rule
// (br: smax, emin, svc[0] set).
bool FastIlsBdEmptyOk(const RoutingModel& model, const RoutingDimension* dim,
                      int v, const FastIlsBreaks& br) {
  if (br.xlim < 0) return true;
  const IntVar* start_cumul = dim->CumulVar(model.Start(v));
  const IntVar* end_cumul = dim->CumulVar(model.End(v));
  const int64_t cap = dim->vehicle_capacities()[v];
  const FastIlsBdLeg g{dim->GetTransitValue(model.Start(v), model.End(v), v),
                       br.svc[0], br.emin, std::min(cap, end_cumul->Max()),
                       0};
  FastIlsBdWork w;
  return FastIlsBdFeasible(br, 0, std::max<int64_t>(0, start_cumul->Min()),
                           [&](int) { return g; }, &w);
}

}  // namespace
