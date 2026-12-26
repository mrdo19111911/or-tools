// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: FastIlsTcRead, the
// whole recognition, step by step.
namespace {

// Enough is known to check a plan: whether the constraints can be evaluated is
// found out here, on the plan that leaves everything out.
bool FastIlsTcCheckable(FastIlsTc* m) {
  m->source = std::make_shared<FastIlsTcSource>(*m);
  FastIlsTcPlan plan;
  FastIlsTcToPlan(*m, TcSolution(), &plan);
  bool unknown = false;
  m->source->Broken(plan, &unknown, /*all=*/true);
  if (unknown) return m->Fail("user constraint that the final check cannot evaluate");
  return m->checkable = true;
}

// extra: intervals the user wants in the solutions. given: solutions to start from.
// interrupted: the reading stops as if there was no time left.
std::unique_ptr<FastIlsTc> FastIlsTcRead(const RoutingModel& model, absl::Time deadline,
                                         const std::vector<IntervalVar*>& extra,
                                         const std::vector<const Assignment*>& given,
                                         const std::atomic<bool>* interrupted) {
  auto out = std::make_unique<FastIlsTc>(model);
  FastIlsTc* const m = out.get();
  m->idle.assign(model.Size() + model.vehicles(), 0);
  m->shift.assign(model.Size() + model.vehicles(), 0);
  m->d.vehicles.resize(model.vehicles());
  std::vector<FastIlsTcSync> sync;
  std::vector<int64_t> dock;
  absl::Time last = absl::Now();
  std::string steps;  // of the reading, in microseconds
  const auto step = [&](const char* name, bool ok) {
    const absl::Time now = absl::Now();
    absl::StrAppend(&steps, " ", name, " ", absl::ToInt64Microseconds(now - last));
    last = now;
    if (ok && m->Late()) return m->Fail("no time left to read the model");
    return ok;
  };
  FastIlsTcWork work(m);
  const auto vehicles = [&]() {
    for (int v = 0; v < model.vehicles(); ++v) {
      if (!FastIlsTcVehicle(m, v)) return false;
    }
    return true;
  };
  const auto read = [&]() {
    if (model.vehicles() == 0) return m->Fail("no vehicle");
    return step("features", FastIlsTcFeatures(m)) &&
           step("orders", FastIlsTcOrders(m) && FastIlsTcHubOnly(m, /*rules=*/false)) &&
           step("constraints", FastIlsTcCollect(m, extra) && FastIlsTcHubOnly(m, false)) &&
           step("disjunctions", FastIlsTcDisjunctions(m)) &&
           step("dimensions", FastIlsTcDims(m)) &&
           step("rules", FastIlsTcSortTops(m, &sync) && FastIlsTcHubOnly(m, true) &&
                             FastIlsTcGroups(m) && FastIlsTcOrderRules(m)) &&
           step("vehicles", vehicles()) && step("intervals", work.Read(&dock)) &&
           step("check", FastIlsTcOpen(m) && FastIlsTcRest(m, sync) && FastIlsTcCheckable(m));
  };
  // If no visit may be served there is nothing to search.
  const auto some = [&]() { return !m->visits.empty(); };
  const auto times = [&]() {
    return step("work", FastIlsTcShift(m, dock)) &&
           step("windows", FastIlsTcWindows(m) && FastIlsTcNeverOpen(m));
  };
  const auto places = [&]() {
    return step("locations", FastIlsTcLocations(m, dock, FastIlsTcLimits(m).Tags())) &&
           step("arcs", FastIlsTcArcs(m, FastIlsTcGivenArcs(model, given)).Run()) &&
           step("hubs", FastIlsTcPlacesOut(m, sync)) &&
           step("limits", FastIlsTcLimits(m).Read() && FastIlsTcShrink(m));
  };
  // First what it takes to know the plan that leaves all orders out, however
  // little time there is: it is returned if there is none left for the rest.
  const auto in_time = [&]() {
    m->deadline = deadline;
    m->interrupted = interrupted;
    return !m->Late() || m->Fail("no time left to read the model");
  };
  if (read() && some() && in_time() && times() && some() && places()) {
    std::string bad = TcInvalid(m->d);
    if (!bad.empty()) m->Fail("numbers out of the range of the search: " + bad);
    bad = TcUnsupported(m->d);
    if (!bad.empty()) m->Fail("not supported by the search: " + bad);
  }
  if (m->late && m->why.empty()) m->Fail("no time left to read the model");
  if (m->stopped) m->why = "stopped while the model was read";
  FastIlsTcSay(" read, us:%s", steps);
  return out;
}

}  // namespace
