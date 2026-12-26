// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the search
// monitors of the user, by what has to be done with them.
namespace {

struct FastIlsTcMonitors {
  std::vector<SearchLimit*> limits;    // polled by the search
  std::vector<SearchMonitor*> calls;   // called at better and better solutions
  bool others = false;                 // some that would have to see a real search
};

// `all`: without those that the parameters ask for. `at_solution`: those of
// AddAtSolutionCallback. unlisted: the model may have added one of its own that
// cannot be told from those of the user.
FastIlsTcMonitors FastIlsTcSortMonitors(const RoutingModel& model,
                                        const std::vector<SearchMonitor*>& all,
                                        const std::vector<SearchMonitor*>& at_solution,
                                        bool unlisted) {
  FastIlsTcMonitors out;
  int others = unlisted ? -1 : 0;
  for (SearchMonitor* const mon : all) {
    if (FastIlsTcOwnMonitor(&model, mon)) continue;
    if (SearchLimit* const limit = dynamic_cast<SearchLimit*>(mon); limit != nullptr) {
      out.limits.push_back(limit);
    } else if (absl::c_linear_search(at_solution, mon) ||
               dynamic_cast<SearchLog*>(mon) != nullptr) {
      out.calls.push_back(mon);
    } else {
      ++others;
    }
  }
  out.others = others > 0;
  return out;
}

}  // namespace
