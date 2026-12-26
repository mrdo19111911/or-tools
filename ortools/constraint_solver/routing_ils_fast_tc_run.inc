// Fragment of RoutingModel::SolveWithIlsFastPath (textual include in
// routing_ils_fast_tc_glue.inc): [d27d] a model that was read: the searches
// (FastIlsTcStages) and the return of what they found.
status_ = RoutingSearchStatus::ROUTING_NOT_SOLVED;
const FastIlsTcCall tc_call{.model = *this,
                            .m = *tc,
                            .writer = tc_writer,
                            .monitors = tc_monitors,
                            .solution_limit = parameters.solution_limit(),
                            .interrupted = interrupt_cp_,
                            .seed = static_cast<uint64_t>(ils_random_seed_),
                            .stops = tc_stops,
                            .strict = strict,
                            .progress = GetIlsFastProgressCallback(this),
                            .iterations = &ils_iterations_};
FastIlsTcSearcher tc_search(tc_call, FastIlsTcStartFrom(*tc, assignments, tc_left));
const bool tc_start_given = tc_search.best().s.status == "ok";
// Checking the solution and writing it back takes time too.
const absl::Duration tc_ending =
    static_cast<int>(tc->d.orders.size()) < BigOptions().min_orders
        ? absl::ZeroDuration()
        : std::min(0.1 * tc_left(), absl::Microseconds(50) * tc->d.orders.size());
const absl::Duration tc_time =
    tc_left() - tc_ending - absl::Microseconds(200) -
    absl::Nanoseconds(500) * static_cast<double>(Size() * (dimensions_.size() + 1));
FastIlsTcStages(tc_call, &tc_search, absl::ToDoubleSeconds(tc_time)).Run();
const auto tc_late = [&]() { return tc_left() <= tc_ending + 0.03 * tc_total + absl::Milliseconds(2); };
const FastIlsTcBest& tc_best = tc_search.best();
FastIlsTcTeller& tc_teller = tc_search.teller();
tc_told = tc_teller.cost();
bool tc_wrong = tc_search.wrong();
std::string tc_error = tc_search.error();
// The best plan that was checked, even if a later one is wrong; but not one the
// user gave if there is time for the other ways, which start from it too.
const bool tc_use = tc_best.given && (!tc_wrong || strict || tc_left() < 0.5 * tc_total);
if (tc_wrong && tc_use) LOG(WARNING) << "Fast ILS, 2E-VRP: " << tc_error;
const absl::Time tc_end = absl::Now();
const double tc_searched = tc_search.Seconds();
Assignment* tc_found = nullptr;
if (tc_use) {
  tc_error.clear();
  std::unique_ptr<Assignment> last = tc_teller.TakeLast();
  tc_found = last != nullptr && tc_told == tc_best.s.cost
                 ? solver_->RevAlloc(last.release())
                 : tc_writer.Write(tc_best.plan, tc_best.s.cost, &tc_error);
  tc_wrong = tc_found == nullptr;
}
FastIlsTcSay(": read %.3f ms, search %.3f ms, write %.3f ms", absl::ToDoubleMilliseconds(tc_read),
             1000 * tc_searched, absl::ToDoubleMilliseconds(absl::Now() - tc_end));
if (tc_teller.on()) {
  FastIlsTcSay(": %d solutions told, %.3f ms", tc_teller.count(),
               absl::ToDoubleMilliseconds(tc_search.telling()));
}
if (tc_found != nullptr) {
  tc_search.ReportBest();
  log("2E-VRP search", "solved");
  // Fewer steps than orders: only a first plan, or a part of it.
  const bool brief = !tc_search.stopped() && tc_late() && !tc_start_given &&
                     tc_search.iters() < static_cast<int64_t>(tc->d.orders.size());
  if (brief) tc_note.Set("no time left to improve the first solution");
  return tc_return(tc_found, brief);
}
if (!tc_wrong && (tc_search.stopped() || tc_late())) {
  if (Assignment* const found = tc_nothing()) {
    if (!tc_search.stopped()) tc_note.Set("no time left to search, all orders are left out");
    return tc_return(found, !tc_search.stopped());
  }
}
tc_note.Set(tc_error);
// Wrong: the model was not understood, it is treated as refused.
if (strict || !tc_wrong) {
  state.failure = tc_wrong ? FastIlsFailure::kCheckFailed : FastIlsFailure::kNoFirstSolution;
  status_ = tc_wrong    ? RoutingSearchStatus::ROUTING_NOT_SOLVED
            : tc_late() ? RoutingSearchStatus::ROUTING_FAIL_TIMEOUT
                        : RoutingSearchStatus::ROUTING_FAIL;
  LOG(ERROR) << "Fast ILS, 2E-VRP, no solution returned: " << tc_error;
  return nullptr;
}
