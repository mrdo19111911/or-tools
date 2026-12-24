// Fragment of routing_ils.cc (textual include): [d25m] order and time of the
// searches for a first solution in RoutingModel::SolveWithIlsFastPath.
//
// Not strict: if the original search finds a first solution within the time
// limit, so must this one. The strategies of the fast path only get what it
// can spare:
//   1. small models: kFastIlsOwnShare of the time, each strategy half of what
//      is left of it. Nearly always enough, and with the rest of the time the
//      original search solves nearly the same models (99.9% of 2163);
//   2. the original search, all the time left;
//   3. if it gave up before: all but the last strategy within half of the time
//      left, a tenth for the last one;
//   4. all the time left to the strategy that was cut.
// Strict: 3, the original search (60% of the time left if a strategy was cut),
// 4.
//
// `run(strategy)` solves with the fast path from this strategy; true: no
// solution, another first solution may help. `run_plain(deadline)` does it
// from the first solution of the original search; true: there is none.
constexpr int kFastIlsQuickFirst = 200;  // indices
constexpr double kFastIlsOwnShare = 0.3;

template <typename Run, typename RunPlain>
void FastIlsFindFirst(
    const std::vector<FirstSolutionStrategy::Value>& strategies, bool strict,
    bool small, absl::Time end, FastIlsModelState* state, const Run& run,
    const RunPlain& run_plain) {
  const int last = static_cast<int>(strategies.size()) - 1;
  // Runs the strategies until absl::Now() >= limit. False: solved or hopeless;
  // *cut: the one stopped by the time, -1 if none.
  const auto all = [&](int* cut) {
    const absl::Duration left = end - absl::Now();
    const absl::Time limit = absl::Now() + 0.5 * left;
    bool go_on = true;
    *cut = -1;
    for (int i = 0; i <= last && *cut < 0 && go_on; ++i) {
      state->first_deadline =
          i == last ? std::min(limit, absl::Now() + 0.1 * left) : limit;
      go_on = run(strategies[i]);
      if (absl::Now() >= state->first_deadline) *cut = i;
    }
    state->first_deadline = absl::InfiniteFuture();
    return go_on;
  };
  int cut = -1;
  if (strict) {
    if (!all(&cut)) return;
    const absl::Duration left = end - absl::Now();
    if (left <= absl::ZeroDuration() ||
        !run_plain(absl::Now() + (cut < 0 ? 1.0 : 0.6) * left)) {
      return;
    }
  } else {
    if (small) {
      const absl::Time stop =
          absl::Now() + kFastIlsOwnShare * (end - absl::Now());
      bool go_on = true;
      for (int i = 0; i <= last && go_on; ++i) {
        state->first_deadline =
            i == last ? stop : absl::Now() + 0.5 * (stop - absl::Now());
        go_on = run(strategies[i]);
      }
      state->first_deadline = absl::InfiniteFuture();
      if (!go_on) return;
    }
    if (!run_plain(end) || end <= absl::Now() || !all(&cut)) return;
  }
  for (int i = cut; i >= 0 && i <= last; ++i) {
    if (!run(strategies[i])) return;
  }
}
