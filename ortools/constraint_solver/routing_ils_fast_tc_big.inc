// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the search to use:
// the whole problem at once (TcSolve) or, for many orders, one group of routes at
// a time (TcSolveBig). Both have one contract, see tc_solve.h.
namespace {

// brief: a short search, only to have a plan to check.
TcSolution FastIlsTcSearch(const TcData& data, const TcParams& params, bool brief,
                           const TcSolution* start,
                           const std::function<bool(int64_t, int64_t)>& poll) {
  const BigOptions options;
  if (brief || static_cast<int>(data.orders.size()) < options.min_orders) {
    return TcSolve(data, params, start, poll);
  }
  // Too little time for more than a first plan (2.5e6 / n steps per second).
  const double n = static_cast<double>(data.orders.size());
  if (params.max_iters <= 0 && params.seconds * 2.5e6 < 2 * n * n) {
    return TcSolve(data, params, start, poll);
  }
  return TcSolveBig(data, params, options, start, poll);
}

}  // namespace
