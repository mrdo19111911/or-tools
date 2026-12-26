// TcSolveBig: a first run on the whole problem, then BigRunner.
#include "big_solve.h"

#include <algorithm>
#include <chrono>
#include <string>

#include "big_run.h"

namespace operations_research::ils_tc {

namespace {

// TcSolve looks for a plan that lives on hubs only with 150 steps per order or
// more (its `few`), and such a plan is not found later from one without hubs.
// So the first run gets that many, if they are not most of the budget.
double FirstShare(const TcData& data, const TcParams& params,
                  const BigOptions& options) {
  bool hubs = false;
  for (const TcOrder& o : data.orders) hubs |= !o.hubs.empty();
  if (!hubs || !params.use_hubs) return options.first;
  const double n = static_cast<double>(data.orders.size());
  const double steps = params.max_iters > 0
                           ? static_cast<double>(params.max_iters) / n
                           : params.seconds * 2.5e6 / (n * n);
  const double share = std::max(options.first_hub, 155 / steps);
  return share <= 0.6 ? share : options.first;
}

}  // namespace

TcSolution TcSolveBig(const TcData& data, const TcParams& params,
                      const TcSolution* start, const BigRunner::Poll& poll) {
  return TcSolveBig(data, params, BigOptions(), start, poll);
}

TcSolution TcSolveBig(const TcData& data, const TcParams& params,
                      const BigOptions& options, const TcSolution* start,
                      const BigRunner::Poll& poll) {
  // Pay by the hour: the search only guesses it, so costs of parts do not add up.
  bool pay = false;
  for (const TcVehicle& v : data.vehicles) pay |= v.time_cost != 0;
  // Nor are doors or rooms that several locations share, or doors kept, cut up.
  pay |= !data.dock_hold.empty() || !data.dock_group.empty() || !data.stock_group.empty();
  if (pay || static_cast<int>(data.orders.size()) < options.min_orders) {
    return TcSolve(data, params, start, poll);
  }
  const auto t0 = BigRunner::Clock::now();
  bool go = true;
  const double first =
      start == nullptr ? FirstShare(data, params, options) : options.first;
  TcParams p = params;
  p.seconds = params.seconds * first;
  if (params.max_iters > 0) {
    p.seconds = params.seconds;
    p.max_iters = std::max<int64_t>(
        1, static_cast<int64_t>(first * params.max_iters));
  }
  const BigRunner::Poll watch = [&](int64_t b, int64_t i) {
    return go = !poll || poll(b, i);
  };
  TcSolution out = TcSolve(data, p, start, watch);
  const bool partial = out.status.rfind("no solution", 0) == 0;
  if ((out.status != "ok" && !partial) || !go || (params.sink != nullptr && params.sink->ended)) return out;
  BigRunner run(data, params, options, poll, t0, out);
  run.Run();
  TcSolution s = run.best().Export();
  s.iters = run.iters();
  if (!run.stopped() && run.Seconds() < params.seconds) {
    // No group can be separated: the rest of the time on the whole problem.
    p = params;
    p.seconds = params.seconds - run.Seconds();
    if (params.max_iters > 0) p.max_iters = params.max_iters - run.iters();
    TcSolution w = TcSolve(data, p, run.best().left > 0 ? nullptr : &s, poll);
    w.iters += s.iters;
    if (w.status == "ok" && (run.best().left > 0 || w.cost <= s.cost)) s = w;
  }
  const std::string error = TcVerify(data, s);
  s.status = error.empty() ? "ok"
             : run.best().left > 0
                 ? "no solution: " + std::to_string(run.best().left) +
                       " mandatory orders left out"
                 : "internal error: " + error;
  s.seconds = run.Seconds();
  return s;
}
}  // namespace operations_research::ils_tc
