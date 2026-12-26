// TcSolve: checks the data, runs the search (TcRun), checks the answer.
#include "tc_solve.h"

#include <algorithm>
#include <chrono>
#include <cstdio>

#include "tc_convert.h"
#include "tc_prep.h"
#include "tc_retime.h"
#include "tc_run.h"

namespace operations_research::ils_tc {

TcSolution TcSolve(const TcData& data, const TcParams& params,
                   const TcSolution* start,
                   const std::function<bool(int64_t, int64_t)>& poll) {
  const auto t0 = std::chrono::steady_clock::now();
  TcSolution out;
  const std::string bad = TcInvalid(data);
  if (!bad.empty()) return out.status = "invalid data: " + bad, out;
  const std::string no = TcUnsupported(data);
  if (!no.empty()) return out.status = "unsupported: " + no, out;
  auto last = t0;
  const TcPrep prep(data, [&] {
    const auto now = std::chrono::steady_clock::now();
    if (std::chrono::duration<double>(now - t0).count() >= params.seconds) return false;
    if (!poll || std::chrono::duration<double>(now - last).count() < 0.01) return true;
    last = now;
    return poll(INT64_MAX, 0);
  });
  TcRun run(prep, params, poll, t0);
  bool can_hub = false;
  for (const TcOrder& o : data.orders) can_hub |= !o.hubs.empty();
  const bool hubs = params.use_hubs && can_hub;
  if (start != nullptr) {
    TcSolution s = *start;
    std::string error = TcVerify(data, s);
    if (error.rfind("COST", 0) == 0) error.clear();  // only the stated cost
    bool uses = false;
    for (const TcRoute& r : s.routes) {
      for (const TcAct& a : r.acts) uses |= a.kind == kTcDrop;
    }
    if (!error.empty() || (uses && !hubs)) start = nullptr;
  }
  if (prep.N > 0 && prep.V > 0) {
    run.Start(start);
    // A short search without hubs and one with all through hubs, then on from
    // the better one, or a race of both and of others (TcRace); the last quarter
    // or less cools it down for good. A plan given is only improved.
    const double n = prep.N;  // about 2.5e6 / n steps per second
    const double steps = params.max_iters > 0
                             ? static_cast<double>(params.max_iters) / n
                             : params.seconds * 2.5e6 / (n * n);
    const double to = steps < 400 ? 0.85 : 0.75;
    if (start != nullptr) {
      run.Phase(hubs, to, 0.15);
    } else if (steps < 150) {
      // Too few steps for two searches: only improve the first plan, and with
      // hubs early only if it leaves orders out.
      run.Phase(false, 0.3 * to, 0.15);
      if (hubs && run.Complete()) run.Phase(false, 0.9 * to, 0.15);
      run.Phase(hubs, to, 0.15);
    } else {
      run.Again(false, 0.1, 0.15);
      // As many ways to follow as get enough steps in the first round.
      auto ways = [&] {
        const double steps = run.StepsPerOrder();
        int k = 1;
        for (int rounds = 2; k < 8 && steps > 100.0 * k * rounds; ++rounds) k *= 2;
        return k;
      };
      int num = ways();
      // Orders left out ask for hubs at any rate: then go on from this plan, if
      // there is no time for more.
      if (hubs && (num > 1 || run.Complete())) {
        run.Again(true, num > 2 ? 0.2 : 0.25, 0.15);
        if (run.HubsPay()) num = std::min(num, ways());  // slower with hubs
      }
      if (num > 1) {
        run.Race(to, num, 0.15);
      } else {
        run.Phase(hubs && run.HubsPay(), to, 0.15);
      }
    }
    run.Phase(hubs && run.BestUsesHub(), 1.0, 0.05);
    out = TcExport(prep, run.Finish());
  } else {
    for (int o = 0; o < prep.N; ++o) {
      out.dropped.push_back(o), out.cost += prep.miss[o];
    }
  }
  out.iters = run.iters();
  int left = 0;
  for (const int o : out.dropped) left += data.orders[o].mandatory;
  if (start != nullptr) {  // never worse than what was given
    TcSolution s = *start;
    s.status = "ok", s.iters = out.iters;
    if (TcVerify(data, s).empty() && (left > 0 || s.cost < out.cost)) {
      s.seconds = run.Seconds();
      return s;
    }
  }
  if (left > 0) {
    out.cost -= left * prep.big;
    out.status = "no solution: " + std::to_string(left) +
                 " mandatory orders left out";
  } else {
    const std::string error = TcVerify(data, out);
    out.status = error.empty() ? "ok" : "internal error: " + error;
  }
  out.seconds = run.Seconds();
  return out;
}

bool TcRetime(const TcData& data, double seconds, TcSolution* s) {
  if (!TcInvalid(data).empty()) return false;
  const auto t0 = std::chrono::steady_clock::now();
  auto stop = [&] {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
               .count() >= seconds;
  };
  const TcPrep prep(data, [&] { return !stop(); });
  TcSolution out;
  if (stop() || !TcRetimed(prep, *s, stop, &out)) return false;
  if (!TcVerify(data, out).empty()) return false;
  out.status = "ok";
  *s = std::move(out);
  return true;
}
}  // namespace operations_research::ils_tc
