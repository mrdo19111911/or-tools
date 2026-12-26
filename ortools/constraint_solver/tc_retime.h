// Times for routes given without them.
#ifndef TC_RETIME_H_
#define TC_RETIME_H_

#include <algorithm>
#include <cstdint>
#include <functional>
#include <map>
#include <utility>
#include <vector>

#include "tc_convert.h"
#include "tc_exact.h"
#include "tc_polish.h"

namespace operations_research::ils_tc {

// *out: the routes of `s` with times, the cheapest ones if there is time to look
// for them. False: none found before stop().
inline bool TcRetimed(const TcPrep& prep, const TcSolution& s,
                      const std::function<bool()>& stop, TcSolution* out) {
  TcSearch search(prep, 1);
  std::vector<int> all;
  TcLinkRoutes(s, false, &search, &all);
  TcExact exact(prep);
  exact.stop = stop;
  TcPlan plan;
  TcTimes times;
  bool found = false;
  int64_t cost = kTcInf / 2;
  const auto keep = [&] {
    if (found && cost + search.missing >= out->cost) return;
    search.Save(&plan);
    plan.times = times;
    plan.total = cost + search.missing;
    *out = TcExport(prep, plan);
    found = true;
  };
  // First any times, then the best ones for the turns they give, then all turns.
  exact.rough = true, exact.max_nodes = 200000;
  if (!exact.Solve(search.state, search.limits, cost, &times, &cost)) return false;
  keep();
  // Works that find no room at the times of `from` wait, in the order of those.
  const auto improve = [&](const TcSolution& from, int seed) {
    TcSearch timed(prep, seed);
    if (!TcImport(from, &timed)) return;
    TcPolish polish;
    polish.Solve(timed.state, timed.limits, stop, &times, &cost);
    keep();
  };
  improve(*out, 1);
  // The best times if there were room for all, as a guide for the turns.
  exact.rough = false, exact.roomy = true, exact.max_nodes = 2000, cost = kTcInf / 2;
  if (exact.Solve(search.state, search.limits, cost, &times, &cost)) {
    search.Save(&plan);
    plan.times = times;
    const TcSolution guide = TcExport(prep, plan);
    for (int seed = 1; seed <= 64 && !stop(); ++seed) improve(guide, seed);
  }
  // Then two works after each other at a door change their turns.
  for (int64_t before = kTcInf; out->cost < before && !stop();) {
    before = out->cost;
    std::map<int, std::vector<std::pair<int64_t, std::pair<int, int>>>> doors;
    for (size_t r = 0; r < out->routes.size(); ++r) {
      const std::vector<TcAct>& acts = out->routes[r].acts;
      for (size_t i = 0; i < acts.size(); ++i) {
        if (prep.d->docks[acts[i].loc] <= 0) continue;
        doors[acts[i].loc].push_back({acts[i].t, {r, i}});
      }
    }
    for (auto& [loc, works] : doors) {
      std::sort(works.begin(), works.end());
      for (size_t k = 1; k < works.size() && !stop(); ++k) {
        TcSolution other = *out;
        const auto [r, i] = works[k - 1].second;
        const auto [q, j] = works[k].second;
        std::swap(other.routes[r].acts[i].t, other.routes[q].acts[j].t);
        improve(other, 1);
      }
    }
  }
  cost = out->cost - search.missing;
  exact.roomy = false, exact.max_nodes = 20000;
  if (exact.Solve(search.state, search.limits, cost, &times, &cost)) keep();
  return true;
}

}  // namespace operations_research::ils_tc

#endif  // TC_RETIME_H_
