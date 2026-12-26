#include "big_anneal.h"

#include <algorithm>
#include <cmath>

#include "tc_convert.h"
#include "tc_fewer.h"
#include "tc_prep.h"
#include "tc_search.h"

namespace operations_research::ils_tc {

struct BigTables {
  explicit BigTables(const TcData& data) : prep(data), fewer(prep, 1) {}
  TcPrep prep;
  TcFewer fewer;
};

std::shared_ptr<BigTables> BigMakeTables(const TcData& data) {
  return std::make_shared<BigTables>(data);
}

BigLegResult BigAnneal(const TcData& data, const TcSolution& start,
                       const BigLeg& leg, const std::function<bool()>& stop,
                       BigTables* tables) {
  BigLegResult r;
  std::shared_ptr<BigTables> own;
  if (tables == nullptr) own = BigMakeTables(data), tables = own.get();
  const TcPrep& prep = tables->prep;
  TcSearch s(prep, leg.seed);
  if (!TcImport(start, &s)) return r;
  s.UseHubs(leg.hubs);
  auto left = [&](const std::vector<int>& absent) {
    int n = 0;
    for (const int o : absent) n += data.orders[o].mandatory;
    return n;
  };
  TcPlan best, last;
  s.Save(&best);
  r.left_in = left(best.absent);
  r.cost_in = best.total - r.left_in * prep.big;
  const double fall =
      leg.t0 > 0 && leg.t1 > 0 ? std::log(leg.t1 / leg.t0) / leg.steps : 0;
  double t = leg.t0;
  int64_t purge = 0;
  double fewer = leg.fewer;
  // As in TcRun: a step counts for no more than a whole route, routes are given
  // up more often while that works, and moves around hubs, which cost several
  // times as much as others, get their part as far as the plan does use hubs.
  const int used = std::max<int>(
      1, prep.V - std::count(s.state.nact.begin(), s.state.nact.end(), 0));
  const int64_t most = std::max<int64_t>(1, s.state.cost / used);
  const double least = 0.3 * std::min(1.0, 130.0 / prep.N);
  for (; r.iters < leg.steps; ++r.iters) {
    if (stop()) break;
    if ((r.iters & 15) == 0) {
      t = leg.t0 * std::exp(fall * static_cast<double>(r.iters));
      if (leg.hubs && !leg.probe) {
        int via = 0;
        for (int o = 0; o < prep.N; ++o) via += s.state.ViaHub(o);
        s.ruin.hub_share =
            std::min(1.0, 0.05 + 0.2 * (1 - leg.part) + 4.0 * via / prep.N);
      }
      if (static_cast<double>(purge) < fewer * static_cast<double>(r.iters)) {
        const int64_t first = r.iters, won = tables->fewer.won;
        bool on = true;
        tables->fewer.Try(&s, t, [&] {
          ++r.iters;
          return on = on && r.iters < leg.steps && !stop();
        });
        purge += r.iters - first + 1;
        if (leg.adapt) fewer = tables->fewer.won > won ? std::min(0.8, 1.5 * fewer)
                                        : std::max(least, 0.97 * fewer);
        if (s.Total() < best.total) s.Save(&best);
        if (r.iters >= leg.steps) break;
      }
    }
    const int64_t d = s.Step(t);
    if (d > 0 && d < prep.big / 2) r.up += static_cast<double>(std::min(d, most)), ++r.num_up;
    if (s.Total() < best.total) s.Save(&best);
  }
  s.Save(&last);
  r.fewer = fewer;
  r.left_last = left(last.absent), r.left_best = left(best.absent);
  r.last = TcExport(prep, last), r.best = TcExport(prep, best);
  r.last.cost -= r.left_last * prep.big;
  r.best.cost -= r.left_best * prep.big;
  r.ok = true;
  return r;
}
}  // namespace operations_research::ils_tc
