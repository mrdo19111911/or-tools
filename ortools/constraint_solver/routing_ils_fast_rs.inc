// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d24e]:
// ruin size scaled to short routes.
//
// SISR removes about cfg_.avg_removed visits per iteration (c-bar, 10 in the
// benches), a value tuned for routes of 10+ visits. With many short routes
// (multi-depot, one vehicle per (type, depot): ~4 visits per route) ten
// visits are 2-3 whole routes; the recreate then rebuilds most of them
// greedily and the annealing drifts between mediocre structures (vn400_s43_mz,
// 30 s, 6 seeds: c-bar 3 / 5 / 7 / 10 / 20 = +0.22 / -0.15 / -0.13 / 0 /
// +0.05% vs 10). So the ruin uses
//   c-bar' = min(c-bar, max(c-bar / 2, k * avg visits per route)), k = 1.5,
// which only changes models whose routes average under c-bar / k visits.
// On by default only with many vehicle classes (fd_on_, >= 32 classes: the
// multi-depot benches; vn400_mz 30 s with the population: 113.47M -> 113.36M),
// so the older models keep their search. ORT_RS=0/1 turns it off/on for any
// model; ORT_RS_K sets k; ORT_RS_C replaces c-bar (tests).
  int rs_on_ = -1;  // lazy: -1 unknown, 0 off, 1 on
  double rs_k_ = 1.5;
  double rs_c_ = 0;  // ORT_RS_C (> 0: c-bar override)

  ORT_FAST_INLINE double RsAvg(double avg_card) {
    if (rs_on_ < 0) [[unlikely]] {
      rs_on_ = fd_on_ ? 1 : 0;
      if (const char* e = std::getenv("ORT_RS")) rs_on_ = std::atoi(e) > 0;
      if (const char* e = std::getenv("ORT_RS_K")) rs_k_ = std::atof(e);
      if (const char* e = std::getenv("ORT_RS_C")) rs_c_ = std::atof(e);
    }
    const double c = rs_c_ > 0 ? rs_c_ : cfg_.avg_removed;
    if (rs_on_ == 0) return c;
    return std::min(c, std::max(0.5 * c, rs_k_ * avg_card));
  }

  // [d24e] Population + crossover (routing_ils_fast_pop.inc) on by default
  // also for models with many vehicle classes (fd_on_: >= 32 classes, e.g.
  // one vehicle per (type, depot)). There one annealing run ends in a basin
  // set early (which depot / vehicle serves which region) and the spread
  // between seeds is ~0.4%; the population mixes routes of several basins
  // (vn400_s43_mz, 30 s, 7 seeds: mean 109.61M -> 109.35M, worst 109.90M ->
  // 109.46M). ORT_POP_MC=0 keeps the old default (ORT_POP still forces).
  bool PopManyClasses() const {
    return fd_on_ && PopEnv("ORT_POP_MC", 1) > 0;
  }
