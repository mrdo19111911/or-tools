// The search of TcSolveBig after its first solution: annealing on one group of
// routes at a time, now and then on all of them, all at one falling temperature.
#ifndef BIG_RUN_H_
#define BIG_RUN_H_

#include <atomic>
#include <chrono>
#include <functional>
#include <memory>
#include <vector>

#include "big_anneal.h"
#include "big_pick.h"
#include "big_plan.h"
#include "big_solve.h"
#include "big_sub.h"

namespace operations_research::ils_tc {

class BigRunner {
 public:
  using Clock = std::chrono::steady_clock;
  using Poll = std::function<bool(int64_t, int64_t)>;

  BigRunner(const TcData& data, const TcParams& params, const BigOptions& options,
            const Poll& poll, Clock::time_point t0, const TcSolution& first);

  void Run();

  const BigPlan& best() const { return best_; }
  int64_t iters() const { return iters_; }
  bool stopped() const { return stop_; }
  double Seconds() const {
    return std::chrono::duration<double>(Clock::now() - t0_).count();
  }

 private:
  static constexpr double kLeg = 0.02;  // most of the time one leg may take

  struct Job {
    explicit Job(const TcData& d) : sub(d) {}
    BigSub sub;
    BigGroup g;
    BigLeg leg;
    BigLegResult r;
    double seconds = 0;
  };

  bool Prepare(Job* j, size_t n, double t);
  // One leg on every job; false: no group could be separated.
  bool Round(double t);

  void Leg(Job* j, const std::function<bool()>& stop);

  // The same on the whole problem: only there can the fleet be rearranged.
  bool Whole(double t);

  // With a limit on steps nothing may depend on the clock.
  bool Over(double end) const { return par_.max_iters <= 0 && Seconds() >= end; }

  // Books the steps; returns the work: seconds, or a guess from the steps.
  double Count(const BigLegResult& r, bool hubs, size_t orders, double seconds);

  // Many orders go by way of hubs in a good plan, or next to none. In the first
  // case hubs are open all the time; else in a small part of the work, as steps
  // cost many times more then.
  void SetHubs(BigLeg* leg) {
    leg->part = Used();
    leg->probe = !heavy_;
    leg->hubs = par_.use_hubs && (heavy_ || hub_work_ < opt_.hub_try * work_);
  }

  bool Take(Job* j);

  double Used() const {
    return par_.max_iters > 0 ? static_cast<double>(iters_) /
                                    static_cast<double>(par_.max_iters)
                              : Seconds() / end_;
  }
  bool Stopped();
  uint64_t Next() {
    uint64_t z = (s_ += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
  }

  const TcData& d_;
  const TcParams& par_;
  const BigOptions& opt_;
  const Poll& poll_;
  Clock::time_point t0_;
  BigPick pick_;
  std::vector<std::unique_ptr<Job>> jobs_;
  BigPlan plan_, best_, try_;
  std::vector<uint8_t> taken_, busy_;  // [vehicle] in a group of this round
  int64_t iters_, rounds_ = 0, fails_ = 0, num_up_ = 0;
  uint64_t s_ = par_.seed * 0x2545f4914f6cdd1dull + 7;
  double work_ = 0, hub_work_ = 0, whole_work_ = 0;  // see Count
  std::shared_ptr<BigTables> tables_;
  const double end_;  // seconds
  double fewer_ = opt_.fewer, fewer_all_ = opt_.fewer;
  double up_ = 0, polled_ = 0, build_ = 0;
  bool stop_ = false, heavy_ = false;
  std::atomic<bool> halt_{false};
};

}  // namespace operations_research::ils_tc

#endif  // BIG_RUN_H_
