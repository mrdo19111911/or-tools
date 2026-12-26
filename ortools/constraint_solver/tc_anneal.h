// Simulated annealing against a clock: one phase after the other, and the best
// plan seen so far.
#ifndef TC_ANNEAL_H_
#define TC_ANNEAL_H_

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#include "tc_convert.h"
#include "tc_fewer.h"
#include "tc_final.h"
#include "tc_search.h"
#include "tc_solve.h"

namespace operations_research::ils_tc {

class TcAnneal {
 public:
  using Clock = std::chrono::steady_clock;

  TcAnneal(const TcPrep& prep, const TcParams& params,
           const std::function<bool(int64_t, int64_t)>& poll, Clock::time_point t0)
      : p_(prep), par_(params), poll_(poll), t0_(t0),
        search_(std::make_unique<TcSearch>(prep, params.seed)), final_(prep),
        fewer_(prep, params.seed), end_(params.seconds) {
    // Time to work out the pay of the last plans.
    timed_ = search_->limits.pay() && !final_.active;
    if (timed_) end_ *= 0.96;
    search_->Save(&empty_);
    search_->place.hubs = params.use_hubs;
  }

  // The kinds of vehicles to begin with matter: a number of short searches,
  // each from nothing.
  void Tries(bool hubs, double upto) {
    search_->UseHubs(hubs);
    for (int i = 0; i == 0 || (!Stopped() && Used() < upto); ++i) {
      search_->Load(empty_);
      search_->Construct([this] { return Late(); }, hubs, !hubs || i > 0);
      Keep();
      for (int k = 0; k < 2 * p_.N && !Stopped() && Used() < upto; ++k) One(0);
    }
  }

  // Searches until the share `upto` of the budget is used. `heat`: first
  // temperature, in mean steps uphill.
  void Phase(bool hubs, double upto, double heat) {
    if (Stopped()) return;
    TcSearch& s = *search_;
    s.UseHubs(hubs);
    s.Load(best_);
    if (hubs && !s.absent.empty()) {
      s.Construct([this] { return Late(); });
      Keep();
    }
    if (!final_.active) s.Aim(best_.absent.size());
    const double from = Used();
    if (from >= upto) return;
    // Temperature from the size of the steps uphill of a short descent.
    double sum = 0;
    int64_t num = 0;
    // A step counts for no more than a whole route: penalties, or prices that
    // stand for "never", would make the search a random walk.
    const int used = std::max<int>(
        1, p_.V - std::count(s.state.nact.begin(), s.state.nact.end(), 0));
    const int64_t most = std::max<int64_t>(1, s.state.cost / used);
    const double probe = from + 0.04 * (upto - from);
    for (int64_t i = 0; i < 2000 && !Stopped() && Used() < probe; ++i) {
      const int64_t d = One(0);
      if (d > 0 && d < p_.big / 2) {
        sum += static_cast<double>(std::min(d, most)), ++num;
      }
    }
    const double hot = num > 0 ? heat * sum / static_cast<double>(num) : 1.0;
    const double begin = Used();
    double t = hot;
    for (int64_t i = 0; !Stopped(); ++i) {
      if ((i & 15) == 0) {
        const double u = Used();
        if (u >= upto) break;
        const double part = (u - begin) / (upto - begin);
        t = hot * std::exp(-6.9 * part);
        if (!final_.active) s.Aim(best_.absent.size());
        if (hubs) Share(part);
        // All through hubs, and still far from the plan without them.
        if (full_ && part > 0.4 && best_.total > bar_) break;
        // No use trying with fewer vehicles while orders are left out.
        if ((s.absent.empty() || s.soft < kTcInf) &&
            static_cast<double>(purge_) < purge_share_ * static_cast<double>(iters_)) {
          Purge(t);
        }
      }
      One(t);
    }
    if (par_.log) {
      fprintf(stderr,
              "tc hubs %d best %lld iters %lld T0 %.0f capped %lld fewer "
              "%lld/%lld hub share %.2f %.2fs\n",
              hubs, static_cast<long long>(best_.total),
              static_cast<long long>(iters_), hot,
              static_cast<long long>(s.time.num_capped),
              static_cast<long long>(fewer_.won),
              static_cast<long long>(fewer_.tried), s.ruin.hub_share,
              Seconds());
    }
  }

  int64_t iters() const { return iters_; }
  double Seconds() const {
    return std::chrono::duration<double>(Clock::now() - t0_).count();
  }

 protected:
  int64_t One(double t) {
    ++iters_;
    search_->limits.relaxed = final_.active && (iters_ & 3) == 0;
    const int64_t d =
        final_.active
            ? search_->Step(t, [this] { return final_.Value(*search_); })
            : search_->Step(t);
    search_->limits.relaxed = false;
    Keep();
    return d;
  }
  void Purge(double t) {
    const double steps = static_cast<double>(iters_) / std::max(1e-9, Used()) / p_.N;
    fewer_.longest = steps > 400 ? 8 : steps > 200 ? 2 : 1;
    const int64_t won = fewer_.won, first = iters_;
    fewer_.Try(search_.get(), t, [this] { return ++iters_, !Stopped(); });
    Keep();
    purge_ += iters_ - first + 1;
    const double least = 0.3 * std::min(1.0, 130.0 / p_.N);
    purge_share_ = fewer_.won > won ? std::min(0.8, 1.5 * purge_share_)
                                    : std::max(least, 0.97 * purge_share_);
  }
  // Moves around hubs cost several times as much as others. They get their
  // part early on, and later as far as the plan does use hubs.
  void Share(double part) {
    int via = 0;
    for (int o = 0; o < p_.N; ++o) via += search_->state.ViaHub(o);
    const double use = 4.0 * via / p_.N;
    // While orders are left out hubs may be the only way to get them in.
    // But with many out most steps must go to the plain ones.
    search_->ruin.hub_share =
        full_ ? 1.0
        : search_->guide.on ? std::min(1.0, 0.1 + use)
        : !best_.absent.empty() ? 1.0
        : std::min(1.0, 0.05 + 0.2 * (1.0 - part) + use);
  }

  void Keep() {
    if (final_.active) {
      final_.Value(*search_);
      if (final_.best().total < best_.total) best_ = final_.best();
    } else if (search_->Total() < best_.total) {
      if (timed_ && best_.total < kTcInf) {
        if (older_.size() < 3) {
          older_.emplace_back();
        } else {
          std::rotate(older_.begin(), older_.begin() + 1, older_.end());
        }
        std::swap(older_.back(), best_);
      }
      search_->Save(&best_);
    }
  }
  double Used() const {
    if (par_.max_iters > 0) {
      return static_cast<double>(iters_) / static_cast<double>(par_.max_iters);
    }
    return now_ / end_;
  }
  // While a plan is built: there the number of steps does not count.
  bool Late() { return Stopped(true); }
  bool Stopped(bool building = false) {
    if (stop_) return true;
    now_ = Seconds();
    if (now_ >= end_ || (!building && par_.max_iters > 0 && iters_ >= par_.max_iters)) {
      return stop_ = true;
    }
    if (poll_ && now_ - polled_ > 0.01) {
      polled_ = now_;
      if (best_.total < p_.big) seen_ = std::min(seen_, best_.total);
      if (!poll_(seen_, iters_)) stop_ = asked_ = true;
    }
    if (par_.sink != nullptr && best_.total < p_.big &&
        !par_.sink->Tell(best_.total, [this] { return TcExport(p_, best_); })) {
      stop_ = asked_ = true;
    }
    return stop_;
  }

  const TcPrep& p_;
  const TcParams& par_;
  const std::function<bool(int64_t, int64_t)>& poll_;
  Clock::time_point t0_;
  std::unique_ptr<TcSearch> search_;
  TcFinal final_;
  TcFewer fewer_;
  TcPlan best_, empty_;
  bool full_ = false;  // all orders through hubs
  int64_t bar_ = 0;    // give that up above this cost
  std::vector<TcPlan> older_;  // the ones before it, if their pay is a guess
  bool timed_ = false;
  double end_;                 // seconds
  int64_t iters_ = 0, purge_ = 0;
  double purge_share_ = 0.5;
  double now_ = 0, polled_ = 0;
  int64_t seen_ = INT64_MAX;  // best cost told to poll_
  bool stop_ = false, asked_ = false;  // asked_: by the caller
};

}  // namespace operations_research::ils_tc

#endif  // TC_ANNEAL_H_
