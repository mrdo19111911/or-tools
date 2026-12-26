#include "big_run.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <thread>

namespace operations_research::ils_tc {

BigRunner::BigRunner(const TcData& data, const TcParams& params, const BigOptions& options,
                     const Poll& poll, Clock::time_point t0, const TcSolution& first)
    : d_(data), par_(params), opt_(options), poll_(poll), t0_(t0),
      pick_(data, params.seed), iters_(first.iters),
      // The last steps, taking the plan out and checking it take time too.
      end_(params.seconds -
           std::min(0.1 * params.seconds, 6e-5 * data.orders.size())) {
  plan_.Import(data, first);
  best_ = plan_;
  int via = 0;
  for (size_t o = 0; o < data.orders.size(); ++o) {
    via += plan_.at[4 * o + kTcDrop].veh >= 0;
  }
  heavy_ = 4 * static_cast<size_t>(via) > data.orders.size();
  if (heavy_) fewer_ = fewer_all_ = 0.5;
  int n = std::max(1, options.threads);
  const BigSub probe(data);
  for (int l = 0; l < data.num_locs; ++l) if (probe.DockBinds(l)) n = 1;
  for (size_t h = 0; h < data.hubs.size(); ++h) if (probe.HubBinds(h)) n = 1;
  for (int i = 0; i < n; ++i) jobs_.push_back(std::make_unique<Job>(data));
}

void BigRunner::Run() {
  const double from = Used();
  const double warm = from + 0.03 * (1 - from);
  double begin = warm, hot = 0;
  int bad = 0;
  while (!Stopped() && bad < 200) {
    const double u = Used();
    if (hot == 0 && u >= warm && num_up_ > 0) {
      hot = opt_.heat * up_ / static_cast<double>(num_up_), begin = u;
    }
    const double t = hot * std::exp(-6.9 * (u - begin) / (1 - begin));
    const bool whole = whole_work_ < opt_.whole * work_ && (hot == 0 || u < 0.98);
    // Limits shared with the outside may forbid every group.
    if ((!whole && Round(t)) || Whole(t)) {
      bad = 0;
    } else {
      ++bad;
    }
  }
  if (par_.log) {
    fprintf(stderr, "big best %lld iters %lld rounds %lld fail %lld T0 %.0f "
            "build %.3fs %.2fs |", static_cast<long long>(best_.cost),
            static_cast<long long>(iters_), static_cast<long long>(rounds_),
            static_cast<long long>(fails_), hot, build_, Seconds());
    for (int m = 0; m < BigPick::kNumMethods; ++m) {
      fprintf(stderr, " %.1f", pick_.weight(m));
    }
    fprintf(stderr, "\n");
  }
}

// Makes a problem of the group of *j, one of n + 1 to be worked on at once. False:
// it cannot be separated.
bool BigRunner::Prepare(Job* j, size_t n, double t) {
  SetHubs(&j->leg), j->leg.fewer = fewer_, j->leg.adapt = heavy_;
  if (jobs_.size() > 1) {
    // The other end of a frozen transfer must stand still meanwhile, and
    // an order left out belongs to one group only.
    for (const int v : j->g.used) {
      for (const TcAct& a : plan_.routes[v].acts) {
        taken_[plan_.at[4 * a.order + kTcLoad].veh] = 1;
        taken_[plan_.at[4 * a.order + kTcDeliver].veh] = 1;
      }
    }
    auto& x = j->g.absent;
    x.erase(std::remove_if(x.begin(), x.end(), [&](int o) {
      for (size_t k = 0; k < n; ++k) {
        const auto& y = jobs_[k]->g.absent;
        if (std::find(y.begin(), y.end(), o) != y.end()) return true;
      }
      return false;
    }), x.end());
  }
  if (!j->sub.Build(plan_, j->g, j->leg.hubs)) return false;
  j->leg.t0 = j->leg.t1 = t;
  j->leg.seed = Next();
  const int size = j->sub.data.orders.size();
  j->leg.steps = std::max<int64_t>(200, static_cast<int64_t>(opt_.sweep * size));
  if (par_.max_iters > 0) {
    j->leg.steps = std::min(j->leg.steps, par_.max_iters - iters_);
  }
  return true;
}

bool BigRunner::Round(double t) {
  taken_.assign(d_.vehicles.size(), 0);
  busy_ = taken_;
  size_t n = 0;
  const double b0 = Seconds();
  for (size_t i = 0; i < 8 * jobs_.size() && n < jobs_.size(); ++i) {
    Job& j = *jobs_[n];
    taken_ = busy_;
    const bool cut = opt_.cut && (Next() & 1);
    if (!pick_.Choose(plan_, opt_.target, cut, opt_.cut,
                      jobs_.size(), &taken_, &j.g)) {
      continue;
    }
    if (!Prepare(&j, n, t)) continue;
    busy_ = taken_;
    ++n;
  }
  build_ += Seconds() - b0;
  if (n == 0) return false;
  const double end = Seconds() + kLeg * par_.seconds;
  std::vector<std::thread> crew;
  for (size_t i = 1; i < n; ++i) {
    crew.emplace_back([this, i, end] {
      Leg(jobs_[i].get(), [&] { return halt_.load() || Over(end_) || Over(end); });
    });
  }
  Leg(jobs_[0].get(), [&] { return Stopped() || Over(end); });
  for (std::thread& c : crew) c.join();
  bool any = false;
  for (size_t i = 0; i < n; ++i) any |= Take(jobs_[i].get());
  ++rounds_;
  return any;
}

void BigRunner::Leg(Job* j, const std::function<bool()>& stop) {
  const double begin = Seconds();
  j->r = BigAnneal(j->sub.data, j->sub.start, j->leg, stop);
  j->seconds = Seconds() - begin;
}

bool BigRunner::Whole(double t) {
  if (tables_ == nullptr) tables_ = BigMakeTables(d_);
  BigLeg leg;
  leg.t0 = leg.t1 = t;
  leg.seed = Next();
  SetHubs(&leg), leg.fewer = fewer_all_, leg.adapt = heavy_;
  leg.steps = static_cast<int64_t>(opt_.whole_sweep * d_.orders.size()) + 1;
  if (par_.max_iters > 0) {
    leg.steps = std::min(leg.steps, par_.max_iters - iters_);
  }
  const double begin = Seconds(), end = begin + kLeg * par_.seconds;
  const BigLegResult r = BigAnneal(
      d_, plan_.Export(), leg,
      [&] { return Stopped() || Over(end); }, tables_.get());
  if (!r.ok) return ++fails_, false;
  fewer_all_ = r.fewer;
  whole_work_ += Count(r, leg.hubs, d_.orders.size(), Seconds() - begin);
  if (r.left_best < best_.left ||
      (r.left_best == best_.left && r.best.cost < best_.cost)) {
    if (r.left_best == 0 && !TcVerify(d_, r.best).empty()) return ++fails_, false;
    best_.Import(d_, r.best);
  }
  plan_.Import(d_, r.last);
  return true;
}

double BigRunner::Count(const BigLegResult& r, bool hubs, size_t orders, double seconds) {
  iters_ += r.iters;
  up_ += r.up, num_up_ += r.num_up;
  const double work = par_.max_iters > 0
                          ? 4e-7 * static_cast<double>(r.iters) *
                                static_cast<double>(orders) * (hubs ? 7 : 1)
                          : seconds;
  work_ += work, hub_work_ += hubs ? work : 0;
  return work;
}

bool BigRunner::Take(Job* j) {
  const BigLegResult& r = j->r;
  if (!r.ok) return ++fails_, false;
  fewer_ = r.fewer;
  const double work = Count(r, j->leg.hubs, j->sub.data.orders.size(), j->seconds);
  BigPlan& x = try_;
  auto merged = [&](const TcSolution& s, int left) {
    x = plan_;
    if (!j->sub.Merge(s, &x)) return false;
    x.cost += s.cost - r.cost_in, x.left += left - r.left_in;
    return x.left > 0 || TcVerify(d_, x.Export()).empty();
  };
  const int64_t c = plan_.cost - r.cost_in + r.best.cost;
  const int l = plan_.left - r.left_in + r.left_best;
  const int64_t before = best_.cost;
  if (l < best_.left || (l == best_.left && c < best_.cost)) {
    if (!merged(r.best, r.left_best)) return ++fails_, false;
    best_ = x;
  }
  pick_.Learn(j->g.method, static_cast<double>(std::max<int64_t>(
                               0, before - best_.cost)),
              work + 1e-4);
  if (!merged(r.last, r.left_last)) return ++fails_, false;
  std::swap(plan_, x);
  return true;
}

bool BigRunner::Stopped() {
  if (stop_) return true;
  const double now = Seconds();
  if (now >= end_) stop_ = true;
  if (par_.max_iters > 0 && iters_ >= par_.max_iters) stop_ = true;
  if (poll_ && now - polled_ > 0.01) {
    polled_ = now;
    if (!poll_(best_.left > 0 ? INT64_MAX : best_.cost, iters_)) stop_ = true;
  }
  if (par_.sink != nullptr && best_.left == 0 &&
      !par_.sink->Tell(best_.cost, [this] { return best_.Export(); })) {
    stop_ = true;
  }
  if (stop_) halt_ = true;
  return stop_;
}
}  // namespace operations_research::ils_tc
