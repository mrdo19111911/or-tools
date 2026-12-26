// Which hubs and which vehicles a plan uses hardly changes step by step, so that
// a search stays with what it began with. Here several ways are followed at
// once, a short time each, and then the better ones for longer.
#ifndef TC_RACE_H_
#define TC_RACE_H_

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <utility>
#include <vector>

#include "tc_anneal.h"
#include "tc_fleet.h"

namespace operations_research::ils_tc {

class TcRace : public TcAnneal {
 public:
  using TcAnneal::TcAnneal;

  // A search from nothing. A visit to a hub pays only if many orders share it,
  // so that a good plan that lives on hubs is far from one without: with `hubs`
  // all orders go through hubs at first. Keeps the better plan.
  void Again(bool hubs, double upto, double heat) {
    if (Stopped()) return;
    TcPlan old;
    std::swap(old, best_);
    final_.Forget();
    const double from = Used();
    const int64_t first = iters_;
    if (hubs) search_->ruin.hub_share = 1.0;
    Tries(hubs, from + 0.2 * (upto - from));
    full_ = hubs, bar_ = old.absent.empty() ? old.total + old.total * 7 / 20 : kTcInf;
    Phase(hubs, upto, heat);
    full_ = false;
    pace_ = static_cast<double>(iters_ - first) / std::max(1e-9, Used() - from) / p_.N;
    (hubs ? through_ : plain_) = best_;
    if (old.total <= best_.total) best_ = std::move(old);
  }
  // Should the search go on with hubs? Yes if they won, and also as long as
  // orders are left out: a visit to a hub may be the only way to get them in.
  bool HubsPay() const {
    return through_.total < plain_.total || NeedHubs(best_);
  }

  // How many steps for each order all the time given would allow, at the pace
  // of the last such search.
  double StepsPerOrder() const { return pace_; }

  // The plans of both searches, and searches with other fleets near the better
  // one: `num` at first, and then the better half of them, twice as long, and
  // so on. Returns whether the winner may use hubs.
  bool Race(double upto, size_t num, double heat) {
    TcSearch& s = *search_;
    const bool hub = through_.total < plain_.total && UsesHub(through_);
    std::vector<Try> all = Ways(num, hub);
    TcPlan top;
    std::swap(top, best_);
    // A fleet that leaves out an order or two may yet have room for them.
    const int64_t part = std::max<int64_t>(1, 2 * top.cost / p_.N);
    auto rank = [&](const TcPlan& x) {
      if (x.total >= kTcInf) return kTcInf;
      int64_t c = x.cost;
      for (const int o : x.absent) c += std::min(p_.miss[o], 2 * part);
      return c;
    };
    int left = 1;  // rounds, all of the same length
    while ((size_t{1} << left) < all.size() + 1) ++left;
    bool won = hub;
    for (bool first = true; left > 0 && !Stopped(); first = false, --left) {
      const double slice = (upto - Used()) / left / all.size();
      for (Try& t : all) {
        if (Stopped()) break;
        final_.Forget();
        const bool own = !t.fleet.empty();
        if (own) s.place.most = t.fleet, s.soft = part;
        const double until = Used() + slice;
        if (own && first) {
          Refit(top, t.fleet);
          best_ = TcPlan();
          Keep();
        } else if (own && !t.plan.absent.empty()) {
          Restarts(t.hubs, until, heat, rank, &t.plan);
          best_ = std::move(t.plan);
          final_.Forget();
        } else {
          best_ = std::move(t.plan);
        }
        Phase(t.hubs || (!own && NeedHubs(best_)), until, heat);
        t.plan = std::exchange(best_, TcPlan());
        if (own) s.place.most.assign(p_.num_cls, p_.V), s.soft = kTcInf;
        if (par_.log) {
          fprintf(stderr, "  race hubs %d fleet", t.hubs);
          for (const int k : t.fleet) fprintf(stderr, " %d", k);
          fprintf(stderr, ": %lld without %zu %.2fs\n", static_cast<long long>(t.plan.cost),
                  t.plan.absent.size(), Seconds());
        }
        if (t.plan.total < top.total) top = t.plan, won = t.hubs;
      }
      std::stable_sort(all.begin(), all.end(), [&](const Try& a, const Try& b) {
        return rank(a.plan) < rank(b.plan);
      });
      all.resize(std::max<size_t>(1, all.size() / 2));
    }
    // The winner may be a plan that still leaves out an order: a few more
    // tries, each from nothing.
    Try& t = all[0];
    if (rank(t.plan) < top.total && t.plan.total > top.total) {
      s.place.most = t.fleet, s.soft = part;
      Restarts(t.hubs, 0.95, heat, rank, &t.plan);
      s.place.most.assign(p_.num_cls, p_.V), s.soft = kTcInf;
      if (t.plan.total < top.total) top = std::move(t.plan), won = t.hubs;
    }
    best_ = std::move(top);
    return won;
  }

 protected:
  bool UsesHub(const TcPlan& x) const {
    for (int o = 0; o < p_.N; ++o) {
      if (x.total < kTcInf && x.n[4 * o + kTcDrop].veh >= 0) return true;
    }
    return false;
  }
  bool NeedHubs(const TcPlan& x) const {
    return par_.use_hubs && p_.H > 0 && !x.absent.empty();
  }

 private:
  struct Try {
    bool hubs;
    TcFleet fleet;  // empty: any
    TcPlan plan;
  };

  // What to follow: the plans of both searches, and fleets, `num` in all if the
  // vehicles are enough. hub: the better plan is that of the search with hubs.
  std::vector<Try> Ways(size_t num, bool hub) {
    std::vector<Try> all;
    all.push_back({hub, {}, best_});
    const TcPlan& other = hub ? plain_ : through_;
    if (other.total < bar_ && (hub || UsesHub(other))) all.push_back({!hub, {}, other});
    const size_t kept = all.size(), n = p_.N;
    // With many orders left out the vehicles are too few as it is.
    if (num > kept && (p_.N <= 30 || best_.absent.size() * 20 <= n)) {
      // Half of the fleets like that of the other plan, if it comes close.
      const size_t second = kept == 2 && num >= 4 ? (num - kept) / 2 : 0;
      for (TcFleet& f : TcFleets(p_, best_.nact, num - kept - second, &search_->rng)) {
        all.push_back({hub, std::move(f), TcPlan()});
      }
      if (second > 0) {
        for (TcFleet& f : TcFleets(p_, other.nact, second, &search_->rng)) {
          all.push_back({!hub, std::move(f), TcPlan()});
        }
      }
    }
    return all;
  }

  // Steps for each order of one try from nothing.
  static constexpr double kRestart = 450;

  // Searches from nothing for the fleet in place.most, one after the other,
  // until `upto` or until no order is left out. Many short ones find room for
  // the last order more often than a long one.
  template <class Rank>
  void Restarts(bool hubs, double upto, double heat, const Rank& rank, TcPlan* plan) {
    TcSearch& s = *search_;
    while (!Stopped() && Used() < upto - 1e-4) {
      const double left = upto - Used(), steps = left / Used() * iters_;
      const int num = std::max(1, static_cast<int>(steps / (kRestart * p_.N) + 0.5));
      s.UseHubs(hubs);
      s.Load(empty_);
      s.Construct([this] { return Late(); });
      best_ = TcPlan();
      final_.Forget();
      Keep();
      Phase(hubs, Used() + left / num, heat);
      if (rank(best_) < rank(*plan)) *plan = std::exchange(best_, TcPlan());
      if (plan->absent.empty()) break;
    }
  }
  // Loads a plan and takes out the routes that the fleet has no room for.
  void Refit(const TcPlan& plan, const TcFleet& fleet) {
    TcSearch& s = *search_;
    s.Load(plan);
    TcFleet left = fleet;
    for (int v = 0; v < p_.V; ++v) left[p_.cls[v]] -= plan.nact[v] > 0;
    std::vector<int> out;
    for (int c = 0; c < p_.num_cls; ++c) {
      for (; left[c] < 0; ++left[c]) {
        int u = -1;
        for (const int v : p_.cls_veh[c]) {
          const int k = s.state.nact[v];
          if (k > 0 && (u < 0 || k < s.state.nact[u])) u = v;
        }
        if (u < 0) break;
        out.clear();
        for (int o = 0; o < p_.N; ++o) {
          const int a = 4 * o;
          if (s.state.n[a + kTcLoad].veh == u || s.state.n[a + kTcDeliver].veh == u) {
            out.push_back(o);
          }
        }
        if (!s.TakeOut(out)) return s.Load(empty_);
      }
    }
    s.Construct([this] { return Late(); });
  }

  double pace_ = 0;
  TcPlan plain_, through_;  // of the searches without hubs, and with
};

}  // namespace operations_research::ils_tc

#endif  // TC_RACE_H_
