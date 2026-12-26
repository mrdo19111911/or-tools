// Doors, floor space and pay by the hour, checked after every change of the
// routes. Nothing here runs when the data has none of them.
//
// An action that has to wait for a door or for room gets TcNode::floor, a
// begin it must not go below. Floors only rise while orders come in; when
// orders leave they are found anew. This may miss schedules, but a plan that
// passes is feasible.
#ifndef TC_LIMITS_H_
#define TC_LIMITS_H_

#include <cstdint>
#include <vector>

#include "tc_dock.h"
#include "tc_due.h"
#include "tc_pay.h"
#include "tc_pull.h"
#include "tc_scan.h"
#include "tc_span.h"
#include "tc_stock.h"

namespace operations_research::ils_tc {

struct TcTimes {              // when everything happens
  std::vector<int64_t> at;    // [node] begins; leave and arrive at the ends
  std::vector<int64_t> brk;   // [veh]
};

class TcLimits {
 public:
  TcLimits(TcState* state, TcTime* time, TcRng* rng)
      : span(state->p, TcPinned(state->p)),
        docks(state->p), stocks(state->p), s_(*state), t_(*time), rng_(*rng),
        level_(state, time), pull_(state, time), num_docks_(docks.who.size()),
        due_(num_docks_ + stocks.who.size()), pay_(state) {
    rooms_ = due_.size() > 0;
    slack_ = s_.p.slack.any;
    any = pay_.on || rooms_ || slack_ || s_.p.starts;
    t_.moved = any ? &moved_ : nullptr;
  }

  bool any = false;
  // Lets routes through that find no schedule for doors, floors and limits on
  // waiting by the rules here: whoever sets it looks for one himself (TcFinal::Value).
  bool relaxed = false;

  // Before a change: forget what moved until now.
  void Begin() { moved_.clear(), shared_ = 0, pull_.stuck = -1; }

  // After a change: gives works their turn at doors and floors, then updates
  // the pay. E and F must be up to date. `seeds`: nodes in the routes changed.
  bool Settle(const std::vector<int>& seeds) {
    const bool share = rooms_ && !relaxed;
    if (share && docks.holds) {  // stops may have become one
      for (const int x : seeds) {
        for (const int y : {x, s_.n[x].prev}) Stop(y);
      }
    }
    if (slack_ && !relaxed) {
      size_t pulled = 0;
      pull_.stuck = -1;
      moved_.insert(moved_.end(), seeds.begin(), seeds.end());
      for (int i = 0; pulled < moved_.size(); ++i) {
        if (i > kSweeps || !pull_.Run(&moved_, &pulled)) return false;
        pull_.stuck = -1;
        if (share && !Share()) return false;
      }
    } else if (share && !Share()) {
      return false;
    }
    if (s_.p.starts && !relaxed && !(Starts(seeds) && Starts(moved_))) return false;
    if (pay_.on) pay_.Update(seeds, moved_);
    return true;
  }

  // Lets all works begin as early as their routes allow; adds to *seeds.
  void Free(std::vector<int>* seeds) {
    Each([&](int x) {
      if (s_.n[x].floor == 0) return;
      s_.Touch(x);
      s_.n[x].floor = 0;
      seeds->push_back(x);
    });
  }
  // The same for what only waits because of limits on waiting, in one route.
  void Loosen(int v, std::vector<int>* seeds) {
    for (int x = s_.n[s_.S0 + v].next; x < s_.S0; x = s_.n[x].next) {
      const TcNode& a = s_.n[x];
      if (a.floor == 0 || (rooms_ && Holds(x, a.loc))) continue;
      for (const int y : {x, a.sync ? a.mate : x}) {
        s_.Touch(y);
        s_.n[y].floor = 0;
        seeds->push_back(y);
      }
    }
  }
  // Holds all of them where they are: taking orders out then breaks nothing.
  void Freeze() {
    Each([&](int x) {
      s_.Touch(x);
      s_.n[x].floor = s_.n[x].E;
    });
  }
  // Are the present times fine for all doors, floors and limits on waiting?
  bool Clear() {
    if (slack_ && !pull_.Fine()) return false;
    for (int v = 0; v < s_.p.V && s_.p.starts; ++v) {
      if (s_.nact[v] > 0 && !span.Starts(s_.n, v)) return false;
    }
    for (int i = 0; i < due_.size(); ++i) {
      if (!Look(i, [] { return false; })) return false;
      for (const TcJob& j : jobs_) {
        if (j.floor > 0) return false;
      }
    }
    return true;
  }
  bool rooms() const { return rooms_; }
  bool pay() const { return pay_.on; }
  bool slack() const { return slack_; }
  int stuck() const { return pull_.stuck; }  // action to blame, or -1
  bool Holds(int x, int loc) const {  // may x hold a floor there
    return docks.at[loc] >= 0 || (stocks.at[loc] >= 0 && x % 4 != kTcLoad);
  }

  // Works at doors and takes from floors stay where they are, so that the times
  // hold.
  TcSpan span;
  const TcDocks docks;
  const TcStocks stocks;

 private:
  // Can the vehicles of these nodes leave as they must?
  bool Starts(const std::vector<int>& nodes) const {
    auto fine = [&](int v) {
      return v < 0 || s_.nact[v] == 0 || span.Starts(s_.n, v);
    };
    for (const int x : nodes) {
      const TcNode& a = s_.n[x];
      if (!fine(a.veh)) return false;
      // TcTime::Forward tells of one side of a meeting only.
      if (x < s_.S0 && a.veh >= 0 && a.sync && !fine(s_.n[a.mate].veh)) return false;
    }
    return true;
  }

  // Nodes at doors and floors that are in routes.
  template <class F>
  void Each(const F& f) {
    if (slack_) {
      for (int x = 0; x < s_.S0; ++x) {
        if (s_.n[x].veh >= 0) f(x);
      }
      return;
    }
    for (size_t i = 0; i < docks.who.size(); ++i) {
      for (const int x : docks.who[i]) {
        if (s_.n[x].veh >= 0 && docks.at[s_.n[x].loc] == static_cast<int>(i)) {
          f(x);
        }
      }
    }
    for (size_t i = 0; i < stocks.who.size(); ++i) {
      for (const int x : stocks.who[i]) {
        if (s_.n[x].veh < 0 || stocks.at[s_.n[x].loc] != static_cast<int>(i)) {
          continue;
        }
        f(x), f(s_.n[x].mate);
      }
    }
  }

  // Sweeps group i: jobs_ with floors for those that have to wait.
  template <class Coin>
  bool Look(int i, const Coin& coin, bool late = false) {
    const int64_t* cap = Collect(i, -kTcInf, kTcInf);
    if (late && i < num_docks_) docks.Late(s_, &jobs_);
    return level_.Sweep(&jobs_, cap, i < num_docks_ ? 1 : s_.D, coin);
  }
  const int64_t* Collect(int i, int64_t lo, int64_t hi) {
    if (i < num_docks_) {
      docks.Collect(s_, i, lo, hi, &jobs_);
      return &docks.cap[i];
    }
    stocks.Collect(s_, i - num_docks_, lo, hi, &jobs_);
    return stocks.cap[i - num_docks_];
  }
  // The stop of x at a door it holds has changed.
  void Stop(int x) {
    if (x < 0 || x >= s_.S0 || s_.n[x].veh < 0) return;
    const int l = s_.n[x].loc;
    if (docks.at[l] < 0 || !docks.Holds(l)) return;
    const TcNode& z = s_.n[docks.Last(s_, x)];
    due_.Add(docks.at[l], s_.n[docks.First(s_, x)].E, z.E + z.var);
  }

  bool Share() {
    size_t& done = shared_;
    int left = kSweeps;
    const bool wild = rng_.Int(8) == 0;
    auto coin = [&] { return wild && rng_.Int(2) == 0; };
    while (true) {
      for (; done < moved_.size(); ++done) {
        const int x = moved_[done];
        if (x >= s_.S0 || s_.n[x].veh < 0) continue;
        const TcNode& a = s_.n[x];
        const int g = docks.at[a.loc], h = stocks.at[a.loc];
        if (g >= 0 && docks.Holds(a.loc)) {
          Stop(x);
          if (a.sync) Stop(a.mate);
        } else if (g >= 0) {
          due_.Add(g, a.E, a.E + a.var);
        }
        if (h >= 0 && a.mate >= 0) {
          const TcNode& m = s_.n[a.mate];
          due_.Add(num_docks_ + h, std::min(a.E, m.E),
              std::max(a.E + a.var, m.E + m.var));
        }
      }
      const int i = due_.Next();
      if (i < 0) return true;
      // Nearly always there is room for what moved.
      const int64_t* cap = Collect(i, due_.lo[i], due_.hi[i]);
      if (level_.Fine(&jobs_, cap, i < num_docks_ ? 1 : s_.D)) continue;
      const bool late = docks.holds && !coin();
      const bool ok = (Look(i, coin, late) || (docks.holds && Look(i, coin, !late))) &&
                      left-- > 0;
      raised_.clear();
      for (const TcJob& j : jobs_) {
        if (j.floor <= s_.n[j.x].E) continue;
        for (const int x : {j.x, s_.n[j.x].sync ? s_.n[j.x].mate : j.x}) {
          s_.Touch(x);
          s_.n[x].floor = j.floor;
        }
        raised_.push_back(j.x);
      }
      if (!ok || (!raised_.empty() && !t_.Forward(raised_, true))) {
        due_.Clear();
        return false;
      }
    }
  }

  static constexpr int kSweeps = 60;

  TcState& s_;
  TcTime& t_;
  TcRng& rng_;
  TcLevel level_;
  TcPull pull_;
  const int num_docks_;
  TcDue due_;  // groups to be swept: doors, then floors
  TcPay pay_;
  bool rooms_ = false, slack_ = false;
  size_t shared_ = 0;  // how much of moved_ Share has seen
  std::vector<int> moved_, raised_;
  std::vector<TcJob> jobs_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_LIMITS_H_
