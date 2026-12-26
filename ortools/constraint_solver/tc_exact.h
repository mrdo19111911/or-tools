// Cheapest times for fixed routes, by branching on what goes wrong: too many
// works at the doors, too much on a floor, a break that does not fit. Meant for
// small plans; the number of nodes is limited.
#ifndef TC_EXACT_H_
#define TC_EXACT_H_

#include <algorithm>
#include <cstdint>
#include <functional>
#include <vector>

#include "tc_system.h"

namespace operations_research::ils_tc {

class TcExact {
 public:
  explicit TcExact(const TcPrep& p) : p_(p) {}

  int64_t max_nodes = 400;
  bool capped = false;  // the last run did not try everything
  bool rough = false;   // the first times found will do, whatever the pay
  bool roomy = false;   // as if there were room for all at doors and floors
  std::function<bool()> stop;  // may be empty; true: give up

  // True if there are times that make the whole plan cost less than `limit`;
  // *cost is then the cost without penalties.
  bool Solve(const TcState& s, const TcLimits& lim, int64_t limit,
             TcTimes* out, int64_t* cost) {
    y_.Build(s, lim);
    lim_ = &lim, best_ = limit - y_.base;
    nodes_ = 0, capped = false, found_ = false;
    rest_.clear(), set_.clear();
    for (size_t i = 0; i < y_.routes.size(); ++i) {
      if (p_.d->vehicles[y_.routes[i].v].has_break) rest_.push_back(i);
    }
    if (y_.possible) Try();
    if (!found_) return false;
    *cost = y_.base + best_;
    out->at.assign(s.n.size(), 0);
    out->brk = brk_;
    for (size_t x = 0; x < s.n.size(); ++x) {
      if (y_.var_of[x] >= 0) out->at[x] = x_[y_.var_of[x]];
    }
    for (const auto& r : y_.routes) {
      if (leave_[r.v] >= 0) out->at[s.S0 + r.v] = leave_[r.v];
    }
    return true;
  }

 private:
  using Range = TcSystem::Range;

  void Try() {
    if (capped || ++nodes_ > max_nodes || (stop && stop())) {
      capped = true;
      return;
    }
    std::vector<int64_t> x;
    if (!y_.Least(&x)) return;
    if (y_.pay && !rough) {
      hi_.clear();
      for (const auto& r : y_.range) hi_.push_back(r.back().second);
      if (!lp_.Solve(x, hi_, y_.links, y_.shifts, [] { return false; }, &x)) {
        capped = true;
        return;
      }
    }
    const int64_t price = y_.Price(x);
    if (price >= best_) return;
    if (Holes(x) || (!roomy && (Doors(x) || Floors(x))) || Breaks(x)) return;
    best_ = price, found_ = true;
    capped |= rough;
    x_ = x;
    brk_ = brk_now_, leave_ = leave_now_;
    for (const auto& [v, i] : set_) brk_[v] = x[i];
  }

  // Each of these: false if nothing is wrong, else all ways out were tried.

  bool Holes(const std::vector<int64_t>& x) {  // between two windows
    for (size_t i = 0; i < x.size(); ++i) {
      std::vector<Range> left, right;
      bool in = false;
      for (const Range& r : y_.range[i]) {
        in |= r.first <= x[i] && x[i] <= r.second;
        if (r.second < x[i]) left.push_back(r);
        if (r.first > x[i]) right.push_back(r);
      }
      if (in) continue;
      const std::vector<Range> old = y_.range[i];
      for (const auto* part : {&left, &right}) {
        if (part->empty()) continue;
        y_.range[i] = *part;
        Try();
      }
      y_.range[i] = old;
      return true;
    }
    return false;
  }

  void With(int a, int b, int64_t w) {
    y_.links.push_back({a, b, w});
    Try();
    y_.links.pop_back();
  }

  bool Doors(const std::vector<int64_t>& x) {
    for (size_t g = 0; g < y_.doors.size(); ++g) {
      const auto& all = y_.doors[g];
      for (const auto& t : all) {
        std::vector<TcSystem::Work> s;
        for (const auto& w : all) {
          if (x[w.i] <= x[t.i] && x[t.i] < x[w.last] + w.var) s.push_back(w);
        }
        if (static_cast<int64_t>(s.size()) <= lim_->docks.cap[g]) continue;
        s.resize(lim_->docks.cap[g] + 1);
        for (size_t i = 0; i < s.size(); ++i) {
          for (size_t j = 0; j < s.size(); ++j) {
            // The two sides of a direct transfer are one unknown, twice there.
            if (s[i].Same(s[j]) || Twice(s, i) || Twice(s, j)) continue;
            With(s[i].last, s[j].i, s[i].var);
          }
        }
        return true;
      }
    }
    return false;
  }
  static bool Twice(const std::vector<TcSystem::Work>& s, size_t i) {
    for (size_t k = 0; k < i; ++k) {
      if (s[k].Same(s[i])) return true;
    }
    return false;
  }

  bool Floors(const std::vector<int64_t>& x) {
    for (size_t g = 0; g < y_.floors.size(); ++g) {
      const auto& all = y_.floors[g];
      for (const auto& t : all) {
        std::vector<TcSystem::Stay> s;
        for (const auto& w : all) {
          if (x[w.drop] <= x[t.drop] && x[t.drop] < x[w.take] + w.var) {
            s.push_back(w);
          }
        }
        for (int d = 0; d < p_.D; ++d) {
          std::sort(s.begin(), s.end(),
                    [&](const auto& a, const auto& b) { return a.q[d] > b.q[d]; });
          int64_t sum = 0;
          size_t num = 0;
          while (num < s.size() && sum <= lim_->stocks.cap[g][d]) {
            sum += s[num++].q[d];
          }
          if (sum <= lim_->stocks.cap[g][d]) continue;
          for (size_t i = 0; i < num; ++i) {
            for (size_t j = 0; j < num; ++j) {
              if (i != j) With(s[i].take, s[j].drop, s[i].var);
            }
          }
          return true;
        }
      }
    }
    return false;
  }

  bool Breaks(const std::vector<int64_t>& x) {
    brk_now_.assign(p_.V, 0), leave_now_.assign(p_.V, -1);
    for (size_t k = 0; k < rest_.size(); ++k) {
      const TcSystem::Route& r = y_.routes[rest_[k]];
      if (Fits(r, x)) continue;
      const TcVehicle& v = p_.d->vehicles[r.v];
      rest_.erase(rest_.begin() + k);
      const int b = y_.New(v.brk_lo, v.brk_hi);
      set_.push_back({r.v, b});
      With(r.back, b, 0);
      With(b, r.leave, v.brk_dur);
      for (const TcSystem::Gap& g : r.gaps) {
        y_.links.push_back({g.a, b, g.var});
        y_.links.push_back({b, g.b, v.brk_dur});
        With(g.a, g.b, g.var + g.hop + v.brk_dur);
        y_.links.resize(y_.links.size() - 2);
      }
      set_.pop_back();
      y_.range.pop_back();
      rest_.insert(rest_.begin() + k, &r - y_.routes.data());
      return true;
    }
    return false;
  }
  // Is there room for the break in the times as they are?
  bool Fits(const TcSystem::Route& r, const std::vector<int64_t>& x) {
    const TcVehicle& v = p_.d->vehicles[r.v];
    if (x[r.back] <= v.brk_hi) {
      brk_now_[r.v] = std::max(v.brk_lo, x[r.back]);
      return true;
    }
    const TcSystem::Gap& one = r.gaps[0];
    if (v.brk_lo + v.brk_dur <= x[one.b] - one.hop) {  // leaves after it
      brk_now_[r.v] = v.brk_lo;
      leave_now_[r.v] = std::max(x[r.leave], v.brk_lo + v.brk_dur);
      if (leave_now_[r.v] <= v.leave_hi) return true;
      leave_now_[r.v] = -1;
    }
    for (const TcSystem::Gap& g : r.gaps) {
      const int64_t b = std::max(v.brk_lo, x[g.a] + g.var);
      if (b <= v.brk_hi && b + v.brk_dur <= x[g.b] &&
          x[g.b] - x[g.a] - g.var >= g.hop + v.brk_dur) {
        brk_now_[r.v] = b;
        return true;
      }
    }
    return false;
  }

  const TcPrep& p_;
  const TcLimits* lim_ = nullptr;
  TcSystem y_;
  TcLp lp_;
  int64_t best_ = 0, nodes_ = 0;
  bool found_ = false;
  std::vector<int> rest_;                 // routes whose break is not placed
  std::vector<std::pair<int, int>> set_;  // (vehicle, unknown) of the others
  std::vector<int64_t> hi_, x_, brk_, brk_now_, leave_, leave_now_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_EXACT_H_
