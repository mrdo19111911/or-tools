// Something of which only so much may be in use at a time: doors, floor space.
// One sweep over its jobs in order of begin puts off those that find no room.
#ifndef TC_LEVEL_H_
#define TC_LEVEL_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_time.h"

namespace operations_research::ils_tc {

struct TcJob {
  int x = -1;            // node whose begin starts the use
  int64_t t = 0;         // its begin
  int64_t min_len = 0;   // the use lasts at least so long
  int64_t release = 0;   // and at least until then
  const int64_t* need = nullptr;  // [d]
  int64_t floor = 0;     // > 0: found by the sweep, do not begin before
  int64_t End() const { return std::max(release, t + min_len); }
};

class TcLevel {
 public:
  TcLevel(TcState* state, TcTime* time) : s_(*state), t_(*time) {}

  // Jobs that must wait get a floor. False: gave up; there may still be a
  // schedule. `coin()`: true to try the less obvious choice where there is one.
  template <class Coin>
  bool Sweep(std::vector<TcJob>* jobs, const int64_t* cap, int D,
             const Coin& coin) {
    std::vector<TcJob>& a = *jobs;
    auto before = [&](const TcJob& i, const TcJob& j) {
      if (i.t != j.t) return i.t < j.t;
      const int64_t f = s_.n[i.x].F, g = s_.n[j.x].F;
      return f != g ? f < g : i.x < j.x;
    };
    for (int round = 0; round < kRounds; ++round) {
      std::sort(a.begin(), a.end(), before);
      sum_.assign(D, 0), act_.clear();
      bool again = false;
      for (size_t i = 0; i < a.size() && !again;) {
        TcJob& x = a[i];
        for (size_t k = 0; k < act_.size();) {
          if (a[act_[k]].End() <= x.t) {
            Drop(a, k, D);
          } else {
            ++k;
          }
        }
        if (Room(x, cap, D)) {
          for (int d = 0; d < D; ++d) sum_[d] += x.need[d];
          act_.push_back(i++);
          continue;
        }
        // x waits until enough of the others are gone ...
        const int64_t free = FreeAt(a, x, cap, D);
        if (free < 0) return false;
        const int64_t to = t_.Fit(x.x, free);
        const bool can = to <= s_.n[x.x].F;
        // ... or one of them comes after x.
        if (!can || coin()) {
          const int64_t end = x.End();
          int y = -1;
          for (const int k : act_) {
            if (s_.n[a[k].x].F >= end && end > a[k].t &&
                (y < 0 || s_.n[a[k].x].F > s_.n[a[y].x].F)) {
              y = k;
            }
          }
          const int64_t late = y < 0 ? kTcInf : t_.Fit(a[y].x, end);
          if (y >= 0 && late <= s_.n[a[y].x].F) {
            a[y].floor = end, a[y].t = late;
            again = true;
            break;
          }
        }
        if (!can) return false;
        x.floor = free, x.t = to;
        for (size_t k = i; k + 1 < a.size() && before(a[k + 1], a[k]); ++k) {
          std::swap(a[k], a[k + 1]);
        }
      }
      if (!again) return true;
    }
    return false;
  }

  // Is there room for all of them as they are? For jobs cut from a longer
  // list: all that overlap some span of time.
  bool Fine(std::vector<TcJob>* jobs, const int64_t* cap, int D) {
    std::vector<TcJob>& a = *jobs;
    if (a.empty()) return true;
    sum_.assign(D, 0);
    for (const TcJob& x : a) {
      for (int d = 0; d < D; ++d) sum_[d] += x.need[d];
    }
    bool all = true;  // even if all were there at once
    for (int d = 0; d < D; ++d) all &= sum_[d] <= cap[d];
    if (all) return true;
    std::sort(a.begin(), a.end(),
              [](const TcJob& i, const TcJob& j) { return i.t < j.t; });
    sum_.assign(D, 0), act_.clear();
    for (size_t i = 0; i < a.size(); ++i) {
      for (size_t k = 0; k < act_.size();) {
        if (a[act_[k]].End() <= a[i].t) {
          Drop(a, k, D);
        } else {
          ++k;
        }
      }
      if (!Room(a[i], cap, D)) return false;
      for (int d = 0; d < D; ++d) sum_[d] += a[i].need[d];
      act_.push_back(i);
    }
    return true;
  }

 private:
  static constexpr int kRounds = 12;

  void Drop(const std::vector<TcJob>& a, size_t k, int D) {
    for (int d = 0; d < D; ++d) sum_[d] -= a[act_[k]].need[d];
    act_[k] = act_.back(), act_.pop_back();
  }
  bool Room(const TcJob& x, const int64_t* cap, int D) const {
    for (int d = 0; d < D; ++d) {
      if (sum_[d] + x.need[d] > cap[d]) return false;
    }
    return true;
  }
  // When the jobs under way leave room for x; -1 if never.
  int64_t FreeAt(const std::vector<TcJob>& a, const TcJob& x,
                 const int64_t* cap, int D) {
    ends_.clear();
    for (const int k : act_) ends_.push_back({a[k].End(), k});
    std::sort(ends_.begin(), ends_.end());
    left_ = sum_;
    for (const auto& [end, k] : ends_) {
      bool ok = true;
      for (int d = 0; d < D; ++d) {
        left_[d] -= a[k].need[d];
        ok &= left_[d] + x.need[d] <= cap[d];
      }
      if (ok) return end;
    }
    return -1;
  }

  TcState& s_;
  TcTime& t_;
  std::vector<int> act_;
  std::vector<int64_t> sum_, left_;
  std::vector<std::pair<int64_t, int>> ends_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_LEVEL_H_
