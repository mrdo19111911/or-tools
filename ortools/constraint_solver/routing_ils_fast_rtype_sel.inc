// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d23a]
// RtSel, the gaps of route v where visit c (type t, policy p) can go, in one
// scan of the route (RtScan) and one pass: ok[i] for gap i (before s[i],
// len = at the end). Returns nullptr when c has no type (nothing changes).
// The route is assumed to pass (RtFixRuin / safety nets). Inserting c at
// gap i only changes the state of t:
// - c's own checks use on_at[i] (plus t itself for UP_TO: its last UP_TO
//   position is >= its own); hard and same-vehicle rules use the route's
//   presence (plus t), independent of i.
// - ADDED: t becomes on from i up to z, the first REMOVED visit of t at
//   >= i that was skipped (it now removes; after it the counts are as
//   before). Fails if a non-REMOVED visit in [i, z) has t in temp(its
//   type), or if z's "when removing" sets are not met by on_at[z] + t.
// - UP_TO: t becomes on at every position < i: fails if a non-REMOVED visit
//   before i has t in temp(its type).
// - SIMUL: A and R both grow: nothing else changes.
// - REMOVED: skipped (no effect) if t is not counted on at i. Else its "when
//   removing" sets need on_at[i], and t turns off on [i, y) where the count
//   was 1 (y: the first REMOVED visit of t at >= i removing the last one; it
//   is skipped then, and after it the counts are as before) unless an UP_TO
//   visit of t comes later: fails if t was the only type meeting a set of a
//   visit checked there.
  const char* RtSel(int v, int c, std::vector<char>& ok) {
    const FastIlsRtData& r = d_.rt;
    const int t = r.type[c];
    if (t < 0) return nullptr;
    const int w = rt_w_;
    const std::vector<int>& rv = seq_[v];
    const int* s = rv.data();
    const int len = rv.size();
    if (static_cast<int>(ok.size()) < len + 1) ok.resize(len + 1);
    char* o = ok.data();
    if (!rt_alone_[c] && len == 0) {
      o[0] = 0;
      return o;
    }
    RtScan(s, len);
    const uint8_t p = r.pol[c];
    if (p == kRtRemoved) {
      RtSelRemoved(s, len, t, o);
      return o;
    }
    // Global rules (no gap dependence).
    bool g = !r.self_hard[t] && !FastIlsRtMeets(r.Hard(t), rt_pm_.data(), w);
    for (int j = r.sv.Begin(t); g && j < r.sv.End(t); ++j) {
      const uint64_t* st = r.sv.Set(j, w);
      g = FastIlsRtBit(st, t) || FastIlsRtMeets(st, rt_pm_.data(), w);
    }
    if (!g) {
      std::fill(o, o + len + 1, 0);
      return o;
    }
    const uint64_t* tm = r.Temp(t);
    const bool up = p == kRtUpTo;
    const bool self_temp = up && FastIlsRtBit(tm, t);
    auto own = [&](int i) -> bool {
      const uint64_t* on = &rt_on_at_[static_cast<size_t>(i) * w];
      if (self_temp || FastIlsRtMeets(tm, on, w)) return false;
      if (p != kRtUpTo && !RtSetsMet(r.add, t, on)) return false;
      if (p != kRtAdded) {
        for (int j = r.rem.Begin(t); j < r.rem.End(t); ++j) {
          const uint64_t* st = r.rem.Set(j, w);
          if (!(up && FastIlsRtBit(st, t)) && !FastIlsRtMeets(st, on, w)) {
            return false;
          }
        }
      }
      return true;
    };
    // Does the visit at k have t in temp(its type) (non-REMOVED)?
    auto hit = [&](int k) -> bool {
      const int u = r.type[s[k]];
      return u >= 0 && r.pol[s[k]] != kRtRemoved &&
             FastIlsRtBit(r.Temp(u), t);
    };
    if (p == kRtAdded) {
      bool f = false;     // a conflict in [i, z)
      bool zbad = false;  // z's "when removing" sets not met
      for (int i = len; i >= 0; --i) {
        if (i < len) {
          if (r.type[s[i]] == t && r.pol[s[i]] == kRtRemoved && rt_skip_[i]) {
            f = false;
            const uint64_t* on = &rt_on_at_[static_cast<size_t>(i) * w];
            zbad = false;
            for (int j = r.rem.Begin(t); !zbad && j < r.rem.End(t); ++j) {
              const uint64_t* st = r.rem.Set(j, w);
              zbad = !FastIlsRtBit(st, t) && !FastIlsRtMeets(st, on, w);
            }
          } else if (!f && hit(i)) {
            f = true;
          }
        }
        o[i] = !f && !zbad && own(i);
      }
    } else if (up) {
      bool f = false;  // a conflict before i
      for (int i = 0; i <= len; ++i) {
        o[i] = !f && own(i);
        if (i < len && !f) f = hit(i);
      }
    } else {
      for (int i = 0; i <= len; ++i) o[i] = own(i);
    }
    return o;
  }
  // REMOVED c of type t (see RtSel), after RtScan.
  void RtSelRemoved(const int* s, int len, int t, char* o) {
    const FastIlsRtData& r = d_.rt;
    const int w = rt_w_;
    // cnt[k] = A[t] - R[t] before position k (rt_d_, reused buffer).
    rt_d_.resize(len + 1);
    int cnt = 0;
    for (int k = 0; k < len; ++k) {
      rt_d_[k] = cnt;
      if (r.type[s[k]] != t) continue;
      const uint8_t q = r.pol[s[k]];
      if (q == kRtAdded) ++cnt;
      if (q == kRtRemoved && !rt_skip_[k]) --cnt;
    }
    rt_d_[len] = cnt;
    const int luv = rt_luv_[t];
    // Was t the only type meeting a set checked at k (visit x)?
    auto crit = [&](int k) -> bool {
      const int x = s[k];
      const int u = r.type[x];
      if (u < 0) return false;
      const uint8_t q = r.pol[x];
      if (q == kRtRemoved && rt_skip_[k]) return false;
      const uint64_t* on = &rt_on_at_[static_cast<size_t>(k) * w];
      if (q == kRtAdded || q == kRtSimul) {
        for (int j = r.add.Begin(u); j < r.add.End(u); ++j) {
          if (FastIlsRtOnly(r.add.Set(j, w), on, w, t)) return true;
        }
      }
      if (q != kRtAdded) {
        for (int j = r.rem.Begin(u); j < r.rem.End(u); ++j) {
          if (FastIlsRtOnly(r.rem.Set(j, w), on, w, t)) return true;
        }
      }
      return false;
    };
    bool h = false;  // a broken visit in [i, y)
    for (int i = len; i >= 0; --i) {
      if (i < len) {
        const int x = s[i];
        if (r.type[x] == t && r.pol[x] == kRtRemoved && !rt_skip_[i] &&
            rt_d_[i] == 1) {
          h = false;
        } else if (!h && rt_d_[i] == 1 && luv < i && crit(i)) {
          h = true;
        }
      }
      if (rt_d_[i] == 0) {
        o[i] = 1;  // skipped: no effect at all
      } else {
        o[i] = !h && RtSetsMet(r.rem, t, &rt_on_at_[static_cast<size_t>(i) * w]);
      }
    }
  }
  std::vector<int> rt_d_;
