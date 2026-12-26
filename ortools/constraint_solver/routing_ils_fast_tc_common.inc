// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: one set of windows
// for visits that must stay at one location.
namespace {

// Ranges of the start of a work of `var` in the windows w (hi: end of the work).
std::vector<FastIlsUcRange> FastIlsTcStarts(const std::vector<TcWindow>& w,
                                            int64_t var, int64_t most) {
  std::vector<FastIlsUcRange> out;
  for (const TcWindow& x : w) {
    const int64_t hi = std::min(x.hi - var, most);
    if (x.lo > hi) continue;
    if (!out.empty() && x.lo <= out.back().hi + 1) {
      out.back().hi = std::max(out.back().hi, hi);
    } else {
      out.push_back({x.lo, hi});
    }
  }
  return out;
}

// Visits of one place that share docks or stock must stay one location. If their
// windows differ by more than the work times (hours forbidden for the arrivals,
// works of several lengths): the starts that suit all of them, a few may be lost.
// False: no such starts for some type, or not all visits are allowed for it.
bool FastIlsTcCommonWindows(FastIlsTc* m, const std::vector<int64_t>& set) {
  std::vector<std::vector<TcWindow>> common(m->type_rep.size());
  int64_t longest = 0;
  for (const int64_t i : set) longest = std::max(longest, m->var[i]);
  for (size_t k = 0; k < common.size(); ++k) {
    std::vector<TcWindow>& w = common[k];
    size_t closed = 0;
    for (const int64_t i : set) closed += m->win[k][i].empty();
    if (closed == set.size()) continue;
    if (closed > 0) return false;
    w = {{0, CapAdd(m->cumul_max, longest)}};
    for (const int64_t i : set) {
      std::vector<TcWindow> next;
      for (const TcWindow& a : w) {
        for (const FastIlsUcRange& r : m->win[k][i]) {
          const int64_t end = r.hi >= m->cumul_max ? a.hi : r.hi + m->var[i];
          const TcWindow b = {std::max(a.lo, r.lo), std::min(a.hi, end)};
          if (b.lo <= b.hi) next.push_back(b);
        }
      }
      w = std::move(next);
    }
    for (const int64_t i : set) {
      if (FastIlsTcStarts(w, m->var[i], m->cumul_max).empty()) return false;
    }
  }
  for (size_t k = 0; k < common.size(); ++k) {
    for (const int64_t i : set) m->win[k][i] = FastIlsTcStarts(common[k], m->var[i], m->cumul_max);
  }
  return true;
}

}  // namespace
