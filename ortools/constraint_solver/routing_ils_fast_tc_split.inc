// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: one set of windows
// per location: visits of one place whose windows differ are put apart.
namespace {

// Windows of the visits `set` for type k, as those of one location. False if
// they differ by more than their work times.
bool FastIlsTcOneWindow(const FastIlsTc& m, const std::vector<int64_t>& set, int k,
                        std::vector<TcWindow>* w) {
  std::map<int64_t, int64_t> ends, cut;  // cut: at the bound of the cumuls
  for (const int64_t i : set) {
    for (const FastIlsUcRange& r : m.win[k][i]) {
      const int64_t hi = r.hi + m.var[i];
      if (r.hi >= m.cumul_max) {
        int64_t& x = cut[r.lo];
        x = std::max(x, hi);
      } else {
        const auto [it, fresh] = ends.insert({r.lo, hi});
        if (!fresh) it->second = std::min(it->second, hi);
      }
    }
  }
  ends.insert(cut.begin(), cut.end());
  w->clear();
  for (const auto& [lo, hi] : ends) w->push_back({lo, hi});
  for (const int64_t i : set) {
    const auto got = FastIlsTcStarts(*w, m.var[i], m.cumul_max);
    const auto& want = m.win[k][i];
    if (got.size() != want.size()) return false;
    for (size_t x = 0; x < got.size(); ++x) {
      if (got[x].lo != want[x].lo || got[x].hi != want[x].hi) return false;
    }
  }
  return true;
}

// Locations with one set of windows per type; visits of one place that differ
// are put at several locations with free arcs between them.
void FastIlsTcSplitByWindows(FastIlsTc* m, const std::vector<int>& tag) {
  const int nk = m->type_rep.size();
  std::vector<TcWindow> w;
  const auto fits = [&](const std::vector<int64_t>& set) {
    for (int k = 0; k < nk; ++k) {
      if (!FastIlsTcOneWindow(*m, set, k, &w)) return false;
    }
    return true;
  };
  std::vector<std::vector<int64_t>> out;
  for (const std::vector<int64_t>& set : m->at) {
    if (fits(set) || (tag[set[0]] >= 0 && FastIlsTcCommonWindows(m, set) && fits(set))) {
      out.push_back(set);
      continue;
    }
    std::map<std::vector<int64_t>, std::vector<int64_t>> pieces;
    for (const int64_t i : set) {
      std::vector<int64_t> key;
      for (int k = 0; k < nk; ++k) {
        for (const FastIlsUcRange& r : m->win[k][i]) {
          key.push_back(r.lo);
          key.push_back(r.hi >= m->cumul_max ? -1 : r.hi + m->var[i]);
        }
        key.push_back(-2);
      }
      pieces[key].push_back(i);
    }
    for (const auto& [key, piece] : pieces) {
      if (fits(piece)) {
        out.push_back(piece);
      } else {
        for (const int64_t i : piece) out.push_back({i});
      }
    }
  }
  m->at = std::move(out);
  for (int l = 0; l < static_cast<int>(m->at.size()); ++l) {
    for (const int64_t i : m->at[l]) m->loc[i] = l;
  }
}

}  // namespace
