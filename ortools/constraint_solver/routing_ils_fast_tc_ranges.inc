// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: values that the time
// cumul of a visit may have, and those it keeps when the visit is left out.
namespace {

// Ranges of a variable. Holes are looked for at a coarse step; while the count of
// values tells that some were missed, at a finer one. False: no time left.
bool FastIlsTcDomain(FastIlsTc* m, const IntVar* v, std::vector<FastIlsUcRange>* domain) {
  const int64_t lo = v->Min(), hi = v->Max();
  std::vector<FastIlsUcRange>& out = *domain;
  out = {{lo, hi}};
  if (v->Size() == static_cast<uint64_t>(hi - lo) + 1) return true;
  int64_t asked = 0;
  for (int64_t step = std::max<int64_t>(1, (hi - lo) / 1024);; step = std::max<int64_t>(1, step / 32)) {
    out = {{lo, lo}};
    uint64_t count = 0;
    bool in = true;
    // First x in (a, b] on the other side; b is on that side.
    const auto edge = [&](int64_t a, int64_t b) {
      while (b - a > 1) {
        const int64_t mid = a + (b - a) / 2;
        (v->Contains(mid) == in ? a : b) = mid;
      }
      return b;
    };
    for (int64_t x = lo; x < hi;) {
      if ((++asked & 65535) == 0 && m->Late()) return m->Fail("no time left to read the model");
      const int64_t y = std::min(hi, x + step);
      if (v->Contains(y) != in) {
        const int64_t e = edge(x, y);
        if (in) out.back().hi = e - 1;
        if (!in) out.push_back({e, e});
        in = !in;
      }
      x = y;
    }
    out.back().hi = hi;
    for (const FastIlsUcRange& r : out) count += r.hi - r.lo + 1;
    if (count == v->Size() || step == 1) return true;
  }
}

// Ranges left once the forbidden ones of the dimension (NotMemberCt of the user
// on a cumul, which the parser does not report) are taken out.
int64_t FastIlsTcLo(const ClosedInterval& x) { return x.start; }
int64_t FastIlsTcHi(const ClosedInterval& x) { return x.end; }
int64_t FastIlsTcLo(const FastIlsUcRange& x) { return x.lo; }
int64_t FastIlsTcHi(const FastIlsUcRange& x) { return x.hi; }
template <typename List>  // sorted, disjoint
std::vector<FastIlsUcRange> FastIlsTcMinus(const std::vector<FastIlsUcRange>& all,
                                           const List& out) {
  std::vector<FastIlsUcRange> left;
  for (FastIlsUcRange r : all) {
    for (const auto& x : out) {
      const int64_t lo = FastIlsTcLo(x), hi = FastIlsTcHi(x);
      if (hi < r.lo || lo > r.hi) continue;
      if (lo > r.lo) left.push_back({r.lo, lo - 1});
      if (hi >= r.hi) {
        r.hi = r.lo - 1;
        break;
      }
      r.lo = hi + 1;
    }
    if (r.lo <= r.hi) left.push_back(r);
  }
  return left;
}

// Adds to *out the values of [lo, hi] for which all rules `tops` of visit i hold
// on vehicle v.
void FastIlsTcRuleRanges(const FastIlsTc& m, const std::vector<int>& tops, int v,
                         int64_t lo, int64_t hi, std::vector<FastIlsUcRange>* out) {
  bool all = true;
  for (const int t : tops) {
    const FastIlsUcRange r = FastIlsUcEval(
        m.uc.nodes, t,
        [&](const FastIlsUcNode& x) -> FastIlsUcRange {
          if (x.op == kUcCum) return {lo, hi};
          if (x.op == kUcVeh) return {v, v};
          return {v >= 0, v >= 0};
        },
        [](const FastIlsUcNode&) { return kFastIlsUcMax; });
    if (r.hi == 0) return;
    all &= r.lo != 0;
  }
  if (all) {
    if (!out->empty() && out->back().hi + 1 >= lo) {
      out->back().hi = hi;
    } else {
      out->push_back({lo, hi});
    }
    return;
  }
  if (lo == hi) return;
  const int64_t mid = lo + (hi - lo) / 2;
  FastIlsTcRuleRanges(m, tops, v, lo, mid, out);
  FastIlsTcRuleRanges(m, tops, v, mid + 1, hi, out);
}

// Values of the time of every visit, whatever the vehicle: m->open.
bool FastIlsTcOpen(FastIlsTc* m) {
  std::unordered_map<int64_t, std::vector<const FastIlsTcCut*>> cuts;
  for (const FastIlsTcCut& c : m->cuts) {
    if (c.dim != m->time_dim || m->role[c.i].order < 0) {
      return m->Fail("forbidden values of a cumul other than the time of a visit");
    }
    cuts[c.i].push_back(&c);
  }
  m->open.assign(m->role.size(), {});
  for (int64_t i = 0; i < m->model.Size(); ++i) {
    if (m->role[i].order < 0) continue;
    std::vector<FastIlsUcRange>& all = m->open[i];
    if (!FastIlsTcDomain(m, m->time->CumulVar(i), &all)) return false;
    all = FastIlsTcMinus(all, m->time->forbidden_intervals()[i]);
    if (const auto it = cuts.find(i); it != cuts.end()) {
      for (const FastIlsTcCut* const c : it->second) all = FastIlsTcMinus(all, c->out);
    }
    if (all.empty()) return m->Fail("no time left for " + FastIlsTcName(*m, i));
  }
  return true;
}

// Times of the visits that a plan leaves out, m->rest: the rules of the user hold
// for them too (CumulVar(take) >= CumulVar(drop) + x, whether served or not).
bool FastIlsTcRest(FastIlsTc* m, const std::vector<FastIlsTcSync>& sync) {
  std::vector<std::vector<FastIlsUcRange>> may(m->role.size());
  m->rest.assign(m->role.size(), 0);
  for (int64_t i = 0; i < m->model.Size(); ++i) {
    if (m->role[i].order < 0) continue;
    if ((i & 63) == 0 && m->Late()) return m->Fail("no time left to read the model");
    const FastIlsTcOrder& o = m->orders[m->role[i].order];
    if (m->node_tops[i].empty() || (o.forced && i == o.q)) {
      may[i] = m->open[i];
    } else {
      for (const FastIlsUcRange& r : m->open[i]) {
        FastIlsTcRuleRanges(*m, m->node_tops[i], -1, r.lo, r.hi, &may[i]);
      }
    }
    if (may[i].empty()) return m->Fail("rule that forces " + FastIlsTcName(*m, i));
    m->rest[i] = may[i][0].lo;
  }
  // First allowed value from x on, -1: none.
  const auto next = [&may](int64_t i, int64_t x) {
    for (const FastIlsUcRange& r : may[i]) {
      if (r.hi >= x) return std::max(r.lo, x);
    }
    return int64_t{-1};
  };
  // The least values, raised until each rule holds; a drop has few of them.
  for (int turn = 0, change = 1; change && turn < 64; ++turn) {
    change = 0;
    for (const FastIlsTcSync& s : sync) {
      const FastIlsTcRole& r = m->role[s.u];
      const int64_t l = m->orders[r.order].l[r.hub];
      const auto raise = [&](int64_t i, int64_t to) {
        if (m->rest[i] < 0 || to <= m->rest[i]) return;
        m->rest[i] = next(i, to);
        change = 1;
      };
      if (m->rest[l] >= 0 && s.lo > kFastIlsUcMin) raise(l, CapAdd(m->rest[s.u], s.lo));
      if (m->rest[l] >= 0 && s.hi < kFastIlsUcMax) raise(s.u, CapSub(m->rest[l], s.hi));
    }
  }
  for (const FastIlsTcSync& s : sync) {
    if (m->rest[s.u] < 0 || m->rest[m->orders[m->role[s.u].order].l[m->role[s.u].hub]] < 0) {
      return m->Fail("rule that forces " + FastIlsTcName(*m, s.u));
    }
  }
  return true;
}

}  // namespace
