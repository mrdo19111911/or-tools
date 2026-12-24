// Fragment of routing_ils.cc (textual include): [d25g] user constraints of the
// exact routes path (FastIlsRxBuildRules). A constraint whose only sequence
// variable is one NextVar(a) is tabulated: for each value b, the window it puts
// on a cumul ("if a is followed by b then CumulVar(c) in [lo, hi]"), or the arc
// is banned. The others are evaluated on complete routes (FastIlsRx::tops).
namespace {

std::string FastIlsRxBuildRules(const RoutingModel& model, FastIlsRx* d) {
  const FastIlsUcModel& uc = *d->uc;
  if (uc.tops.empty()) return "";
  const size_t n = d->n;
  const auto ban = [&](int a, int b) {
    if (d->ban.empty()) d->ban.assign(n * n, 0);
    d->ban[a * n + b] = 1;
  };
  std::map<std::pair<int, int>, std::vector<FastIlsRxRule>> rules;
  for (int t = 0; t < static_cast<int>(uc.tops.size()); ++t) {
    const int id = uc.tops[t];
    FastIlsRxAtoms atoms;
    if (!FastIlsRxTopOk(uc.nodes, id, &atoms)) return "user constraint: " + uc.texts[t];
    FastIlsRxRule rule;
    int64_t lo = 0, hi = 0;  // domain of the cumul
    if (atoms.cum >= 0) {
      std::tie(rule.chain, rule.second) = d->dim_chain[atoms.cum_dim];
      rule.node = atoms.cum;
      const FastIlsRxChain& c = d->chains[rule.chain];
      const FastIlsRxDim& dim = rule.second ? c.y : c.t;
      lo = dim.lo[rule.node];
      hi = dim.hi[rule.node];
    }
    if (atoms.seq.size() != 1 || atoms.seq.begin()->first != kUcNext) {
      d->tops.push_back(id);
      continue;
    }
    const int a = atoms.seq.begin()->second;
    const bool start = model.IsStart(a);
    if (!start && FastIlsInactive(model, a)) {  // Next(a) is a
      const FastIlsUcRange w = FastIlsRxTopWindow(
          uc.nodes, id, [a](const FastIlsUcNode&) -> int64_t { return a; });
      if (w.lo > lo || w.hi < hi) return "constraint on an inactive index: " + uc.texts[t];
      continue;
    }
    for (int b = 0; b < d->n; ++b) {
      if (!model.NextVar(a)->Contains(b)) continue;
      if (b < d->size && model.IsStart(b)) continue;
      const FastIlsUcRange w = FastIlsRxTopWindow(
          uc.nodes, id, [b](const FastIlsUcNode&) -> int64_t { return b; });
      const bool never = w.lo > w.hi || (atoms.cum >= 0 && (w.lo > hi || w.hi < lo));
      if (never && b != a) {
        ban(a, b);
      } else if (never) {  // a must be served
        d->penalty[a] = -1;
      } else if (atoms.cum >= 0 && (w.lo > lo || w.hi < hi)) {
        rule.lo = w.lo;
        rule.hi = w.hi;
        // Several constraints on the same cumul: one window.
        std::vector<FastIlsRxRule>& list = rules[{a, b}];
        bool merged = false;
        for (FastIlsRxRule& r : list) {
          if (r.chain != rule.chain || r.second != rule.second || r.node != rule.node) continue;
          r.lo = std::max(r.lo, rule.lo);
          r.hi = std::min(r.hi, rule.hi);
          merged = true;
        }
        if (!merged) list.push_back(rule);
      }
    }
  }
  if (rules.empty()) return "";
  d->rule_of.assign(n * n, -1);
  for (auto& [arc, list] : rules) {
    d->rule_of[static_cast<size_t>(arc.first) * n + arc.second] = d->rules.size();
    d->rules.push_back(std::move(list));
  }
  return "";
}

// Upper bound of |cost| of any routes, so that the int64 sums of the search (at
// most twice this) stay below kFastIlsRxNone. The evaluation uses earliest
// arrivals and shortest durations: at most the latest opening + all transits.
double FastIlsRxCostBound(const FastIlsRx& d) {
  const auto big = [](int64_t x) { return std::abs(static_cast<double>(x)); };
  const auto arcs = [&](const std::vector<std::vector<int64_t>>& mats) {
    double sum = 0;  // one arc out of every index
    for (int a = 0; a < d.size; ++a) {
      double most = 0;
      for (const std::vector<int64_t>& m : mats) {
        for (int b = 0; b < d.n; ++b) most = std::max(most, big(m[static_cast<size_t>(a) * d.n + b]));
      }
      sum += most;
    }
    return sum;
  };
  double sum = big(d.offset) + arcs(d.cost);
  for (const int64_t f : d.fixed) sum += big(f);
  for (const int i : d.visits) sum += std::max(0.0, static_cast<double>(d.penalty[i]));
  for (int c = 0; c < static_cast<int>(d.chains.size()); ++c) {
    const FastIlsRxChain& x = d.chains[c];
    if (!x.Costs()) continue;
    const double transits = arcs(x.t.mat);
    double open = 0, cap = 0, wait = 0;
    for (const int64_t t : x.t.lo) open = std::max(open, big(t));
    for (const int64_t s : x.t.s0) wait += big(s);
    for (const auto& list : d.rules) {
      for (const FastIlsRxRule& r : list) {
        if (r.chain == c && !r.second) open = std::max(open, static_cast<double>(r.lo));
      }
    }
    for (const int id : d.tops) {  // windows known with the routes only
      FastIlsRxAtoms atoms;
      FastIlsRxTopOk(d.uc->nodes, id, &atoms);
      if (atoms.cum >= 0 && atoms.cum_dim == x.t.dim) open = std::max(open, big(x.t.hi[atoms.cum]));
    }
    double rest = 0;
    for (const FastIlsBreaks& b : x.brk) {
      double all = 0;
      for (size_t k = 0; k < b.dur.size(); ++k) {
        all += big(b.dur[k]);
        open = std::max(open, big(b.a[k]));
      }
      for (const int64_t s : b.svc) all += big(s);
      rest = std::max(rest, all);
    }
    for (const int64_t q : x.t.cap) cap = std::max(cap, big(q));
    const double time = std::min(cap, open + transits + wait + rest);
    sum += big(x.gspan) * time;
    double most = 0;
    for (size_t v = 0; v < x.wage.size(); ++v) {
      sum += big(x.wage[v]) * time;
      most = std::max(most, big(x.per_transit[v]));
    }
    sum += most * transits;
  }
  return sum;
}

}  // namespace
