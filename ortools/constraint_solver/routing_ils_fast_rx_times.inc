// Fragment of routing_ils.cc (textual include): [d25g] schedule of given routes
// (FastIlsRxTimes): the cumuls and break starts that give the cost computed by
// FastIlsRxEval. The restores of the fast path fix them, so that the CP solver
// checks this schedule instead of looking for one with its finalizer.
namespace {

// Walks back over the zones of one route: cumuls T[i] (and Y[i] of the twin)
// ending in zone `pick` with arrival te and y = ye. False: internal error.
bool FastIlsRxBack(const FastIlsRx& d, int c, int v, const FastIlsRxRoute& r,
                   int pick, int64_t te, int64_t ye, std::vector<int64_t>* T,
                   std::vector<int64_t>* Y, std::vector<int>* K) {
  const FastIlsRxChain& x = d.chains[c];
  const FastIlsBreaks* const b = x.brk_of[v] < 0 ? nullptr : &x.brk[x.brk_of[v]];
  const int len = r.seq.size();
  T->assign(len, te);
  Y->assign(len, ye);
  K->assign(len, 0);
  int at = pick;
  for (int i = len - 1;; --i) {
    const FastIlsRxZone& z = r.ch[c].zones[i][at];
    (*K)[i] = z.k;
    if (i == 0) return true;
    const FastIlsRxZone& p = r.ch[c].zones[i - 1][z.from];
    const int u = r.seq[i - 1], w = r.seq[i];
    const int64_t t = x.t.Transit(d.n, v, u, w);
    int64_t s0 = x.t.s0[u], s1 = x.t.s1[u], cut = kFastIlsRxInf;
    if (z.k > p.k) {
      const int m = p.k * (b->nb + 1) + z.k - p.k;
      cut = b->gmax[m] - b->svc[u];
      s0 = std::max(s0, b->dsum[m] + std::max<int64_t>(0, b->svc[u] - t));
    }
    // Range of y at u, then of T; y - T in [p.dl, p.dh].
    const int64_t tw = (*T)[i], yw = (*Y)[i];
    int64_t lo = p.tl, hi = std::min(p.th, cut);
    int64_t t2 = 0, y0 = p.yl, y1 = p.yh;
    if (x.y.dim >= 0) t2 = x.y.Transit(d.n, v, u, w);
    if (x.y.dim >= 0 && x.linked[u]) {
      s0 = std::max(s0, x.y.s0[u]);
      s1 = std::min(s1, x.y.s1[u]);
    } else if (x.y.dim >= 0) {
      y0 = std::max(y0, yw - t2 - x.y.s1[u]);
      y1 = std::min(y1, yw - t2 - x.y.s0[u]);
    } else {
      y0 = y1 = yw;  // departure time
    }
    lo = std::max(lo, tw - t - s1);
    hi = std::min(hi, tw - t - s0);
    int64_t y = 0;
    if (x.y.dim >= 0 && x.linked[u]) {  // y = T + const
      const int64_t gap = (yw - t2) - (tw - t);
      lo = std::max(lo, y0 - gap);
      hi = std::min(hi, y1 - gap);
      y = lo + gap;
    } else {
      lo = std::max(lo, y0 - p.dh);
      hi = std::min(hi, y1 - p.dl);
      y = std::max(y0, lo + p.dl);
      if (y > std::min(y1, lo + p.dh)) return false;
    }
    if (lo > hi) return false;
    (*T)[i - 1] = lo;
    (*Y)[i - 1] = y;
    at = z.from;
  }
}

// Starts of the breaks of v, in the order of FastIlsBreaks.
void FastIlsRxPlaceBreaks(const FastIlsBreaks& b, const FastIlsRxRoute& r,
                          const std::vector<int64_t>& T, const std::vector<int>& K,
                          std::vector<int64_t>* starts) {
  int64_t t = -kFastIlsRxInf;
  int k = 0;
  const auto until = [&](int to) {
    for (; k < to; ++k) {
      t = std::max(t, b.a[k]);
      starts->push_back(t);
      t += b.dur[k];
    }
  };
  until(K[0]);
  for (size_t i = 0; i < T.size(); ++i) {
    t = std::max(t, T[i] + b.svc[r.seq[i]]);
    until(i + 1 < T.size() ? K[i + 1] : b.nb);
  }
}

}  // namespace

FastIlsRxFixes FastIlsRxTimes(const RoutingModel& model,
                              const std::vector<std::vector<int64_t>>& routes) {
  FastIlsRxFixes out;
  const std::shared_ptr<const FastIlsRx> rx = FastIlsState(&model).rx;
  if (rx == nullptr) return out;
  const FastIlsRx& d = *rx;
  FastIlsRxSearch search(d, 0);
  if (!search.Init(routes)) return out;
  const std::vector<FastIlsRxRoute>& r = search.routes();
  std::vector<int64_t> T, Y;
  std::vector<int> K;
  for (int c = 0; c < static_cast<int>(d.chains.size()); ++c) {
    const FastIlsRxChain& x = d.chains[c];
    if (x.Plain()) continue;
    std::vector<FastIlsRxUse> use;
    for (int v = 0; v < d.nv; ++v) {
      if (r[v].Used()) use.push_back({v, &r[v].ch[c].ends, r[v].ch[c].transit});
    }
    FastIlsRxChoice choice;
    FastIlsRxChainCost(x, use, &choice);
    std::vector<int> pick(d.nv, 0);
    std::vector<int64_t> from(d.nv, -kFastIlsRxInf);
    for (size_t i = 0; i < use.size() && x.Costs(); ++i) {
      pick[use[i].v] = choice.pick[i];
      from[use[i].v] = choice.from;
    }
    const RoutingDimension* const t = model.GetDimensions()[x.t.dim];
    const RoutingDimension* const y = x.y.dim < 0 ? nullptr : model.GetDimensions()[x.y.dim];
    for (int v = 0; v < d.nv; ++v) {
      const FastIlsRxZone& z = r[v].ch[c].zones.back()[pick[v]];
      int64_t te = z.tl, ye = std::max(z.yl, te + z.dl);
      if (y == nullptr) {  // departure ye >= from, shortest duration
        ye = std::max(from[v], z.tl + z.dh);
        te = ye - z.dh;
      }
      if (!FastIlsRxBack(d, c, v, r[v], pick[v], te, ye, &T, &Y, &K)) return {};
      for (size_t i = 0; i < T.size(); ++i) {
        out.cumuls.push_back({t->CumulVar(r[v].seq[i]), T[i]});
        if (y != nullptr) out.cumuls.push_back({y->CumulVar(r[v].seq[i]), Y[i]});
      }
      if (x.brk_of[v] < 0) continue;
      std::vector<IntervalVar*> ivs = t->GetBreakIntervalsOfVehicle(v);
      std::stable_sort(ivs.begin(), ivs.end(), [](const IntervalVar* a, const IntervalVar* b) {
        return a->StartMin() < b->StartMin();
      });
      std::vector<int64_t> starts;
      FastIlsRxPlaceBreaks(x.brk[x.brk_of[v]], r[v], T, K, &starts);
      for (size_t k = 0; k < ivs.size(); ++k) out.breaks.push_back({ivs[k], starts[k]});
    }
  }
  return out;
}

bool FastIlsRxFirstRefused(const RoutingModel& model) {
  const FastIlsModelState& state = FastIlsState(&model);
  return state.rx != nullptr && state.rx_first_refused;
}
