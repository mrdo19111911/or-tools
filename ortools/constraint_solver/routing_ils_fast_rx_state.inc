// Fragment of class FastIlsRxSearch (routing_ils_fast_rx_search.inc): [d25g]
// total cost, windows of the user constraints, set up, members.
 private:
  int Below(int n) { return static_cast<int>(rnd_() % static_cast<uint32_t>(n)); }
  double Real() { return rnd_() * (1.0 / 4294967296.0); }

  // Vehicles that are the same up to their number (only one empty route of
  // each kind is tried); neighbors of the visits, nearest first.
  void Prepare() {
    const size_t n = d_.n;
    const auto same_dim = [&](const FastIlsRxDim& x, int v, int w) {
      if (x.dim < 0) return true;
      const int a = d_.start[v], b = d_.start[w], e = d_.end[v], f = d_.end[w];
      bool ok = x.cap[v] == x.cap[w] && x.cls[v] == x.cls[w] && x.lo[a] == x.lo[b] &&
                x.hi[a] == x.hi[b] && x.lo[e] == x.lo[f] && x.hi[e] == x.hi[f] &&
                x.s0[a] == x.s0[b] && x.s1[a] == x.s1[b] &&
                x.Transit(n, v, a, e) == x.Transit(n, w, b, f);
      for (const int i : d_.visits) {
        ok = ok && x.Transit(n, v, a, i) == x.Transit(n, w, b, i) &&
             x.Transit(n, v, i, e) == x.Transit(n, w, i, f);
      }
      return ok;
    };
    const auto same = [&](int v, int w) {
      if (d_.Ruled() || !d_.ban.empty() || d_.fixed[v] != d_.fixed[w] ||
          d_.cost_cls[v] != d_.cost_cls[w]) {
        return false;
      }
      for (const int i : d_.visits) {
        if (d_.allowed[v * n + i] != d_.allowed[w * n + i] ||
            d_.Cost(v, d_.start[v], i) != d_.Cost(w, d_.start[w], i) ||
            d_.Cost(v, i, d_.end[v]) != d_.Cost(w, i, d_.end[w])) {
          return false;
        }
      }
      for (const FastIlsRxChain& x : d_.chains) {
        if (!same_dim(x.t, v, w) || !same_dim(x.y, v, w) || x.span_ub[v] != x.span_ub[w] ||
            x.brk_of[v] != x.brk_of[w] ||
            (x.y.dim >= 0 && x.linked[d_.start[v]] != x.linked[d_.start[w]]) ||
            (!x.wage.empty() && (x.wage[v] != x.wage[w] || x.per_transit[v] != x.per_transit[w]))) {
          return false;
        }
        // The visit transits of the starts (one class may hold several).
        if (x.brk_of[v] >= 0 && x.brk[x.brk_of[v]].svc[d_.start[v]] !=
                                    x.brk[x.brk_of[v]].svc[d_.start[w]]) {
          return false;
        }
      }
      return true;
    };
    kind_.assign(d_.nv, 0);
    for (int v = 0; v < d_.nv; ++v) {
      kind_[v] = v;
      for (int w = 0; w < v && kind_[v] == v; ++w) {
        if (kind_[w] == w && same(v, w)) kind_[v] = w;
      }
    }
    near_.resize(n);
    std::vector<std::pair<int64_t, int>> by;
    for (const int i : d_.visits) {
      by.clear();
      for (const int j : d_.visits) by.push_back({j == i ? -1 : d_.cost[0][i * n + j] + d_.cost[0][j * n + i], j});
      std::sort(by.begin(), by.end());
      if (by.size() > 200) by.resize(200);
      for (const auto& [x, j] : by) near_[i].push_back(j);
    }
    PrepareJoint();
  }

  // uses_[k]: the used routes except `skip`; returns the cost of the chains.
  int64_t Uses(int skip) {
    int64_t sum = 0;
    for (size_t k = 0; k < d_.chains.size(); ++k) {
      if (!d_.chains[k].Costs()) continue;
      uses_[k].clear();
      for (int v = 0; v < d_.nv; ++v) {
        if (v == skip || !work_[v].Used()) continue;
        uses_[k].push_back({v, &work_[v].ch[k].ends, work_[v].ch[k].transit});
      }
      sum += FastIlsRxChainCost(d_.chains[k], uses_[k]);
    }
    return sum;
  }
  int64_t Total() {
    int64_t sum = Uses(-1);
    for (const FastIlsRxRoute& r : work_) sum += r.arc;
    out_ = 0;
    for (const int i : d_.visits) {
      if (veh_[i] < 0) out_ += d_.penalty[i];
    }
    return sum + out_;
  }

  void Next() {
    for (int i = 0; i < d_.size; ++i) next_[i] = i;
    for (const FastIlsRxRoute& r : work_) {
      for (size_t i = 1; i < r.seq.size(); ++i) next_[r.seq[i - 1]] = r.seq[i];
    }
  }
  // Tightens the window of a rule; false if nothing is left.
  static bool Apply(const FastIlsRxRule& r, std::vector<FastIlsRxEval::Window>* win) {
    if (r.chain < 0) return false;
    FastIlsRxEval::Window& w = (*win)[r.chain];
    int64_t& lo = (r.second ? w.lo2 : w.lo)[r.node];
    int64_t& hi = (r.second ? w.hi2 : w.hi)[r.node];
    lo = std::max(lo, r.lo);
    hi = std::min(hi, r.hi);
    return lo <= hi;
  }
  // Windows in force for the routes of work_, and the routes they change.
  // full: every visit is decided, all user constraints are checked.
  bool Refresh(bool full) {
    if (!d_.Ruled()) return true;
    Next();
    std::vector<FastIlsRxEval::Window>& win = ev_.windows();
    std::vector<FastIlsRxEval::Window> old = win;
    for (size_t c = 0; c < win.size(); ++c) ev_.ResetWindow(c);
    bool ok = true;
    for (int i = 0; i < d_.size && !d_.rules.empty(); ++i) {
      if (next_[i] == i && !full && d_.penalty[i] < 0) continue;
      const int r = d_.rule_of[static_cast<size_t>(i) * d_.n + next_[i]];
      if (r < 0) continue;
      for (const FastIlsRxRule& rule : d_.rules[r]) ok &= Apply(rule, &win);
    }
    const auto value = [this](const FastIlsUcNode& x) -> int64_t {
      if (x.op == kUcNext) return next_[x.a];
      if (x.op == kUcUsed) return work_[x.a].Used();
      return x.op == kUcAct ? veh_[x.a] >= 0 : veh_[x.a];
    };
    for (size_t t = 0; full && ok && t < d_.tops.size(); ++t) {
      const FastIlsUcRange w = FastIlsRxTopWindow(d_.uc->nodes, d_.tops[t], value);
      if (w.lo > w.hi) {
        ok = false;
        break;
      }
      if (w.lo <= -kFastIlsRxInf && w.hi >= kFastIlsRxInf) continue;
      FastIlsRxAtoms atoms;
      FastIlsRxTopOk(d_.uc->nodes, d_.tops[t], &atoms);
      FastIlsRxRule rule;
      std::tie(rule.chain, rule.second) = d_.dim_chain[atoms.cum_dim];
      rule.node = atoms.cum;
      rule.lo = w.lo;
      rule.hi = w.hi;
      ok &= Apply(rule, &win);
    }
    // Even if !ok: every route follows the windows in force.
    for (int v = 0; v < d_.nv; ++v) {
      bool changed = !work_[v].ok;
      for (size_t c = 0; c < win.size() && !changed; ++c) {
        const bool two = d_.chains[c].y.dim >= 0;
        for (const int i : work_[v].seq) {
          changed |= win[c].lo[i] != old[c].lo[i] || win[c].hi[i] != old[c].hi[i];
          if (two) changed |= win[c].lo2[i] != old[c].lo2[i] || win[c].hi2[i] != old[c].hi2[i];
        }
      }
      if (!changed) continue;
      touched_[v] = 1;
      ok &= ev_.Fill(v, &work_[v]);
    }
    return ok;
  }

  void Commit() {  // work_ becomes the current and the best solution
    cur_ = work_;
    cur_veh_ = veh_;
    cur_win_ = ev_.windows();
    std::fill(touched_.begin(), touched_.end(), 0);
    cost_ = Total();
    Keep();
  }
  void Keep() {
    best_cost_ = cost_;
    best_out_ = out_;
    best_.assign(d_.nv, {});
    for (int v = 0; v < d_.nv; ++v) {
      best_[v].assign(cur_[v].seq.begin() + 1, cur_[v].seq.end() - 1);
    }
  }
  void LoadBest() {
    Init(std::vector<std::vector<int64_t>>(best_));
  }

  const FastIlsRx& d_;
  FastIlsRxEval ev_;
  std::mt19937 rnd_;
  std::vector<FastIlsRxRoute> work_, cur_;
  std::vector<char> touched_;       // routes of work_ that differ from cur_
  std::vector<int> veh_, cur_veh_;  // vehicle of each index, -1: left out
  std::vector<int> next_;
  std::vector<FastIlsRxEval::Window> cur_win_;
  std::vector<std::vector<FastIlsRxUse>> uses_;
  std::vector<int> kind_;                // first vehicle like v
  std::vector<std::vector<int>> near_;   // the visit itself first
  std::vector<int> open_;                // visits to insert
  FastIlsRxRoute trial_;
  int64_t cost_ = 0, best_cost_ = 0, out_ = 0, best_out_ = 0;
  int64_t iterations_ = 0;
  double temp_ = 1;
  int cycle_ = 0;
  int joint_share_ = 0;       // % of the iterations that exchange jointly
  double joint_weight_ = 1;   // cost of a unit of violation
  int64_t joint_unit_ = 1;    // violation without a measure (breaks, bans...)
  std::vector<int64_t> broken_;  // violation per route
  std::vector<std::vector<int64_t>> best_;
