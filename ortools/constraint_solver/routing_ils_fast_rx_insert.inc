// Fragment of class FastIlsRxSearch (routing_ils_fast_rx_search.inc): [d25g]
// insertions.
 private:
  struct Spot {
    int v = -1, i = -1;
    int64_t score = kFastIlsRxNone;  // arcs added + cost of the chains
  };
  bool Banned(int a, int b) const {
    return !d_.ban.empty() && d_.ban[static_cast<size_t>(a) * d_.n + b];
  }
  // The rules of the arc change some window.
  bool RuleActs(int a, int b) {
    if (d_.rules.empty()) return false;
    const int r = d_.rule_of[static_cast<size_t>(a) * d_.n + b];
    if (r < 0) return false;
    for (const FastIlsRxRule& x : d_.rules[r]) {
      const FastIlsRxEval::Window& w = ev_.windows()[x.chain];
      if (x.lo > (x.second ? w.lo2 : w.lo)[x.node] || x.hi < (x.second ? w.hi2 : w.hi)[x.node]) {
        return true;
      }
    }
    return false;
  }
  // Cost of the chains with work_[v] replaced by r (uses_: without v).
  int64_t WithRoute(int v, const FastIlsRxRoute& r) {
    int64_t sum = 0;
    for (size_t k = 0; k < d_.chains.size(); ++k) {
      if (!d_.chains[k].Costs()) continue;
      uses_[k].push_back({v, &r.ch[k].ends, r.ch[k].transit});
      sum += FastIlsRxChainCost(d_.chains[k], uses_[k]);
      uses_[k].pop_back();
    }
    return sum;
  }
  // Insertion whose arcs put new windows: all routes they reach are evaluated.
  int64_t RuledScore(int v, int i, int c) {
    const std::vector<int>& q = work_[v].seq;
    std::vector<FastIlsRxEval::Window> keep = ev_.windows();
    std::vector<std::pair<int, FastIlsRxRoute>> changed(1);
    std::vector<int> others;
    bool ok = true;
    for (const auto& [a, b] : {std::pair{q[i - 1], c}, std::pair{c, q[i]}}) {
      const int r = d_.rule_of[static_cast<size_t>(a) * d_.n + b];
      if (r < 0) continue;
      for (const FastIlsRxRule& x : d_.rules[r]) {
        ok &= Apply(x, &ev_.windows());
        const int w = x.node < d_.size ? veh_[x.node] : -1;
        if (w >= 0 && w != v) others.push_back(w);
      }
    }
    std::sort(others.begin(), others.end());
    others.erase(std::unique(others.begin(), others.end()), others.end());
    changed[0].first = v;
    changed[0].second.seq = q;
    changed[0].second.seq.insert(changed[0].second.seq.begin() + i, c);
    for (const int w : others) changed.push_back({w, {work_[w].seq}});
    for (auto& [w, r] : changed) ok = ok && ev_.Fill(w, &r);
    ev_.windows() = std::move(keep);
    if (!ok) return kFastIlsRxNone;
    int64_t sum = changed[0].second.arc - work_[v].arc;
    for (auto& [w, r] : changed) std::swap(r, work_[w]);
    sum += Uses(-1);
    for (auto& [w, r] : changed) std::swap(r, work_[w]);
    Uses(v);  // as the caller left it
    return sum;
  }

  // Best insertion of c in route v (uses_: Uses(v), rest: its value).
  void Scan(int c, int v, int64_t rest, bool blink, Spot* best) {
    const FastIlsRxRoute& r = work_[v];
    const std::vector<int>& q = r.seq;
    const bool used = r.Used();
    for (int i = 1; i < static_cast<int>(q.size()); ++i) {
      const int a = q[i - 1], b = q[i];
      if (Banned(a, c) || Banned(c, b)) continue;
      const int64_t arcs = d_.Cost(v, a, c) + d_.Cost(v, c, b) -
                           (used ? d_.Cost(v, a, b) : -d_.fixed[v]);
      if (arcs + rest >= best->score) continue;
      if (blink && Below(100) == 0) continue;
      int64_t score = arcs;
      if (RuleActs(a, c) || RuleActs(c, b)) {
        score = RuledScore(v, i, c);
      } else {
        if (!ev_.Gap(r, v, i, c)) continue;
        for (int k = 0; k < static_cast<int>(d_.chains.size()) && score < kFastIlsRxNone; ++k) {
          const FastIlsRxChain& x = d_.chains[k];
          if (x.Plain()) continue;
          if (!ev_.Tail(r, v, i, c, k, &ends_)) {
            score = kFastIlsRxNone;
          } else if (x.Costs()) {
            const int64_t t = r.ch[k].transit + x.t.Transit(d_.n, v, a, c) +
                              x.t.Transit(d_.n, v, c, b) - x.t.Transit(d_.n, v, a, b);
            uses_[k].push_back({v, &ends_, t});
            score += FastIlsRxChainCost(x, uses_[k]);
            uses_[k].pop_back();
          }
        }
      }
      if (score < best->score) *best = {v, i, score};
    }
  }
  bool MayUse(int v, int c) {
    if (!d_.allowed[static_cast<size_t>(v) * d_.n + c]) return false;
    if (work_[v].Used()) return true;
    int active = 0;
    for (int w = 0; w < d_.nv; ++w) {
      if (work_[w].Used()) ++active;
      if (w < v && !work_[w].Used() && kind_[w] == kind_[v]) return false;  // same
    }
    return active < d_.max_active;
  }
  Spot Best(int c, bool blink) {
    Spot best;
    for (int v = 0; v < d_.nv; ++v) {
      if (!MayUse(v, c)) continue;
      const int64_t rest = Uses(v);
      Scan(c, v, rest, blink, &best);
    }
    return best;
  }
  bool Put(int c, const Spot& s) {
    std::vector<int>& q = work_[s.v].seq;
    q.insert(q.begin() + s.i, c);
    veh_[c] = s.v;
    touched_[s.v] = 1;
    const bool ok = ev_.Fill(s.v, &work_[s.v]);
    return d_.Ruled() ? Refresh(false) : ok;
  }
  void Take(int c) {
    const int v = veh_[c];
    std::vector<int>& q = work_[v].seq;
    q.erase(std::find(q.begin(), q.end(), c));
    veh_[c] = -1;
    touched_[v] = 1;
  }

  // c fits nowhere: first an optional visit left out (a refuel station...),
  // then c on the same route.
  bool WithHelper(int c) {
    Spot best, helper;
    int who = -1;
    std::vector<int> free;
    for (const int h : d_.visits) {
      if (h != c && veh_[h] < 0 && d_.penalty[h] >= 0) free.push_back(h);
    }
    for (int k = static_cast<int>(free.size()) - 1; k > 0; --k) std::swap(free[k], free[Below(k + 1)]);
    if (free.size() > 24) free.resize(24);
    for (const int h : free) {
      for (int v = 0; v < d_.nv; ++v) {
        if (!MayUse(v, h) || !d_.allowed[static_cast<size_t>(v) * d_.n + c]) continue;
        Spot at;
        Scan(h, v, Uses(v), true, &at);
        if (at.v < 0) continue;
        const FastIlsRxRoute keep = work_[v];
        const std::vector<char> was = touched_;
        if (Put(h, at)) {
          Spot s;
          Scan(c, v, Uses(v), true, &s);
          s.score += s.v < 0 ? 0 : work_[v].arc - keep.arc - d_.penalty[h];
          if (s.v >= 0 && s.score < best.score) best = s, helper = at, who = h;
        }
        veh_[h] = -1;
        work_[v] = keep;
        if (d_.Ruled()) Refresh(false); else touched_ = was;
      }
    }
    return who >= 0 && Put(who, helper) && Put(c, best);
  }
  std::vector<FastIlsRxEnd> ends_;
