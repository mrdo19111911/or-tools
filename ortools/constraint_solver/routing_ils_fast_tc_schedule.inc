// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: times for the
// routes of a solution given by the user with the order of the visits only.
namespace {

// Raises the times until every rule between two actions holds, windows and docks
// included. Simple on purpose: TcVerify and the final check have the last word.
class FastIlsTcSchedule {
 public:
  // points: works of no length take a dock too, for one second.
  FastIlsTcSchedule(const TcData& d, TcSolution* s, bool points)
      : d_(d), s_(*s), least_(points ? 1 : 0) {}

  bool Run() {
    std::vector<TcAct*> drop(d_.orders.size(), nullptr), take(d_.orders.size(), nullptr);
    std::map<int, std::vector<TcAct*>> docks;
    size_t count = 0;
    for (TcRoute& r : s_.routes) {
      r.has_break = d_.vehicles[r.vehicle].has_break;
      for (TcAct& a : r.acts) {
        a.t = 0;
        ++count;
        if (a.kind == kTcDrop) drop[a.order] = &a;
        if (a.kind == kTcTake) take[a.order] = &a;
        if (d_.docks[a.loc] > 0 && std::max(Var(a), least_) > 0) docks[a.loc].push_back(&a);
      }
    }
    for (size_t turn = 0; turn < 2 * count + 20; ++turn) {
      change_ = false;
      for (TcRoute& r : s_.routes) {
        if (!Route(&r)) return false;
      }
      for (size_t o = 0; o < drop.size(); ++o) {
        if ((drop[o] == nullptr) != (take[o] == nullptr)) return false;
        if (drop[o] == nullptr) continue;
        const TcOrderHub* const h = Hub(*drop[o]);
        if (h == nullptr) return false;
        const bool storage = d_.hubs[h->hub].storage;
        Raise(take[o], drop[o]->t + (storage ? h->var_drop + h->buffer : 0));
        if (!storage) Raise(drop[o], take[o]->t);
      }
      if (change_) continue;
      for (auto& [loc, all] : docks) Doors(d_.docks[loc], &all);
      if (!change_) return true;
    }
    return false;
  }

  // Orders that no longer fit are left out.
  bool Repair() {
    for (int turn = 0; turn < 50; ++turn) {
      bad_ = -1;
      if (Run()) return true;
      if (bad_ < 0 || d_.orders[bad_].mandatory) return false;
      Remove(bad_);
    }
    return false;
  }

  // Orders served by some of their visits only are left out.
  void Whole() {
    std::vector<int> seen(d_.orders.size(), 0);  // digits: load, drop, take, deliver
    for (const TcRoute& r : s_.routes) {
      for (const TcAct& a : r.acts) {
        seen[a.order] += a.kind == kTcLoad ? 1000 : a.kind == kTcDrop ? 100 : a.kind == kTcTake ? 10 : 1;
      }
    }
    for (size_t o = 0; o < seen.size(); ++o) {
      if (seen[o] != 0 && seen[o] != 1001 && seen[o] != 1111) Remove(static_cast<int>(o));
    }
  }

 private:
  void Remove(int order) {
    for (TcRoute& r : s_.routes) {
      std::erase_if(r.acts, [order](const TcAct& a) { return a.order == order; });
    }
    std::erase_if(s_.routes, [](const TcRoute& r) { return r.acts.empty(); });
    if (!absl::c_linear_search(s_.dropped, order)) s_.dropped.push_back(order);
  }

  void Raise(TcAct* a, int64_t t) {
    if (t > a->t) {
      a->t = t;
      change_ = true;
    }
  }
  const TcOrderHub* Hub(const TcAct& a) const {
    for (const TcOrderHub& h : d_.orders[a.order].hubs) {
      if (d_.hubs[h.hub].loc == a.loc) return &h;
    }
    return nullptr;
  }
  int64_t Var(const TcAct& a) const {
    const TcOrder& o = d_.orders[a.order];
    if (a.kind == kTcLoad) return o.var_load;
    if (a.kind == kTcDeliver) return o.var_deliver;
    const TcOrderHub* const h = Hub(a);
    return h == nullptr ? 0 : a.kind == kTcDrop ? h->var_drop : h->var_take;
  }
  int64_t Slack(const TcAct& a) const {
    const TcOrder& o = d_.orders[a.order];
    if (a.kind == kTcLoad) return o.slack_load;
    if (a.kind == kTcDeliver) return o.slack_deliver;
    const TcOrderHub* const h = Hub(a);
    return h == nullptr ? 0 : a.kind == kTcDrop ? h->slack_drop : h->slack_take;
  }

  // First begin of a work of `var` at loc from t on, -1: none.
  int64_t Open(const TcVehicle& v, int loc, int64_t var, int64_t t) const {
    const int k = v.type * d_.num_locs + loc;
    for (int w = d_.win_begin[k]; w < d_.win_begin[k + 1]; ++w) {
      const int64_t at = std::max(t, d_.win[w].lo);
      if (at + var <= d_.win[w].hi) return at;
    }
    return -1;
  }

  bool Route(TcRoute* r) {
    const TcVehicle& v = d_.vehicles[r->vehicle];
    const std::vector<int64_t>& mat = d_.mats[d_.types[v.type].time_mat];
    int64_t ready = v.shift_lo;
    bool rest = r->has_break;
    r->brk_pos = -1;
    const auto pause = [&](size_t k) {  // the break now
      r->brk = std::max(ready, v.brk_lo);
      r->brk_pos = static_cast<int>(k);
      ready = r->brk + v.brk_dur;
      rest = false;
      return r->brk <= v.brk_hi;
    };
    for (size_t k = 0; k < r->acts.size(); ++k) {
      TcAct& a = r->acts[k];
      bad_ = a.order;
      const int64_t var = Var(a);
      const int64_t way = k == 0 ? d_.rows[v.first_time][a.loc]
                                 : mat[static_cast<size_t>(r->acts[k - 1].loc) * d_.num_locs + a.loc];
      int64_t t = Open(v, a.loc, var, std::max(a.t, ready + way));
      if (rest && (t < 0 || t + var > v.brk_hi || t >= v.brk_lo + v.brk_dur + way)) {
        if (!pause(k)) return false;
        t = Open(v, a.loc, var, std::max(a.t, ready + way));
      }
      if (t < 0) return false;
      Raise(&a, t);
      if (k > 0) {
        TcAct& b = r->acts[k - 1];
        const int64_t wait = Slack(b);
        if (wait < kTcNoLimit) Raise(&b, a.t - way - wait - Var(b));
      } else {
        const bool before = r->brk_pos == 0;
        r->leave = a.t - way;
        if (before && r->brk + v.brk_dur > r->leave) r->leave = std::min(r->brk, r->leave - v.brk_dur);
        r->leave = std::max(r->leave, v.shift_lo);
      }
      ready = a.t + var;
    }
    const TcAct& z = r->acts.back();
    const int64_t home = d_.rows[v.last_time][z.loc];
    if (rest) {
      if (ready + home > v.brk_hi) {
        if (!pause(r->acts.size())) return false;
      } else {
        r->brk = std::max(ready + home, v.brk_lo);
        r->brk_pos = static_cast<int>(r->acts.size());
      }
    }
    r->arrive = ready + home;
    if (Slack(z) < kTcNoLimit) Raise(&r->acts.back(), r->arrive - home - Slack(z) - Var(z));
    return r->arrive <= v.shift_hi + v.ot_max;
  }

  // Works in the order of their begins, each at the first free door.
  void Doors(int doors, std::vector<TcAct*>* all) {
    std::stable_sort(all->begin(), all->end(),
                     [](const TcAct* a, const TcAct* b) { return a->t < b->t; });
    std::multiset<int64_t> free;
    for (int k = 0; k < std::min<int>(doors, all->size()); ++k) free.insert(0);
    for (TcAct* const a : *all) {
      Raise(a, *free.begin());
      free.erase(free.begin());
      free.insert(a->t + std::max(Var(*a), least_));
    }
  }

  const TcData& d_;
  TcSolution& s_;
  const int64_t least_;
  bool change_ = false;
  int bad_ = -1;  // order at which the last route failed
};

}  // namespace
