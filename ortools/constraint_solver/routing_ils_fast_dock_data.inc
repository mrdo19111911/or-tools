// Fragment of routing_ils.cc (textual include): [d23e] dock limit, data part
// (no RoutingModel: also compiled alone by par/d23e/test with mock routes).
//
// Model (official vrp_resources / cvrptw_with_resources pattern, recognized
// by routing_ils_fast_dock_model.inc): vehicle v may load at the depot during
// [s_v + off_s, + dur_s) and unload during [e_v + off_e, + dur_e), s_v / e_v
// the time cumuls of its start / end; at most `cap` of these intervals
// overlap (one Cumulative, usage 1). Every vehicle counts, used or not.
//
// Route domain. With unlimited waiting and one window per visit the schedule
// of a route is a chain STN; its feasible (s, e) pairs are exactly
//   s in [s_lo, s_hi],  max(ee0, s + t) <= e <= min(le, s + dmax)
// (forward from s: arrival = max(ee0, s + t), t the total transit; s_hi the
// latest departure meeting every close and the return; s_lo / dmax from the
// span upper bound). FastIlsDockDomOf computes it in O(route).
//
// Dock schedule: list scheduling on `cap` machines (usage 1), earliest
// deadline first among the released jobs, non-delay. A vehicle's unloading
// job is released once its loading is placed (its window depends on s).
// The search only uses a schedule it found (a certificate), never a guess:
// a failure only rejects a move (sufficient condition, NP-hard in general).
namespace {

constexpr int64_t kFastIlsDockNeg = std::numeric_limits<int64_t>::min() / 4;
constexpr int64_t kFastIlsDockInf = std::numeric_limits<int64_t>::max() / 4;

struct FastIlsDock {
  bool on = false;
  int64_t cap = 0;
  // Per vehicle: loading at start (has_s: start = s + off_s, dur_s), unloading
  // at the end (has_e: start = e + off_e, dur_e); emin = end cumul min.
  std::vector<char> has_s, has_e;
  std::vector<int64_t> off_s, dur_s, off_e, dur_e, emin;
};

struct FastIlsDockDom {
  int64_t s_lo = 0, s_hi = -1, t = 0, ee0 = 0, le = 0, dmax = 0;
};

// Route view R: R.k() visits; R.arc(i) transit from position i to i + 1
// (0 = start, k + 1 = end); R.open(i) / R.close(i) window of visit i (1..k).
// es / smax: start cumul range; emin / le: end cumul range; dmax: span upper
// bound (>= kFastIlsDockInf: none). False if the route is infeasible.
template <typename R>
bool FastIlsDockDomOf(const R& r, int64_t es, int64_t smax, int64_t emin,
                      int64_t le, int64_t dmax, FastIlsDockDom* out) {
  const int k = r.k();
  int64_t t = 0, x = kFastIlsDockNeg, l0 = kFastIlsDockInf;
  for (int i = 1; i <= k; ++i) {
    const int64_t a = r.arc(i - 1);
    t += a;
    x = std::max(r.open(i), x + a);
    if (x > r.close(i)) return false;
    l0 = std::min(l0, r.close(i) - t);  // s + prefix(i) <= close(i)
  }
  const int64_t last = r.arc(k);
  t += last;
  const int64_t ee0 = std::max(emin, x + last);
  if (ee0 > le) return false;
  const int64_t dm = std::min(dmax, std::max(t, le - es));  // no overflow
  if (t > dm) return false;
  out->t = t;
  out->ee0 = ee0;
  out->le = le;
  out->dmax = dm;
  out->s_lo = std::max(es, ee0 - dm);
  out->s_hi = std::min(std::min(smax, l0), le - t);
  return out->s_lo <= out->s_hi;
}

// EDF list scheduler; buffers kept between calls (no allocation once sized).
struct FastIlsDockSched {
  using Item = std::pair<int64_t, int>;  // (key, job), min-heaps
  std::vector<Item> pend, ready;
  std::vector<int64_t> mach, rel, lst, start;  // per job: 2v load, 2v+1 unload
  int fail = -1;  // job that missed its latest start (last failed Run)

  void Size(int nv) {
    pend.reserve(2 * nv);
    ready.reserve(2 * nv);
    mach.reserve(2 * nv);
    rel.assign(2 * nv, 0);
    lst.assign(2 * nv, 0);
    start.assign(2 * nv, 0);
  }
  static void Push(std::vector<Item>* h, int64_t key, int job) {
    h->push_back({key, job});
    std::push_heap(h->begin(), h->end(), std::greater<Item>());
  }
  static Item Pop(std::vector<Item>* h) {
    std::pop_heap(h->begin(), h->end(), std::greater<Item>());
    const Item it = h->back();
    h->pop_back();
    return it;
  }
  void Release(int job, int64_t r, int64_t l) {
    rel[job] = r;
    lst[job] = l;
    Push(&pend, r, job);
  }
  // Unloading window of v once s is known (s = kFastIlsDockNeg: s free).
  void ReleaseEnd(const FastIlsDock& dk, const FastIlsDockDom& m, int v,
                  int64_t s) {
    const int64_t lo = s == kFastIlsDockNeg ? m.s_lo : s;
    const int64_t hi = s == kFastIlsDockNeg ? m.s_hi : s;
    Release(2 * v + 1, std::max(m.ee0, lo + m.t) + dk.off_e[v],
            std::min(m.le, hi + m.dmax) + dk.off_e[v]);
  }
  // Schedules the dock jobs of the nv vehicles of domains dom[]; start[job]
  // is then the interval start of each job. False if no schedule was found.
  bool Run(const FastIlsDock& dk, const FastIlsDockDom* dom, int nv) {
    pend.clear();
    ready.clear();
    mach.clear();
    int total = 0;
    for (int v = 0; v < nv; ++v) {
      total += dk.has_s[v] + dk.has_e[v];
      if (dk.has_s[v]) {
        Release(2 * v, dom[v].s_lo + dk.off_s[v], dom[v].s_hi + dk.off_s[v]);
      } else if (dk.has_e[v]) {
        ReleaseEnd(dk, dom[v], v, kFastIlsDockNeg);
      }
    }
    const int nm = static_cast<int>(std::min<int64_t>(dk.cap, total));
    for (int i = 0; i < nm; ++i) mach.push_back(kFastIlsDockNeg);  // heap
    int64_t t = kFastIlsDockNeg;  // non-delay: time never goes back
    for (int done = 0; done < total; ++done) {
      t = std::max(t, mach.front());
      if (ready.empty()) t = std::max(t, pend.front().first);
      while (!pend.empty() && pend.front().first <= t) {
        const Item it = Pop(&pend);
        Push(&ready, lst[it.second], it.second);
      }
      const int j = Pop(&ready).second;
      if (t > lst[j]) {
        fail = j;
        return false;
      }
      start[j] = t;
      std::pop_heap(mach.begin(), mach.end(), std::greater<int64_t>());
      const int v = j >> 1;
      mach.back() = t + ((j & 1) ? dk.dur_e[v] : dk.dur_s[v]);
      std::push_heap(mach.begin(), mach.end(), std::greater<int64_t>());
      if (!(j & 1) && dk.has_e[v]) ReleaseEnd(dk, dom[v], v, t - dk.off_s[v]);
    }
    return true;
  }
};

}  // namespace
