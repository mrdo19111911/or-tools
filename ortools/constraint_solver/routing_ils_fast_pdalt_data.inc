// Fragment of routing_ils.cc (textual include, before routing_ils_fast_data.inc;
// no RoutingModel, also used by ort_cpp/bench): [dot20 pdalt] data of the
// pickup and delivery pairs with alternatives (field FastIlsData::pa).
// - A request r (RoutingModel::AddPickupAndDeliverySets with more than one
//   pickup or delivery index) is served by exactly one of its pickups and one
//   of its deliveries, on one route, the pickup first; or left out whole, at
//   cost penalty(pickup disjunction) + penalty(delivery disjunction) (each
//   side is a max cardinality 1 disjunction; one mandatory side makes the
//   request mandatory).
// - In the data every alternative is a pickup (pd_role 1) or a delivery
//   (pd_role 2) with the penalty of its side. The search keeps one chosen
//   (pickup, delivery) per request, linked by FastIlsData::sibling (mutable,
//   changed by the search, see routing_ils_fast_pdalt.inc); the other
//   alternatives are "dormant": never routed, never left-out visits.
namespace {

struct FastIlsPdAlt {
  // req[c]: request of local node c (-1: none; empty when there is none).
  std::vector<int> req;
  // Request r: pickups pmem[pfirst[r] .. pfirst[r + 1]), deliveries
  // dmem[dfirst[r] .. dfirst[r + 1]).
  std::vector<int> pfirst, pmem, dfirst, dmem;

  int Num() const {
    return pfirst.empty() ? 0 : static_cast<int>(pfirst.size()) - 1;
  }
  bool Any() const { return Num() > 0; }
  bool Is(int c) const { return !req.empty() && req[c] >= 0; }
  // Adds a request (local nodes), m = number of customers.
  void Add(const std::vector<int>& ps, const std::vector<int>& ds, int m) {
    if (pfirst.empty()) {
      pfirst = {0};
      dfirst = {0};
      req.assign(m + 1, -1);
    }
    const int r = Num();
    for (const int c : ps) {
      pmem.push_back(c);
      req[c] = r;
    }
    for (const int c : ds) {
      dmem.push_back(c);
      req[c] = r;
    }
    pfirst.push_back(pmem.size());
    dfirst.push_back(dmem.size());
  }
};

// Default choice of request r: the (pickup, delivery) with the cheapest arc
// pickup -> delivery under `dist` ((m + 1) x (m + 1), cost class 0).
inline void FastIlsPaNearest(const FastIlsPdAlt& x, int r, const int64_t* dist,
                             int m, int* p, int* q) {
  int64_t best = std::numeric_limits<int64_t>::max();
  *p = x.pmem[x.pfirst[r]];
  *q = x.dmem[x.dfirst[r]];
  for (int i = x.pfirst[r]; i < x.pfirst[r + 1]; ++i) {
    for (int j = x.dfirst[r]; j < x.dfirst[r + 1]; ++j) {
      const int a = x.pmem[i], b = x.dmem[j];
      const int64_t c = dist[static_cast<size_t>(a) * (m + 1) + b];
      if (c < best) {
        best = c;
        *p = a;
        *q = b;
      }
    }
  }
}

// Every alternative gets pd_role 1 / 2, the default choice as sibling and
// the penalty of its side (-1 for all if one side is mandatory); sets
// has_optional. Data = FastIlsData (FastIlsBuildPa, bench harness).
template <class Data>
void FastIlsPaFinish(Data* d) {
  const FastIlsPdAlt& x = d->pa;
  for (int r = 0; r < x.Num(); ++r) {
    bool mandatory = false;
    for (int k = x.pfirst[r]; k < x.pfirst[r + 1]; ++k) {
      mandatory |= d->penalty[x.pmem[k]] < 0;
    }
    for (int k = x.dfirst[r]; k < x.dfirst[r + 1]; ++k) {
      mandatory |= d->penalty[x.dmem[k]] < 0;
    }
    int p = 0, q = 0;
    FastIlsPaNearest(x, r, d->dist.data(), d->m, &p, &q);
    for (int k = x.pfirst[r]; k < x.pfirst[r + 1]; ++k) {
      const int c = x.pmem[k];
      d->pd_role[c] = 1;
      d->sibling[c] = q;
      if (mandatory) d->penalty[c] = -1;
    }
    for (int k = x.dfirst[r]; k < x.dfirst[r + 1]; ++k) {
      const int c = x.dmem[k];
      d->pd_role[c] = 2;
      d->sibling[c] = p;
      if (mandatory) d->penalty[c] = -1;
    }
    d->has_optional |= !mandatory;
  }
}

}  // namespace
