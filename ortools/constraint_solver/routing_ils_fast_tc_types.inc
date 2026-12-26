// Fragment of routing_ils.cc (textual include): [d27d] two-echelon VRP with
// transfers at hubs (2E-VRP): data shared by the parts of the recognition of
// such a model (routing_ils_fast_tc_*.inc). The search itself (TcSolve,
// tc_data.h) knows nothing about RoutingModel.
//
// Recognized: per order a delivery D, a direct pickup P and, for each hub it may
// use, a drop U and a take L, plus one pickup Q for the hub leg:
//   pairs {P, L...} -> {D} and {Q} -> {U...}, U active <=> L active,
//   exactly one pickup if D is served, both ends of a leg on one vehicle.
// Without P, or with a P that nothing may serve: only by way of a hub.
// Every constraint, dimension and cost of the model must be claimed by exactly
// one part, else the model is refused with the reason (FastIlsTc::why).
namespace {

using namespace ils_tc;  // NOLINT: tc_data.h, tc_solve.h, only names in Tc

enum FastIlsTcKind : char { kTcP, kTcQ, kTcU, kTcL, kTcD };

struct FastIlsTcOrder {
  int64_t p = -1, q = -1, d = -1;  // model indices
  std::vector<int64_t> u, l;       // same hub at the same position
  int64_t gone = -1;    // a direct pickup that cannot be served; p is then -1
  bool direct = true;   // false: only by way of a hub
  bool forced = false;  // q must be served
  bool dead = false;    // nothing may serve it: p, q, u, l and d are idle
  std::vector<char> shut;  // by hub: nothing may serve u or l, both are idle
  // Hubs it may use.
  size_t hubs() const { return u.size() - absl::c_count(shut, 1); }
  int64_t load() const { return p >= 0 ? p : q; }
};

struct FastIlsTcRole {  // of a model index
  int order = -1;
  FastIlsTcKind kind = kTcP;
  int hub = -1;  // position in FastIlsTcOrder::u
};

// A user constraint on interval variables, or the link of an interval to the
// variables it was made of.
struct FastIlsTcCt {
  std::string type, text;
  bool ok = true;
  IntervalVar *iv = nullptr, *left = nullptr, *right = nullptr;
  IntExpr *start = nullptr, *performed = nullptr;
  std::vector<IntervalVar*> ivs;
  std::vector<int64_t> demands;
  int64_t cap = -1;
  int relation = -1;
  bool disjunctive = false;
  // Has intervals of no length and others: those may not be within the others.
  bool points = false;
  // Of stays at a hub: the solver refuses those of no length, but for a stock
  // that all orders fit in.
  bool stays = false;
};

struct FastIlsTcPlan {  // values of the variables of the model
  std::vector<std::vector<int64_t>> routes;  // by vehicle, without start / end
  std::vector<int64_t> next;                 // by index
  std::vector<int64_t> vehicle;              // by index, -1: left out
  std::vector<std::vector<int64_t>> cumul;   // [dimension][index]
  std::vector<int64_t> brk;                  // by vehicle, begin of its break
};

struct FastIlsTcCut {  // NotMemberCt on a cumul
  int dim = -1;
  int64_t i = -1;
  std::vector<FastIlsUcRange> out;
};

class FastIlsTcSource;  // routing_ils_fast_tc_source.inc

struct FastIlsTcSync {  // a rule on the times at one hub
  int64_t u = -1;
  int64_t lo = 0, hi = 0;  // cumul(take) - cumul(drop) in [lo, hi]
};

// Times beyond are cut: the search wants less than 2^40.
constexpr int64_t kFastIlsTcFar = int64_t{1} << 39;

// With the constraints named by FastIlsTcCollector::Text written out.
std::string FastIlsTcText(std::string text) {
  for (size_t at; (at = text.find('\x01')) != std::string::npos;) {
    const uintptr_t ct = std::strtoull(text.substr(at + 1, 16).c_str(), nullptr, 16);
    text.replace(at, 17, reinterpret_cast<const Constraint*>(ct)->DebugString().substr(0, 120));
  }
  return text;
}

struct FastIlsTc {
  // Works of no length may not be within the others at a dock (FastIlsTcCt).
  bool points = false;
  explicit FastIlsTc(const RoutingModel& m) : model(m) {}
  bool Fail(const std::string& what) {
    if (why.empty()) why = FastIlsTcText(what);
    return false;
  }
  // CancelSearch() was called. Not looked at while the reading has taken hardly
  // any time: small models are read and get a first solution all the same.
  bool Stopped() const {
    return interrupted != nullptr && *interrupted && absl::Now() > begin + absl::Milliseconds(20);
  }
  bool Late() {
    stopped = stopped || Stopped();
    return late |= stopped || absl::Now() > deadline;
  }

  const RoutingModel& model;
  absl::Time deadline = absl::InfiniteFuture();
  const absl::Time begin = absl::Now();
  const std::atomic<bool>* interrupted = nullptr;  // set once checkable
  std::string why;  // not empty: refused
  bool late = false;        // no time left to read, or stopped
  bool stopped = false;     // by CancelSearch()
  bool checkable = false;   // enough was read for FastIlsTcAudit
  bool all_arcs = false;    // every arc was compared with its locations
  bool unsure = false;      // the search does not know some limit, seldom reached

  std::vector<FastIlsTcOrder> orders;
  std::vector<FastIlsTcRole> role;  // by model index, starts: order -1
  std::vector<int64_t> visits;      // all indices with a role, but the idle ones
  std::vector<char> idle;           // by index: a visit that nothing may serve

  // The user constraints without intervals as the solver lists them, for the
  // final check; the same parsed (tops); those with intervals.
  FastIlsUcRaw raw;
  std::shared_ptr<FastIlsTcSource> source;
  std::vector<FastIlsTcCut> cuts;
  FastIlsUcModel uc;
  std::vector<FastIlsTcCt> cts;
  std::unordered_map<const IntervalVar*, int64_t> stay;  // performed == Active
  std::unordered_map<const IntervalVar*, int64_t> work;  // -1: not a work
  std::unordered_map<const IntervalVar*, int> breaks;    // vehicle
  // Works that begin and end a stay.
  std::unordered_map<const IntervalVar*, std::array<IntervalVar*, 2>> stay_ends;
  std::unordered_set<const IntervalVar*> loose;  // in no constraint, any value
  std::vector<std::vector<int>> node_tops;   // by index: on its cumul, vehicle
  std::vector<std::vector<int>> order_tops;  // on vehicle / active of one order

  const RoutingDimension* time = nullptr;
  int time_dim = -1;
  int position_dim = -1;  // counts the visits of a route
  std::vector<const RoutingDimension*> loads;
  int64_t last = 0;       // latest route end
  int64_t first = 0;      // earliest route start
  int64_t cumul_max = 0;  // of the time dimension, not after `last`

  // By index: values of the time cumul, and the one kept if left out.
  std::vector<std::vector<FastIlsUcRange>> open;
  std::vector<int64_t> rest;
  std::vector<std::array<int64_t, 3>> empty;  // by vehicle: start, end, break if unused

  // Vehicles with the same arcs, windows and allowed visits.
  std::vector<int> type_of, type_rep;
  std::vector<int> cost_rep, time_rep;  // one vehicle per class of arcs
  // [type][index]: ranges of the time cumul, empty if not allowed.
  std::vector<std::vector<std::vector<FastIlsUcRange>>> win;

  // The work is part of the arcs into a visit: its cumul is the end of the work,
  // that is the time of the search + shift. 0: the cumul is the begin.
  std::vector<int64_t> shift;     // by index
  bool arrive = false;            // some shift is not 0

  // Longest wait after a visit (SlackVar), by index; kTcNoLimit: none.
  std::vector<int64_t> slack;

  std::vector<int64_t> var;       // work time by index
  std::vector<char> var_known;    // told by the arcs, else free to choose
  // The interval of the visit is not its work on the route.
  std::vector<char> odd;
  std::vector<int> loc;           // by index, -1: idle
  int nowhere = -1;  // two locations without windows, for the dead orders
  std::vector<std::vector<int64_t>> at;  // indices by location

  TcData d;
};

// Arc cost without the fixed cost and the span cost of the time dimension.
int64_t FastIlsTcCost(const FastIlsTc& m, int v, int64_t i, int64_t j) {
  int64_t c = m.model.GetArcCostForVehicle(i, j, v);
  if (m.model.IsStart(i)) c = CapSub(c, m.model.GetFixedCostOfVehicle(v));
  const int64_t per = m.time->GetSpanCostCoefficientForVehicle(v);
  if (per != 0) c = CapSub(c, CapProd(per, m.time->transit_evaluator(v)(i, j)));
  return c;
}
// Transit as in the model, and between the times of the search.
int64_t FastIlsTcWay(const FastIlsTc& m, int v, int64_t i, int64_t j) {
  return m.time->transit_evaluator(v)(i, j);
}
int64_t FastIlsTcTime(const FastIlsTc& m, int v, int64_t i, int64_t j) {
  return CapAdd(FastIlsTcWay(m, v, i, j), m.shift[i] - m.shift[j]);
}

std::string FastIlsTcName(const FastIlsTc& m, int64_t i) {
  static const char* const kNames[] = {"direct pickup", "pickup for a hub",
                                       "drop at a hub", "take at a hub",
                                       "delivery"};
  const FastIlsTcRole& r = m.role[i];
  return absl::StrCat(kNames[r.kind], " of order ", r.order);
}

}  // namespace
