// Fragment of routing_ils.cc (textual include): fast-path arc classes, arc
// functions, penalties.
namespace {

// [patch md] Per-vehicle arc data f(v, from_index, to_index) (arc costs or
// dimension transits). Vehicles with the same key (cost class, transit class)
// share f between customers; their start/end arcs may differ (own depots).
using FastIlsArcFn = std::function<int64_t(int, int64_t, int64_t)>;

// Largest number of arc matrices of one kind (cost, length, time) and largest
// total size of the matrices (with their transposes) of the fast path.
constexpr int kFastIlsMaxArcClasses = 128;
constexpr int kFastIlsMdimMaxGroups = 1024;  // [d23c] vehicle groups (c)
constexpr int64_t kFastIlsMaxMatrixBytes = int64_t{1} << 30;

// Groups of vehicles with the same key and the same start/end arcs (hence
// the same (m+1)x(m+1) matrix): group[v], first vehicle rep[g] and key[g] of
// each group. `customers` are the non-start indices. Returns false if there
// are more than max_groups groups.
bool FastIlsGroupVehicles(const RoutingModel& model,
                          const std::vector<int64_t>& customers,
                          const std::function<int(int)>& key,
                          const FastIlsArcFn& f, bool with_start_end,
                          std::vector<int>* group, std::vector<int>* rep,
                          std::vector<int>* keys) {
  const int num_vehicles = model.vehicles();
  group->assign(num_vehicles, -1);
  rep->clear();
  keys->clear();
  std::vector<std::vector<int64_t>> sigs;
  std::vector<int64_t> sig;
  for (int v = 0; v < num_vehicles; ++v) {
    const int64_t start = model.Start(v);
    const int64_t end = model.End(v);
    sig.clear();
    for (const int64_t i : customers) {
      sig.push_back(f(v, start, i));
      sig.push_back(f(v, i, end));
    }
    if (with_start_end) sig.push_back(f(v, start, end));
    const int k = key(v);
    for (int g = 0; g < static_cast<int>(sigs.size()); ++g) {
      if ((*keys)[g] == k && sigs[g] == sig) {
        (*group)[v] = g;
        break;
      }
    }
    if ((*group)[v] >= 0) continue;
    if (static_cast<int>(sigs.size()) >= kFastIlsMdimMaxGroups) return false;  // [d23c]
    (*group)[v] = sigs.size();
    sigs.push_back(sig);
    rep->push_back(v);
    keys->push_back(k);
  }
  return true;
}

// Builds the (m+1)x(m+1) matrix of each group of FastIlsGroupVehicles (local
// node 0: start in row 0, end in column 0; [0] is f(start, end) if
// with_start_end, else 0), merges identical matrices and appends them to
// *out; (*cls)[v] is the matrix of v. Returns the number of matrices.
// [d25m] Time by which the matrices must be read (set by BuildFastIlsData);
// after it the rows are left 0 and fastils_read_late is set.
thread_local absl::Time fastils_read_deadline = absl::InfiniteFuture();
thread_local bool fastils_read_late = false;

// Whether the rest of a matrix cannot be read in time, after `rows` of `n` rows:
// told from the first ones, so that the time is not lost.
bool FastIlsReadTooSlow(absl::Time start, int rows, int n) {
  const absl::Time now = absl::Now();
  if (now > fastils_read_deadline) return true;
  return rows > 0 && now - start > absl::Milliseconds(10) &&
         (now - start) / rows * (n - rows) > 1.1 * (fastils_read_deadline - now);
}

int FastIlsBuildMatrices(const RoutingModel& model,
                         const std::vector<int64_t>& local_to_index,
                         const std::vector<int>& group,
                         const std::vector<int>& rep,
                         const std::vector<int>& keys, const FastIlsArcFn& f,
                         bool with_start_end, std::vector<int64_t>* out,
                         std::vector<int>* cls) {
  const int n = local_to_index.size();
  const size_t nn = static_cast<size_t>(n) * n;
  const int num_groups = rep.size();
  std::vector<int> group_matrix(num_groups, -1);
  std::vector<int64_t> mat(nn);
  out->clear();
  int num_matrices = 0;
  for (int g = 0; g < num_groups; ++g) {
    const int v = rep[g];
    const int64_t start = model.Start(v);
    const int64_t end = model.End(v);
    // Arcs between customers: copied from a group with the same key.
    int same_key = -1;
    for (int h = 0; h < g && same_key < 0; ++h) {
      if (keys[h] == keys[g]) same_key = group_matrix[h];
    }
    if (same_key >= 0) {
      std::copy_n(out->data() + nn * same_key, nn, mat.data());
    } else {
      const absl::Time read_start = absl::Now();
      for (int a = 1; a < n; ++a) {
        const int64_t ia = local_to_index[a];
        fastils_read_late |= FastIlsReadTooSlow(read_start, a - 1, n);  // [d25m]
        if (fastils_read_late) break;
        for (int b = 1; b < n; ++b) {
          mat[static_cast<size_t>(a) * n + b] =
              a == b ? 0 : f(v, ia, local_to_index[b]);
        }
      }
    }
    mat[0] = with_start_end ? f(v, start, end) : 0;
    for (int a = 1; a < n; ++a) {
      const int64_t ia = local_to_index[a];
      mat[a] = f(v, start, ia);
      mat[static_cast<size_t>(a) * n] = f(v, ia, end);
    }
    for (int k = 0; k < num_matrices && group_matrix[g] < 0; ++k) {
      if (std::equal(mat.begin(), mat.end(), out->begin() + nn * k)) {
        group_matrix[g] = k;
      }
    }
    if (group_matrix[g] < 0) {
      group_matrix[g] = num_matrices++;
      out->insert(out->end(), mat.begin(), mat.end());
    }
  }
  cls->resize(group.size());
  for (size_t v = 0; v < group.size(); ++v) {
    (*cls)[v] = group_matrix[group[v]];
  }
  return num_matrices;
}

// Arc costs without the fixed cost (0 for start->end).
FastIlsArcFn FastIlsCostFn(const RoutingModel& model) {
  return [&model](int v, int64_t from, int64_t to) -> int64_t {
    if (model.IsStart(from)) {
      if (model.IsEnd(to)) return 0;
      return CapSub(model.GetArcCostForVehicle(from, to, v),
                    model.GetFixedCostOfVehicle(v));
    }
    return model.GetArcCostForVehicle(from, to, v);
  };
}
std::function<int(int)> FastIlsCostKey(const RoutingModel& model) {
  return [&model](int v) {
    return static_cast<int>(model.GetCostClassIndexOfVehicle(v).value());
  };
}
FastIlsArcFn FastIlsTransitFn(const RoutingDimension* dim) {
  return [dim](int v, int64_t from, int64_t to) -> int64_t {
    return dim->transit_evaluator(v)(from, to);
  };
}
std::function<int(int)> FastIlsTransitKey(const RoutingDimension* dim) {
  return [dim](int v) { return dim->vehicle_to_class(v); };
}

// [patch] Largest penalty of an optional visit handled by the fast path (keeps
// sums of penalties far from overflows).
constexpr int64_t kFastIlsMaxPenalty = int64_t{1} << 42;
// [patch] Largest number of vehicle classes when some visits restrict their
// vehicles (classes are then stored in 64-bit masks).
constexpr int kFastIlsMaxMaskClasses = 64;

// [patch md] True if index i can never be active.
bool FastIlsInactive(const RoutingModel& model, int64_t i) {
  return model.ActiveVar(i)->Max() == 0;
}

// [patch] True if vehicle v may serve index i.
bool FastIlsVehicleAllowed(const RoutingModel& model, int v, int64_t i) {
  return model.IsVehicleAllowedForIndex(v, i) &&
         model.VehicleVar(i)->Contains(v);
}

// [patch] Penalty for not visiting index i, or -1 if i is mandatory.
int64_t FastIlsPenalty(const RoutingModel& model, int64_t i) {
  const auto& disjunctions = model.GetDisjunctionIndices(i);
  if (disjunctions.empty() || model.ActiveVar(i)->Min() == 1) return -1;
  if (FastIlsDisjMultiIndex(model, i)) return 0;  // [dot20] see dj
  int64_t penalty = 0;  // [d25b] sum (FastIlsSingleDisjs)
  for (const auto dj : disjunctions) {
    if (model.GetDisjunctionPenalty(dj) < 0) return -1;
    penalty = CapAdd(penalty, FastIlsPdjShare(model, dj, i));  // [d25e]
  }
  return penalty;
}

}  // namespace
