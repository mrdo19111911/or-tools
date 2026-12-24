// Fragment of routing_ils.cc (textual include): [d25d] ORT_ILS_FAST_CHECK
// diagnostic of the linked start cumuls, from the model only (not
// FastIlsData). FastIlsCheckRg already checked every dimension alone. The start
// cumuls S from which dimension d can serve a route are those with
//   S + sum of the smallest steps start -> b <= Max(b) and
//   S + sum of the largest steps start -> b >= Min(b) for every position b;
// the links ask for start cumuls that satisfy them all: longest-path closure
// on the few dimensions of a vehicle.
namespace {

void FastIlsCheckCq(const RoutingModel& model, const FastIlsResult& result,
                    int& problems) {
  const std::vector<FastIlsCumulLink> links = FastIlsCqLinks(model);
  if (links.empty()) return;
  constexpr int64_t kTop = int64_t{1} << 58;
  const auto& dims = model.GetDimensions();
  int bad = 0;
  for (int v = 0; v < model.vehicles(); ++v) {
    std::vector<int64_t> path = {model.Start(v)};
    path.insert(path.end(), result.routes[v].begin(), result.routes[v].end());
    path.push_back(model.End(v));
    std::map<int, std::pair<int64_t, int64_t>> range;
    for (const FastIlsCumulLink& l : links) {
      if (l.ia != model.Start(v)) continue;
      for (const int d : {l.da, l.db}) {
        if (range.count(d) > 0) continue;
        const int64_t cap = std::min(kTop, dims[d]->vehicle_capacities()[v]);
        int64_t lo = 0, hi = cap, small = 0, large = 0;
        for (size_t b = 0; b < path.size(); ++b) {
          if (b > 0) {
            const int64_t t = dims[d]->GetTransitValue(path[b - 1], path[b], v);
            const IntVar* slack = dims[d]->SlackVar(path[b - 1]);
            small += t + slack->Min();
            large = std::min(kTop, large + t + std::min(kTop, slack->Max()));
          }
          const IntVar* x = dims[d]->CumulVar(path[b]);
          lo = std::max(lo, std::max<int64_t>(0, x->Min()) - large);
          hi = std::min(hi, std::min(cap, x->Max()) - small);
        }
        range[d] = {lo, hi};
      }
    }
    bool ok = true;
    for (size_t round = 0; round <= range.size() && ok; ++round) {
      for (const FastIlsCumulLink& l : links) {
        if (l.ia != model.Start(v)) continue;
        auto& a = range[l.da];
        auto& b = range[l.db];
        a = {std::max(a.first, b.first + l.offset),
             std::min(a.second, b.second + l.offset)};
        b = {std::max(b.first, a.first - l.offset),
             std::min(b.second, a.second - l.offset)};
        ok &= a.first <= a.second && b.first <= b.second;
      }
    }
    bad += !ok;
  }
  fprintf(stderr, "fastils check: linked start cumuls: %d routes infeasible\n", bad);
  problems += bad > 0;
}

}  // namespace
