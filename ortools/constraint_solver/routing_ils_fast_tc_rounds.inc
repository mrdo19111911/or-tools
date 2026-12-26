// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: searches from
// nothing, each one longer than the last, until two in a row do not gain. Between
// them some by way of the hubs and some with fewer vehicles.
namespace {

class FastIlsTcRounds {
 public:
  // seconds: limit of the user. from: what the rounds start from, or nullptr.
  FastIlsTcRounds(const FastIlsTcCall& call, FastIlsTcSearcher* search, double seconds,
                  const TcSolution* from, bool start_given)
      : m_(call.m), s_(*search), seconds_(seconds), from_(from), start_given_(start_given),
        n_(std::max<size_t>(1, m_.d.orders.size())), big_(n_ >= BigOptions().min_orders),
        most_(std::min(seconds, absl::ToDoubleSeconds(FastIlsTcStopMost(call.model)))),
        round_(absl::ToDoubleSeconds(FastIlsTcStopFirst(call.model))) {
    if (!start_given && !big_) ways_ = n_ <= 50 ? 2 : 1;
  }

  void Run() {
    for (int k = 0; !s_.over(); ++k) {
      const double left = Left();
      if (left <= 0.001) break;
      // Without a solution all the time of the user is used.
      if (ways_ > 0 && s_.best().given && (failed_ >= 1 || spent_ >= most_)) {
        ByHubs(k, left);
        continue;
      }
      // Once, even if the ways above took all the time there is.
      if (failed_ >= 1 && !fewer_ && !start_given_) {
        OtherFleets(k, left);
        if (s_.over()) break;
      }
      if (s_.best().given && (failed_ >= 2 || spent_ >= most_)) break;
      const double seconds = std::min(round_, Left());
      if (seconds <= 0.001) break;
      Whole(k, seconds);
    }
  }

 private:
  double Left() const { return seconds_ - s_.Seconds(); }

  // A plan that lives on a hub is far from one without, few searches find it:
  // one with all orders through hubs, or through one of them, each followed by
  // a search with every way from what it found. Again as long as that gains.
  void ByHubs(int k, double left) {
    const int64_t cost = s_.best().s.cost;
    const std::vector<TcData> ways = FastIlsTcWays(m_.d);
    for (size_t w = 0; w < ways.size() && !s_.over(); ++w) {
      const double slice = std::min(round_ / ways.size(), left / (2 * ways.size() + 1));
      const int seed = 10 * k + 200 + static_cast<int>(w);
      const bool go = s_.Search(slice, nullptr, seed, {.ways = &ways[w]});
      const TcSolution way = s_.seen().s;
      spent_ += 2 * slice;
      if (!go || way.status != "ok") continue;
      s_.Search(slice, &way, seed + 5);
      FastIlsTcSay(" way %d: %.0f ms, %d, then %d", w, 2000 * slice, way.cost, s_.seen().s.cost);
    }
    if (s_.best().s.cost >= cost) --ways_;
    if (spent_ >= 2 * most_ || ways.empty()) ways_ = 0;
    round_ *= 1.5;
  }

  // The last vehicle too many is hard to get rid of: searches without it.
  void OtherFleets(int k, double left) {
    fewer_ = true;
    const int64_t cost = s_.best().s.cost;
    const auto fleets = FastIlsTcFewer(m_.d, s_.best().s);
    const double slice = std::min(round_ * std::min(0.5, 1.0 / fleets.size()),
                                  left / (fleets.size() + 1));
    for (const std::vector<int>& fleet : fleets) {
      if (s_.over()) return;
      s_.Search(slice, nullptr, 100 + k, {.fleet = fleet});
      spent_ += slice;
      FastIlsTcSay(" fleet of %d: %.0f ms, %d", fleet.size(), 1000 * slice, s_.seen().s.cost);
    }
    if (s_.over() || s_.best().s.cost >= cost) return;
    failed_ = 0;
    if (spent_ < most_) fewer_ = false;
  }

  void Whole(int k, double seconds) {
    const double before = s_.best().given ? static_cast<double>(s_.best().s.cost) : kint64max;
    const int64_t iterations = s_.iters();
    s_.Search(seconds, from_, k);
    spent_ += seconds;
    // A round of fewer steps does not follow all the ways to begin with, through
    // hubs or not and with other fleets (TcRun, TcRace), so that it says nothing.
    const double steps = (big_ ? 150 : 1600) * n_;
    const double done = static_cast<double>(std::max<int64_t>(1, s_.iters() - iterations));
    const bool enough = done >= steps;
    const bool gains = before - static_cast<double>(s_.best().s.cost) > 1e-3 * std::abs(before);
    failed_ = gains || !enough ? 0 : failed_ + 1;
    round_ = seconds * (enough ? 1.5 : std::max(2.0, 1.2 * steps / done));
    round_ = std::min(round_, std::max(seconds, most_ - spent_));
    FastIlsTcSay(" round %d: %.0f ms, %d iterations, best %d%s", k, 1000 * seconds,
                 s_.iters() - iterations, s_.best().given ? s_.best().s.cost : -1,
                 enough ? "" : ", few");
  }

  const FastIlsTc& m_;
  FastIlsTcSearcher& s_;
  const double seconds_;
  const TcSolution* const from_;
  const bool start_given_;
  const double n_;   // orders
  const bool big_;   // for TcSolveBig
  const double most_;  // seconds for all the rounds, unless there is no solution
  double round_, spent_ = 0;  // seconds of the next round, of those before
  int ways_ = 0;    // how often to try ByHubs without a gain: cheap if there are few orders
  int failed_ = 0;  // rounds in a row without a gain
  bool fewer_ = false;  // OtherFleets was tried with the best plan
};

}  // namespace
