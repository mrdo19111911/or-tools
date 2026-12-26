// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: which searches are
// run in the time there is.
namespace {

class FastIlsTcStages {
 public:
  FastIlsTcStages(const FastIlsTcCall& call, FastIlsTcSearcher* search, double seconds)
      : call_(call), d_(call.m.d), s_(*search), seconds_(seconds),
        start_given_(search->best().s.status == "ok"),
        from_(start_given_ ? &search->best().s : nullptr) {}

  void Run() {
    if (seconds_ <= 0) return;
    const bool by_time = !FastIlsTcFixedSteps();
    if (by_time && !s_.best().given) Mandatory();
    if (by_time && call_.stops) {
      FastIlsTcRounds(call_, &s_, seconds_, from_, start_given_).Run();
    } else {
      ToTheLimit();
    }
    if (!s_.best().given && few_.given) s_.Keep(std::move(few_));
  }

 private:
  double Left() const { return seconds_ - s_.Seconds(); }

  // Some orders must be served: first a plan of these alone, so that there is
  // one even if there is no time for the others. With little time (2.5e6 / n
  // steps per second) the search goes on from it.
  void Mandatory() {
    const int64_t count =
        absl::c_count_if(d_.orders, [](const TcOrder& o) { return o.mandatory; });
    if (count == 0 || count == static_cast<int64_t>(d_.orders.size())) return;
    FastIlsTcPart part;
    const TcData must = FastIlsTcMust(d_, &part.orders);
    part.ways = &must;
    const double n = d_.orders.size();
    const bool little = seconds_ * 2.5e6 < 30 * n * n;
    s_.Search(std::min(0.1 * seconds_, 0.2), nullptr, 400, part);
    few_ = s_.seen();
    if (little && !few_.given && !s_.over()) {
      s_.Search(std::min(0.3 * seconds_, 0.2), nullptr, 400, part);
      few_ = s_.seen();
    }
    if (little && few_.given) from_ = &few_.s;
    FastIlsTcSay(": mandatory orders alone: %.1f ms, %s", 1000 * s_.Seconds(), few_.s.status);
  }

  void ToTheLimit() {
    // A short search first, whose plan is checked: if the model was not
    // understood, the other ways to solve it have most of the time left.
    // Never a start for the main search, which finds better plans on its own.
    const bool sure = call_.m.all_arcs && !call_.m.unsure && call_.strict;
    if (!sure && !s_.stopped()) s_.Search(std::min(0.05 * seconds_, 0.2), from_, 1);
    if (const double left = Left(); left > 0 && !s_.over()) s_.Search(left, from_, 0);
    // What the search counted may have left mandatory orders out: no solution yet.
    for (int64_t least = 100; s_.counted() && !s_.best().given && !s_.wrong(); least *= 10) {
      const double left = Left();
      if (left <= 0) break;
      s_.CountFrom(least += s_.iters());
      s_.Search(left, nullptr, 0);
    }
  }

  const FastIlsTcCall& call_;
  const TcData& d_;
  FastIlsTcSearcher& s_;
  const double seconds_;  // limit
  const bool start_given_;
  FastIlsTcBest few_;  // the mandatory orders only
  const TcSolution* from_;  // of the searches, nullptr: from nothing
};

}  // namespace
