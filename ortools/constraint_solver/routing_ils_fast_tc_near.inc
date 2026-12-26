// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: with many locations
// and little time, only the arcs between near locations are read, the others are
// closed to the search. No arc is guessed: a plan uses arcs that were read.
namespace {

class FastIlsTcNear {
 public:
  // The value of one arc between locations, matrix k. The first is a cost, the
  // last a time.
  using Arc = std::function<int64_t(int k, int a, int b)>;

  FastIlsTcNear(FastIlsTc* m, int num_mats, Arc arc)
      : m_(*m), nl_(m->at.size()), num_(num_mats), arc_(std::move(arc)) {}

  // Whether a time can be long enough for a closed arc. `pay`: cost of a unit of it.
  static int64_t Closed(const FastIlsTc& m, int64_t cost, int64_t pay) {
    int64_t t = kTcNever;
    if (pay > 0) t = std::min(t, ((int64_t{1} << 30) - cost) / pay - 1);
    return t > CapSub(m.last, m.first) ? t : -1;
  }

  // Reads until `end`; whatever it takes the arcs of the depots and hubs that serve
  // many orders, those within an order and `wanted`. False: an arc is negative.
  bool Run(const std::vector<std::array<int64_t, 2>>& wanted, absl::Time end) {
    mats_.assign(num_, std::vector<int64_t>(static_cast<size_t>(nl_) * nl_, kOpen));
    for (int a = 0; a < nl_; ++a) {
      for (auto& mat : mats_) mat[At(a, a)] = 0;
    }
    for (const int s : Sites()) {
      if (!Whole(s)) return false;
    }
    const auto way = [this](int64_t i, int64_t j) {
      return i < 0 || j < 0 || m_.loc[i] < 0 || m_.loc[j] < 0 || One(m_.loc[i], m_.loc[j]);
    };
    for (const auto& [i, j] : wanted) {
      if (!way(i, j)) return false;
    }
    for (const FastIlsTcOrder& o : m_.orders) {
      if (!way(o.p, o.d)) return false;
      for (size_t h = 0; h < o.u.size(); ++h) {
        if (!way(o.q, o.u[h]) || !way(o.l[h], o.d)) return false;
      }
    }
    return Landmarks() && Nearest(end);
  }

  static constexpr int64_t kOpen = -1;  // not read
  std::vector<std::vector<int64_t>>& mats() { return mats_; }
  int64_t count() const { return count_; }

 private:
  static constexpr int kMarks = 8;    // locations all others are measured from
  static constexpr int kLeast = 16;   // neighbours read whatever it takes
  static constexpr int kMost = 200;   // neighbours; the search looks at 150

  size_t At(int a, int b) const { return static_cast<size_t>(a) * nl_ + b; }

  bool One(int a, int b) {
    if (mats_[0][At(a, b)] != kOpen) return true;
    const bool here = m_.at[a][0] == m_.at[b][0];
    for (int k = 0; k < num_; ++k) {
      const int64_t y = here ? 0 : arc_(k, a, b);
      if (y < 0) return false;
      mats_[k][At(a, b)] = y;
    }
    ++count_;
    return true;
  }
  bool Whole(int s) {
    for (int b = 0; b < nl_; ++b) {
      if (!One(s, b)) return false;
    }
    for (int b = 0; b < nl_; ++b) {
      if (!One(b, s)) return false;
    }
    marks_.push_back(s);
    return true;
  }

  // Depots and hubs that serve many orders, or some to begin with; most used first.
  std::vector<int> Sites() const {
    std::map<int, int> uses;
    const auto add = [&](int64_t i) {
      if (i >= 0 && m_.loc[i] >= 0) --uses[m_.loc[i]];
    };
    for (const FastIlsTcOrder& o : m_.orders) {
      add(o.p), add(o.q);
      for (const int64_t i : o.u) add(i);
      for (const int64_t i : o.l) add(i);
    }
    std::vector<std::pair<int, int>> all;
    for (const auto& [s, less] : uses) all.push_back({less, s});
    absl::c_sort(all);
    std::vector<int> out;
    const int many = m_.orders.size() / 100 + 1;
    for (const auto& [less, s] : all) {
      const int num = out.size();
      if (num < kMarks || (-less >= many && num < nl_ / 50)) out.push_back(s);
    }
    return out;
  }

  // Each one far from those before.
  bool Landmarks() {
    std::vector<int64_t> gap(nl_, kint64max);
    for (size_t k = 0; k < marks_.size() || marks_.size() < kMarks; ++k) {
      if (k == marks_.size()) {
        const int far = absl::c_max_element(gap) - gap.begin();
        if (gap[far] <= 0) return true;
        if (!Whole(far)) return false;
      }
      for (int b = 0; b < nl_; ++b) {
        gap[b] = std::min(gap[b], Sum(marks_[k], b) + Sum(b, marks_[k]));
      }
      gap[marks_[k]] = 0;
    }
    return true;
  }
  int64_t Sum(int a, int b) const { return mats_.front()[At(a, b)] + mats_.back()[At(a, b)]; }

  // Two locations are at least as far from each other as the ways to and from a
  // third differ. By these differences the nearest first, both directions.
  bool Nearest(absl::Time end) {
    const std::vector<float> f = Features();
    const int nf = f.size() / nl_, keep = std::min(nl_ - 1, kMost);
    std::vector<int> near(static_cast<size_t>(nl_) * keep);
    std::vector<std::pair<float, int>> row(nl_);
    std::vector<float> gap(nl_);
    for (int a = 0; a < nl_; ++a) {
      absl::c_fill(gap, 0.0f);
      for (int k = 0; k < nf; ++k) {
        const float* const of = &f[static_cast<size_t>(k) * nl_];
        float* const to = gap.data();
        const float x = of[a];
        for (int b = 0; b < nl_; ++b) to[b] += (x - of[b]) * (x - of[b]);
      }
      gap[a] = std::numeric_limits<float>::max();
      for (int b = 0; b < nl_; ++b) row[b] = {gap[b], b};
      std::nth_element(row.begin(), row.begin() + keep, row.end());
      std::sort(row.begin(), row.begin() + keep);
      for (int r = 0; r < keep; ++r) near[static_cast<size_t>(a) * keep + r] = row[r].second;
    }
    for (int r = 0; r < keep; ++r) {
      for (int a = 0; a < nl_; ++a) {
        if (r >= kLeast && (a & 63) == 0 && (absl::Now() >= end || m_.Stopped())) return true;
        const int b = near[static_cast<size_t>(a) * keep + r];
        if (!One(a, b) || !One(b, a)) return false;
      }
    }
    return true;
  }

  // Rows by location: ways to and from the landmarks, costs and times to one scale.
  std::vector<float> Features() const {
    const int marks = std::min<int>(marks_.size(), kMarks);
    std::vector<float> f;
    f.reserve(static_cast<size_t>(4 * marks) * nl_);
    for (const auto* const mat : {&mats_.front(), &mats_.back()}) {
      const size_t from = f.size();
      double sum = 0;
      for (int p = 0; p < marks; ++p) {
        const int s = marks_[p * marks_.size() / marks];
        for (int a = 0; a < nl_; ++a) f.push_back(static_cast<float>((*mat)[At(s, a)]));
        for (int a = 0; a < nl_; ++a) f.push_back(static_cast<float>((*mat)[At(a, s)]));
      }
      for (size_t k = from; k < f.size(); ++k) sum += f[k];
      const float scale = sum > 0 ? static_cast<float>(nl_ / sum) : 0;
      for (size_t k = from; k < f.size(); ++k) f[k] *= scale;
    }
    return f;
  }

  FastIlsTc& m_;
  const int nl_, num_;
  const Arc arc_;
  std::vector<std::vector<int64_t>> mats_;
  std::vector<int> marks_;
  int64_t count_ = 0;
};

// The arcs between the visits of the solutions given by the user.
std::vector<std::array<int64_t, 2>> FastIlsTcGivenArcs(
    const RoutingModel& model, const std::vector<const Assignment*>& given) {
  std::vector<std::array<int64_t, 2>> out;
  for (const Assignment* const a : given) {
    for (int64_t i = 0; a != nullptr && i < model.Size(); ++i) {
      const IntVar* const next = model.NextVar(i);
      if (model.IsStart(i) || !a->Contains(next) || !a->Bound(next)) continue;
      const int64_t j = a->Value(next);
      if (j != i && j >= 0 && j < model.Size()) out.push_back({i, j});
    }
  }
  return out;
}

}  // namespace
