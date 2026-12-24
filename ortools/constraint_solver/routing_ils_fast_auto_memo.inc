// Fragment of routing_ils.cc (textual include): [d25m] FastIlsArcMemo
// (routing_ils.h): transit callbacks slower than a table (Python) are read once
// per arc during a solve. The checks of the fast path, its matrices and the
// original search read the same arcs several times; a million calls of a Python
// function take about half a second.
struct FastIlsArcMemo::Impl {
  using Arc = std::function<int64_t(int64_t, int64_t)>;
  using Node = std::function<int64_t(int64_t)>;
  static constexpr int64_t kNone = std::numeric_limits<int64_t>::min();
  // A C++ function or a matrix takes 5-40 ns, a Python function 200 or more.
  static constexpr int64_t kSlowNs = 120;
  static constexpr int64_t kMaxBytes = int64_t{1} << 30;

  struct Table {
    int index = 0;   // of the evaluator in the model
    double ns = 0;   // time of a call
    bool on = true;  // false after the solve: copies of the wrapper may remain
    int64_t read = 0;
    Arc arc;  // the callback of the user, either one
    Node node;
    std::vector<int64_t> values;  // kNone: not read
  };

  RoutingModel* model = nullptr;
  std::vector<std::shared_ptr<Table>> tables;
  // FastIlsArcMemo::Gate: after the deadline the arcs not read yet are 0.
  absl::Time deadline = absl::InfiniteFuture();
  bool late = false;
  int calls = 0;

  bool Late() {
    if (!late && deadline != absl::InfiniteFuture() && (++calls & 63) == 0) {
      late = absl::Now() > deadline;
    }
    return late;
  }
};

namespace {

// Time of a call in ns, on arcs between visits: the least of a few runs (one
// alone may be interrupted by another process).
template <typename Call>
double FastIlsCallTime(const RoutingModel& model, const Call& call) {
  constexpr int kRuns = 6, kCalls = 24;
  std::vector<int64_t> visits;
  for (int64_t i = 0; i < model.Size() && visits.size() < 32; ++i) {
    if (!model.IsStart(i)) visits.push_back(i);
  }
  const int n = visits.size();
  if (n < 2) return 0;
  absl::Duration least = absl::InfiniteDuration();
  for (int run = 0, k = 0; run < kRuns; ++run) {
    const absl::Time start = absl::Now();
    for (int c = 0; c < kCalls; ++c, ++k) {
      call(visits[k % n], visits[(k + 1 + k / n % (n - 1)) % n]);
    }
    least = std::min(least, absl::Now() - start);
  }
  return absl::ToDoubleNanoseconds(least) / kCalls;
}

}  // namespace

FastIlsArcMemo::FastIlsArcMemo(RoutingModel* model) {
  bool& used = FastIlsState(model).memo;
  if (used || !model->closed_ || model->nodes() == 0) return;
  auto impl = std::make_unique<Impl>();
  impl->model = model;
  auto& arcs = model->transit_evaluators_;
  auto& nodes = model->unary_transit_evaluators_;
  std::vector<char> seen(arcs.size());
  const int64_t size = model->Size();
  const int64_t width = size + model->vehicles();
  int64_t bytes = 0;
  const auto add = [&](int64_t k) {
    if (k < 0 || k >= static_cast<int64_t>(arcs.size()) || seen[k]) return;
    seen[k] = true;
    const bool unary = nodes[k] != nullptr;
    const double ns =
        unary ? FastIlsCallTime(*model, [&](int64_t i, int64_t) { nodes[k](i); })
              : FastIlsCallTime(*model,
                                [&](int64_t i, int64_t j) { arcs[k](i, j); });
    const int64_t count = unary ? width : size * width;
    if (ns < Impl::kSlowNs || bytes + 8 * count > Impl::kMaxBytes) return;
    bytes += 8 * count;
    auto t = std::make_shared<Impl::Table>();
    t->index = static_cast<int>(k);
    t->ns = ns;
    t->values.assign(count, Impl::kNone);
    if (unary) t->node = nodes[k];
    if (!unary) t->arc = arcs[k];
    impl->tables.push_back(std::move(t));
  };
  // Only callbacks of the model: another one may not expect to be called.
  for (int v = 0; v < model->vehicles(); ++v) {
    for (const RoutingDimension* const dim : model->GetDimensions()) {
      add(&dim->transit_evaluator(v) - arcs.data());
    }
    add(model->cost_classes_[model->GetCostClassIndexOfVehicle(v)]
            .evaluator_index);
  }
  Impl* const p = impl.get();  // alive while t->on
  for (const auto& t : impl->tables) {
    const int64_t count = t->values.size();
    if (t->node != nullptr) {
      nodes[t->index] = [t, count](int64_t i) {
        if (!t->on || i < 0 || i >= count) return t->node(i);
        int64_t& value = t->values[i];
        if (value == Impl::kNone) value = t->node(i);
        return value;
      };
      continue;
    }
    arcs[t->index] = [p, t, size, width](int64_t i, int64_t j) {
      if (!t->on || i < 0 || i >= size || j < 0 || j >= width) {
        return t->arc(i, j);
      }
      int64_t& value = t->values[i * width + j];
      if (value == Impl::kNone) {
        if (p->Late()) return int64_t{0};
        value = t->arc(i, j);
        ++t->read;
      }
      return value;
    };
  }
  used = true;
  impl_ = std::move(impl);
}

FastIlsArcMemo::~FastIlsArcMemo() {
  if (impl_ == nullptr) return;
  for (const auto& t : impl_->tables) {
    t->on = false;
    t->values = std::vector<int64_t>();
    if (t->node != nullptr) {
      impl_->model->unary_transit_evaluators_[t->index] = t->node;
    } else {
      impl_->model->transit_evaluators_[t->index] = t->arc;
    }
  }
  FastIlsState(impl_->model).memo = false;
}

absl::Duration FastIlsArcMemo::ReadTime() const {
  if (impl_ == nullptr) return absl::ZeroDuration();
  const double size = static_cast<double>(impl_->model->Size());
  double ns = 0;
  for (const auto& t : impl_->tables) {
    if (t->arc != nullptr) ns += t->ns * std::max(0.0, size * size - t->read);
  }
  return absl::Nanoseconds(1) * ns;
}

bool FastIlsArcMemo::Gate(const RoutingModel& model, absl::Time deadline) const {
  if (impl_ == nullptr || FastIlsNoFallback(model)) return FastIlsGate(model);
  impl_->late = false;
  impl_->deadline = deadline;
  const bool ok = FastIlsGate(model);
  impl_->deadline = absl::InfiniteFuture();
  if (!impl_->late) return ok;
  impl_->late = false;
  // Decided on arcs that were not read.
  FastIlsState(&model).accepted = false;
  FastIlsSetReason(model, FastIlsFailure::kNoFirstSolution,
                   "no time left to read the arc costs");
  return false;
}
