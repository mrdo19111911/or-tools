// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: arcs between
// locations, read at one visit of each, then checked at others (_arc_check.inc).
namespace {

class FastIlsTcArcs {
 public:
  // wanted: arcs to read in any case.
  FastIlsTcArcs(FastIlsTc* m, std::vector<std::array<int64_t, 2>> wanted)
      : m_(*m), d_(m->d), model_(m->model), nl_(m->at.size()), nv_(m->model.vehicles()),
        wanted_(std::move(wanted)) {}

  bool Run() { return Matrices() && Rows() && FastIlsTcArcCheck(&m_, closed_).Run(); }

 private:
  using Row = std::vector<int64_t>;
  // Of the time left: most for one matrix of all arcs, else for the near arcs.
  static constexpr double kShare = 0.12;
  static constexpr int kLate = -1, kNegative = -2, kSlow = -3;  // instead of a matrix

  int64_t Time(int v, int64_t i, int64_t j) const {
    return FastIlsTcTime(m_, v, i, j) - (model_.IsStart(i) ? 0 : m_.var[i]);
  }
  int64_t Cost(int v, int64_t i, int64_t j) const { return FastIlsTcCost(m_, v, i, j); }
  int CostClass(int v) const { return model_.GetCostClassIndexOfVehicle(v).value(); }
  int TimeClass(int v) const { return m_.time->vehicle_to_class(v); }

  bool Bad(int id) {
    return m_.Fail(id == kLate ? "no time left to read the model"
                               : "negative arc cost or time, or work time longer than an arc");
  }

  static int Keep(Row x, std::map<Row, int>* known, std::vector<Row>* all) {
    const auto [it, fresh] = known->insert({std::move(x), static_cast<int>(all->size())});
    if (fresh) all->push_back(it->first);
    return it->second;
  }

  // The matrix of vehicle v, f(v, i, j) one arc.
  template <class F>
  int Matrix(int v, const F& f) {
    row_.assign(static_cast<size_t>(nl_) * nl_, 0);
    const absl::Time begin = absl::Now();
    for (int a = 0; a < nl_; ++a) {
      if (m_.Late()) return kLate;
      if (may_near_ && a >= 8 && std::has_single_bit(static_cast<unsigned>(a))) {
        const absl::Time now = absl::Now();
        if ((now - begin) * nl_ / a > kShare * (m_.deadline - begin)) return kSlow;
      }
      for (int b = 0; b < nl_; ++b) {
        if (a == b || m_.at[a][0] == m_.at[b][0]) continue;
        const int64_t y = f(v, m_.at[a][0], m_.at[b][0]);
        if (y < 0) return kNegative;
        row_[static_cast<size_t>(a) * nl_ + b] = y;
      }
    }
    return Keep(row_, &mats_, &d_.mats);
  }

  // Many classes, few matrices: if 200 arcs and some rows are the same, so is the
  // rest. The samples below and the final check would tell if not.
  template <class F>
  bool Alike(int v, int w, const F& f) {
    const auto one = [&](int a, int b) {
      return a == b || f(v, m_.at[a][0], m_.at[b][0]) == f(w, m_.at[a][0], m_.at[b][0]);
    };
    for (int k = 0; k < 200; ++k) {
      if (!one(pick_() % nl_, pick_() % nl_)) return false;
    }
    for (int k = 0; k < 6 * nl_; ++k) {
      if (!one(k / nl_ < 3 ? k / nl_ * (nl_ - 1) / 2 : k % nl_,
               k / nl_ < 3 ? k % nl_ : (k / nl_ - 3) * (nl_ - 1) / 2)) {
        return false;
      }
    }
    return true;
  }

  // Matrices of the classes of `reps`, (*known)[class_of(v)].
  template <class F, class Of>
  bool Read(const std::vector<int>& reps, const F& f, const Of& class_of,
            std::map<int, int>* known) {
    const auto id_of = [&](int v) {
      for (const int w : reps) {
        if (w == v) break;
        if (nl_ > 50 && Alike(v, w, f)) {
          m_.unsure = true;
          return (*known)[class_of(w)];
        }
      }
      return Matrix(v, f);
    };
    for (const int v : reps) {
      const int id = id_of(v);
      if (id == kSlow) return slow_ = true, false;
      if (id < 0) return Bad(id);
      (*known)[class_of(v)] = id;
    }
    return true;
  }

  bool Matrices() {
    may_near_ = nl_ > 100 && !FastIlsTcFixedSteps() && FastIlsTcNear::Closed(m_, 0, Pay()) > 0;
    if (Whole()) return true;
    return slow_ && Near();
  }

  int64_t Pay() const {
    int64_t pay = 0;
    for (const TcVehicle& v : d_.vehicles) pay = std::max(pay, v.time_cost);
    return pay;
  }

  // Only the arcs of near locations (_near.inc).
  bool Near() {
    d_.mats.clear();
    mats_.clear();
    const auto cost = [this](int v, int64_t i, int64_t j) { return Cost(v, i, j); };
    const auto time = [this](int v, int64_t i, int64_t j) { return Time(v, i, j); };
    std::map<int, int> cost_mat, time_mat;  // by class
    const std::vector<int> costs =
        Distinct(m_.cost_rep, cost, [this](int v) { return CostClass(v); }, &cost_mat);
    const std::vector<int> times =
        Distinct(m_.time_rep, time, [this](int v) { return TimeClass(v); }, &time_mat);
    const int nc = costs.size(), n = nc + times.size();
    FastIlsTcNear near(&m_, n, [&](int k, int a, int b) {
      const int64_t i = m_.at[a][0], j = m_.at[b][0];
      return k < nc ? Cost(costs[k], i, j) : Time(times[k - nc], i, j);
    });
    const absl::Time now = absl::Now();
    if (!near.Run(wanted_, now + kShare * (m_.deadline - now))) return Bad(kNegative);
    int64_t dear = 0;
    for (int k = 0; k < nc; ++k) dear = std::max(dear, *absl::c_max_element(near.mats()[k]));
    dear = std::max(dear, std::min(2 * dear + 1, (int64_t{1} << 30) - 1));
    closed_ = FastIlsTcNear::Closed(m_, dear, Pay());
    if (closed_ < 0) {  // pay by the hour that leaves no room for it
      may_near_ = false;
      return Whole();
    }
    for (int k = 0; k < n; ++k) {
      for (int64_t& x : near.mats()[k]) x = x != FastIlsTcNear::kOpen ? x : k < nc ? dear : closed_;
      d_.mats.push_back(std::move(near.mats()[k]));
    }
    for (auto& [c, k] : time_mat) k += nc;
    Types(cost_mat, time_mat);
    m_.unsure = true;
    FastIlsTcSay(" near arcs only: %d of %d", near.count(), static_cast<int64_t>(nl_) * nl_);
    return true;
  }

  // One vehicle for each of the matrices, (*known)[class] the position of its own.
  template <class F, class Of>
  std::vector<int> Distinct(const std::vector<int>& reps, const F& f, const Of& class_of,
                            std::map<int, int>* known) {
    std::vector<int> out;
    for (const int v : reps) {
      size_t k = 0;
      while (k < out.size() && !Alike(v, out[k], f)) ++k;
      if (k == out.size()) out.push_back(v);
      (*known)[class_of(v)] = static_cast<int>(k);
    }
    return out;
  }

  // All the arcs. False: failed, or it would take too long.
  bool Whole() {
    std::map<int, int> cost_mat, time_mat;  // by class
    if (!Read(m_.cost_rep, [this](int v, int64_t i, int64_t j) { return Cost(v, i, j); },
              [this](int v) { return CostClass(v); }, &cost_mat) ||
        !Read(m_.time_rep, [this](int v, int64_t i, int64_t j) { return Time(v, i, j); },
              [this](int v) { return TimeClass(v); }, &time_mat)) {
      return false;
    }
    Types(cost_mat, time_mat);
    return true;
  }
  void Types(const std::map<int, int>& cost_mat, const std::map<int, int>& time_mat) {
    for (const int v : m_.type_rep) {
      TcType& t = d_.types.emplace_back();
      t.cost_mat = cost_mat.at(CostClass(v));
      t.time_mat = time_mat.at(TimeClass(v));
    }
  }

  // From the starts and to the ends of the vehicles.
  bool Rows() {
    std::map<Row, int> known;
    // Same arcs, start and end: the same rows.
    std::unordered_map<int, int> first;
    for (int v = 0; v < nv_; ++v) {
      TcVehicle& out = d_.vehicles[v];
      out.type = m_.type_of[v];
      const auto [it, fresh] = first.insert({model_.GetVehicleClassIndexOfVehicle(v).value(), v});
      if (!fresh) {
        const TcVehicle& as = d_.vehicles[it->second];
        out.first_cost = as.first_cost, out.first_time = as.first_time;
        out.last_cost = as.last_cost, out.last_time = as.last_time;
        continue;
      }
      if (m_.Late()) return false;
      int* const ids[4] = {&out.first_cost, &out.first_time, &out.last_cost, &out.last_time};
      for (int k = 0; k < 4; ++k) {
        Row row(nl_);
        for (int l = 0; l < nl_; ++l) {
          const int64_t i = k < 2 ? model_.Start(v) : m_.at[l][0];
          const int64_t j = k < 2 ? m_.at[l][0] : model_.End(v);
          row[l] = k % 2 == 0 ? Cost(v, i, j) : Time(v, i, j);
          if (row[l] < 0) return Bad(kNegative);
        }
        *ids[k] = Keep(std::move(row), &known, &d_.rows);
      }
    }
    return true;
  }

  FastIlsTc& m_;
  TcData& d_;
  const RoutingModel& model_;
  const int nl_, nv_;
  std::map<Row, int> mats_;
  Row row_;
  const std::vector<std::array<int64_t, 2>> wanted_;
  bool may_near_ = false, slow_ = false;
  int64_t closed_ = 0;  // time of the arcs that were not read, 0: none
  std::mt19937 pick_{2};
};

}  // namespace
