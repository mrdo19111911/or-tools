// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: whether the arcs
// depend only on the location: those read at one visit of each location
// (_arcs.inc) are compared with arcs between other visits.
namespace {

class FastIlsTcArcCheck {
 public:
  // closed: time of the arcs that were not read, 0: none.
  FastIlsTcArcCheck(FastIlsTc* m, int64_t closed)
      : m_(*m), d_(m->d), model_(m->model), nl_(m->at.size()), nv_(m->model.vehicles()),
        closed_(closed) {}

  // False: they do not, or there is no time left (Late).
  bool Run() { return Pairs() && Samples() && All(); }

 private:
  int64_t Time(int v, int64_t i, int64_t j) const {
    return FastIlsTcTime(m_, v, i, j) - (model_.IsStart(i) ? 0 : m_.var[i]);
  }
  int64_t Cost(int v, int64_t i, int64_t j) const { return FastIlsTcCost(m_, v, i, j); }
  bool Differ(int64_t i) {
    return m_.Fail("arcs that do not depend only on the location: " + FastIlsTcName(m_, i));
  }

  // Whether the arc is that of its locations.
  bool Same(int v, int64_t i, int64_t j) const {
    const TcType& t = d_.types[d_.vehicles[v].type];
    const int a = m_.loc[i], b = m_.loc[j];
    const auto at = [&](int mat) {
      return a == b ? 0 : d_.mats[mat][static_cast<size_t>(a) * nl_ + b];
    };
    return i == j || (closed_ > 0 && at(t.time_mat) == closed_) ||
           (Cost(v, i, j) == at(t.cost_mat) && Time(v, i, j) == at(t.time_mat));
  }

  // The arcs between the visits of one order, the most likely to be special.
  bool Pairs() {
    const auto pair = [this](int64_t i, int64_t j) { return Same(rnd_() % nv_, i, j); };
    for (const FastIlsTcOrder& o : m_.orders) {
      if (o.p >= 0 && !pair(o.p, o.d)) return Differ(o.p);
      for (size_t h = 0; h < o.u.size(); ++h) {
        if (o.shut[h]) continue;
        if (!pair(o.q, o.u[h])) return Differ(o.q);
        if (!pair(o.l[h], o.d)) return Differ(o.l[h]);
      }
    }
    return true;
  }

  bool Samples() {
    begin_ = absl::Now();
    for (const int64_t i : m_.visits) {
      if (m_.Late()) return false;
      const int a = m_.loc[i];
      for (int k = 0; k < 8; ++k, ++count_) {
        const int v = rnd_() % nv_;
        const TcVehicle& x = d_.vehicles[v];
        if (!Same(v, i, m_.visits[rnd_() % m_.visits.size()])) return Differ(i);
        if (k < 2 && (Cost(v, model_.Start(v), i) != d_.rows[x.first_cost][a] ||
                      Time(v, model_.Start(v), i) != d_.rows[x.first_time][a] ||
                      Cost(v, i, model_.End(v)) != d_.rows[x.last_cost][a] ||
                      Time(v, i, model_.End(v)) != d_.rows[x.last_time][a])) {
          return Differ(i);
        }
      }
    }
    return true;
  }

  // All the arcs, if that is quick (matrices, small models): it saves the short
  // search that would otherwise have to check them.
  bool All() {
    if (closed_ > 0) return true;
    const absl::Duration left = m_.deadline - begin_;
    const bool brief = left < absl::Seconds(5);
    const absl::Duration quick =
        brief ? absl::Milliseconds(1) : std::min(left / 100, absl::Milliseconds(500));
    // In order, arcs are read many times faster than at random as above.
    const double faster = brief ? 1.0 : 20.0;
    const int64_t n = m_.visits.size();
    const int64_t all = n * n * static_cast<int64_t>(m_.type_rep.size());
    if ((absl::Now() - begin_) * (static_cast<double>(all) / count_) > quick * faster) return true;
    for (const int v : m_.type_rep) {
      for (const int64_t i : m_.visits) {
        if (m_.Late()) return false;
        if (!brief && absl::Now() - begin_ > quick) return true;
        for (const int64_t j : m_.visits) {
          if (!Same(v, i, j)) return Differ(i);
        }
      }
    }
    m_.all_arcs = true;
    return true;
  }

  FastIlsTc& m_;
  const TcData& d_;
  const RoutingModel& model_;
  const int nl_, nv_;
  const int64_t closed_;
  std::mt19937 rnd_{1};
  absl::Time begin_;
  int64_t count_ = 0;  // of the samples
};

}  // namespace
