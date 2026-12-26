// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the part of the final
// check (FastIlsTcAudit) on the interval variables: works, stays, breaks, docks
// and stocks.
namespace {

class FastIlsTcIntervalAudit {
 public:
  FastIlsTcIntervalAudit(const FastIlsTc& m, const FastIlsTcPlan& p) : m_(m), p_(p) {}

  // False: some rule is broken, error() says which.
  bool Run() {
    for (const auto* const set : {&m_.stay, &m_.work}) {
      for (const auto& [iv, i] : *set) {
        if (i >= 0 && !Fits(iv)) return false;
        if (i >= 0 && FastIlsTcSpanOf(m_, p_, iv).performed != Served(i)) {
          return Bad("interval of " + FastIlsTcName(m_, i));
        }
      }
    }
    for (const auto& [iv, v] : m_.breaks) {
      if (!Fits(iv)) return false;
    }
    for (const FastIlsTcCt& c : m_.cts) {
      if (c.type == kFastIlsTcLink && !Link(c)) return false;
      if (c.type == ModelVisitor::kIntervalBinaryRelation && !Relation(c)) return false;
    }
    for (const FastIlsTcCt& c : m_.cts) {
      if (c.type == ModelVisitor::kCumulative && !Resource(c)) return false;
    }
    return true;
  }
  const std::string& error() const { return error_; }

 private:
  bool Bad(const std::string& what) {
    error_ = what;
    return false;
  }
  bool Served(int64_t i) const { return p_.vehicle[i] >= 0; }

  // Values written for an interval, against its domain now.
  bool Fits(const IntervalVar* iv) {
    const FastIlsTcSpan s = FastIlsTcSpanOf(m_, p_, iv);
    if (!s.known) return Bad("unknown interval");
    if (s.performed ? !iv->MayBePerformed() : iv->MustBePerformed()) {
      return Bad("performed or not: " + iv->DebugString());
    }
    if (s.performed &&
        (s.start < iv->StartMin() || s.start > iv->StartMax() || s.end < iv->EndMin() ||
         s.end > iv->EndMax() || s.end - s.start < iv->DurationMin() ||
         s.end - s.start > iv->DurationMax())) {
      return Bad("domain of " + iv->DebugString());
    }
    return true;
  }

  bool Relation(const FastIlsTcCt& c) {
    const FastIlsTcSpan a = FastIlsTcSpanOf(m_, p_, c.left);
    const FastIlsTcSpan b = FastIlsTcSpanOf(m_, p_, c.right);
    if (!a.performed || !b.performed) return true;
    const bool ok = c.relation == Solver::STARTS_AT_START ? a.start == b.start
                                                          : c.relation == Solver::ENDS_AT_END &&
                                                                a.end == b.end;
    return ok || Bad(c.text);
  }

  // The variables an interval was made of have its values.
  bool Link(const FastIlsTcCt& c) {
    const FastIlsTcSpan s = FastIlsTcSpanOf(m_, p_, c.iv);
    const FastIlsUcRange on = m_.source->Value(p_, c.performed);
    if (on.lo != s.performed || on.hi != s.performed) return Bad(c.text);
    const FastIlsUcRange at = m_.source->Value(p_, c.start);
    return !s.performed || (at.lo == s.start && at.hi == s.start) || Bad(c.text);
  }

  // As the disjunctive constraint of the solver checks fixed times: by start, then
  // (up to 16 intervals, else unknown) as given, each ends before the next begins.
  bool Points(const FastIlsTcCt& c) {
    std::vector<std::array<int64_t, 3>> all;  // start, rank, end
    for (size_t k = 0; k < c.ivs.size(); ++k) {
      const FastIlsTcSpan s = FastIlsTcSpanOf(m_, p_, c.ivs[k]);
      if (s.known && s.performed) all.push_back({s.start, static_cast<int64_t>(k), s.end});
    }
    if (all.size() > 16) {
      for (auto& x : all) x[1] = x[0] - x[2];  // the longest first
    }
    std::sort(all.begin(), all.end());
    for (size_t k = 1; k < all.size(); ++k) {
      if (all[k - 1][2] > all[k][0]) return Bad(c.text);
    }
    return true;
  }

  // Docks or stock: never more in use than there is.
  bool Resource(const FastIlsTcCt& c) {
    if (c.points && !Points(c)) return false;
    std::vector<std::pair<int64_t, int64_t>> steps;  // time, change
    for (size_t k = 0; k < c.ivs.size(); ++k) {
      const FastIlsTcSpan s = FastIlsTcSpanOf(m_, p_, c.ivs[k]);
      if (!s.known) return Bad("unknown interval");
      if (!s.performed) continue;
      if (c.demands[k] > c.cap) return Bad(c.text);  // of no length too
      if (c.stays && c.demands[k] > 0 && s.start >= s.end) return Bad("stay of no length: " + c.text);
      if (s.start >= s.end) continue;
      steps.push_back({s.start, c.demands[k]});
      steps.push_back({s.end, -c.demands[k]});
    }
    std::sort(steps.begin(), steps.end());  // ends first
    int64_t used = 0;
    for (const auto& [time, change] : steps) {
      used += change;
      if (used > c.cap) return Bad(c.text);
    }
    return true;
  }

  const FastIlsTc& m_;
  const FastIlsTcPlan& p_;
  std::string error_;
};

}  // namespace
