// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the plans known
// before the search: those that the user gave, and the one that serves nothing.
namespace {

// A solution of the search with the plan of the model it stands for.
struct FastIlsTcBest {
  TcSolution s;  // status "": none
  FastIlsTcPlan plan;
  bool given = false;  // checked; else only a start for the search
};

// Checks s against the model: its cost there, or why not in *error.
int64_t FastIlsTcCheck(const FastIlsTc& m, const TcSolution& s, FastIlsTcPlan* plan,
                       std::string* error) {
  int64_t cost = 0;
  *error = FastIlsTcToPlan(m, s, plan) ? FastIlsTcAudit(m, *plan).Run(&cost)
                                       : "the plan visits what the model does not have";
  return cost;
}

// For want of time: the plan that serves nothing, if it is one of the model.
Assignment* FastIlsTcNothing(const FastIlsTc& m, FastIlsTcWriter* writer) {
  if (!m.checkable || !writer->Unknown().empty()) return nullptr;
  FastIlsTcPlan plan;
  std::string error;
  const int64_t cost = FastIlsTcCheck(m, TcSolution(), &plan, &error);
  return error.empty() ? writer->Write(plan, cost, &error) : nullptr;
}

// The model could not be read in time: the best solution given, checked.
Assignment* FastIlsTcKept(const FastIlsTc& m, const std::vector<const Assignment*>& given,
                          FastIlsTcWriter* writer) {
  Assignment* kept = nullptr;
  if (!m.checkable) return kept;
  for (const Assignment* const a : given) {
    FastIlsTcPlan plan;
    int64_t cost = 0;
    std::string error;
    if (a == nullptr || !FastIlsTcGiven(m, *a, &plan) ||
        !FastIlsTcAudit(m, plan).Run(&cost).empty() ||
        (kept != nullptr && cost >= kept->ObjectiveValue()) || !writer->Unknown().empty()) {
      continue;
    }
    if (Assignment* const b = writer->Write(plan, cost, &error)) kept = b;
  }
  return kept;
}

// Times for a given solution that has only the order of the visits, or that is of
// a model changed since; orders may be left out. seconds: at most. False: none
// found, s is then without those served by some of their visits only.
bool FastIlsTcTimesFor(const FastIlsTc& m, double seconds, TcSolution* s, FastIlsTcPlan* plan) {
  FastIlsTcSchedule(m.d, s, m.points).Whole();
  TcSolution best = *s;
  const size_t left_out = s->dropped.size();
  bool good = false;
  std::string error = "no times found for the order of its visits";
  const auto take = [&](TcSolution timed) {
    FastIlsTcPlan p;
    std::string e;
    timed.cost = FastIlsTcCheck(m, timed, &p, &e);
    if (!e.empty()) error = e;
    if (!e.empty() || (good && timed.cost >= best.cost)) return;
    good = true;
    best = std::move(timed);
    *plan = std::move(p);
  };
  TcSolution timed = *s;
  if (FastIlsTcSchedule(m.d, &timed, m.points).Repair()) take(timed);
  timed = *s;
  if (TcRetime(m.d, seconds, &timed)) take(timed);
  const int lost = static_cast<int>(best.dropped.size() - left_out);
  FastIlsTcSay(": times for a given solution: cost %d, %d orders left out, %s",
               good ? best.cost : -1, lost, error);
  if (!good) {
    LOG(WARNING) << "Fast ILS, 2E-VRP: a given solution is not used, " << error;
    return false;
  }
  if (lost > 0) {
    LOG(WARNING) << "Fast ILS, 2E-VRP: " << lost << " orders of a given solution left out, "
                 << error;
  }
  *s = std::move(best);
  return true;
}

// The best of the solutions given; if none holds, the last one that breaks only
// rules that the search does not know. left(): time there is.
template <class Left>
FastIlsTcBest FastIlsTcStartFrom(const FastIlsTc& m, const std::vector<const Assignment*>& given,
                                 const Left& left) {
  FastIlsTcBest best;
  for (const Assignment* const a : given) {
    if (a == nullptr) continue;
    FastIlsTcBest x;
    std::string error;
    const bool whole = FastIlsTcFromModel(m, *a, &x.s);
    if (x.s.status != "ok") continue;
    x.s.cost = FastIlsTcCheck(m, x.s, &x.plan, &error);
    x.given = whole && error.empty();
    if (!x.given) {
      const double seconds = std::clamp(0.05 * absl::ToDoubleSeconds(left()), 0.02, 1.0);
      x.given = FastIlsTcTimesFor(m, seconds, &x.s, &x.plan);
    }
    if (!x.given) {
      const std::string bad = TcVerify(m.d, x.s);
      if (!bad.empty() && bad.rfind("COST", 0) != 0) continue;
    }
    if (best.given && (!x.given || x.s.cost >= best.s.cost)) continue;
    best = std::move(x);
  }
  return best;
}

}  // namespace
