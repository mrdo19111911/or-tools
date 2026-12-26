// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: fast exit for the
// other models (FastIlsTcWanted) and list of the user constraints, those on
// intervals apart (FastIlsTcCollector).
namespace {

// The take L of drop u: same activity, pickup of another pair. -1: none. If one
// of them is forbidden the rule on the activity may be gone: by their times.
int64_t FastIlsTcTakeOf(const RoutingModel& model,
                        const std::vector<int>& pickup_of, int64_t u, int pair) {
  int64_t take = -1;
  for (const int k : model.GetSameActivityIndicesOfIndex(u)) {
    if (k == u || pickup_of[k] < 0 || pickup_of[k] == pair) continue;
    if (take >= 0) return -1;
    take = k;
  }
  if (take >= 0) return take;
  for (const RoutingDimension* const dim : model.GetDimensions()) {
    for (const auto& x : dim->GetNodePrecedences()) {
      const int64_t l = x.second_node;
      if (x.first_node != u || l == take || l >= model.Size() || pickup_of[l] < 0 ||
          pickup_of[l] == pair ||
          (model.ActiveVar(u)->Max() > 0 && model.ActiveVar(l)->Max() > 0)) {
        continue;
      }
      if (take >= 0) return -1;
      take = l;
    }
  }
  return take;
}

// Some pair has several pickups, one of them tied to a delivery of another
// pair. The other models stop at the sizes of the pairs.
bool FastIlsTcWanted(const RoutingModel& model) {
  if (FastIlsTcOff()) return false;
  const auto& pairs = model.GetPickupAndDeliveryPairs();
  if (pairs.empty()) {  // no order at all: nothing to do, but by its rules
    return model.Size() == model.vehicles() && !model.GetDimensions().empty();
  }
  if (FastIlsTcReadAll()) return true;
  if (std::none_of(pairs.begin(), pairs.end(), [](const PickupDeliveryPair& p) {
        return p.pickup_alternatives.size() > 1;
      })) {
    // One hub and no direct pickup: pairs {Q} -> {U} and {L} -> {D}, U tied to L.
    for (const PickupDeliveryPair& p : pairs) {
      if (p.pickup_alternatives.size() != 1) continue;
      for (const int k : model.GetSameActivityIndicesOfIndex(p.pickup_alternatives[0])) {
        if (model.IsDelivery(k) && !absl::c_linear_search(p.delivery_alternatives, k)) {
          return true;
        }
      }
    }
    return false;
  }
  for (const PickupDeliveryPair& p : pairs) {
    if (p.pickup_alternatives.size() < 2) continue;
    for (const int64_t l : p.pickup_alternatives) {
      for (const int k : model.GetSameActivityIndicesOfIndex(l)) {
        if (k != l && model.IsDelivery(k)) return true;
      }
    }
  }
  // Drop and take tied by their times only: refused later, with the reason.
  for (const RoutingDimension* const dim : model.GetDimensions()) {
    for (const auto& p : dim->GetNodePrecedences()) {
      if (model.IsDelivery(p.first_node) && model.IsPickup(p.second_node)) {
        return true;
      }
    }
  }
  return false;
}

// Labels given by LinkStartVarIntervalVar::Accept (interval.cc).
constexpr char kFastIlsTcLink[] = "LinkStartVarInterval";
constexpr char kFastIlsTcLinkStart[] = "start_variable";
constexpr char kFastIlsTcLinkPerformed[] = "performed_variable";

class FastIlsTcCollector : public FastIlsUcCollector {
 public:
  FastIlsTcCollector(const std::vector<char>& own, FastIlsUcRaw* raw,
                     std::vector<FastIlsTcCt>* cts)
      : FastIlsUcCollector(own, raw), raw_(raw), cts_(cts) {}
  void BeginVisitConstraint(const std::string& type,
                            const Constraint* ct) override {
    c_ = FastIlsTcCt();
    c_.type = type;
    some_ = false;
    disjunctive_ = dynamic_cast<const DisjunctiveConstraint*>(ct);
    FastIlsUcCollector::BeginVisitConstraint(type, ct);
  }
  void EndVisitConstraint(const std::string& type, const Constraint* ct) override {
    const size_t before = raw_->user.size();
    FastIlsUcCollector::EndVisitConstraint(type, ct);
    if (!some_ || raw_->user.size() == before) return;
    c_.ok &= raw_->user.back().ok;  // arguments not known below
    c_.text = raw_->user.back().text.substr(0, 120);
    raw_->user.pop_back();
    cts_->push_back(std::move(c_));
  }
  void VisitIntegerArgument(const std::string& name, int64_t value) override {
    if (name == kRelationArgument) {
      c_.relation = static_cast<int>(value);
      return;
    }
    FastIlsUcCollector::VisitIntegerArgument(name, value);
  }
  void VisitIntegerArrayArgument(const std::string& name,
                                 const std::vector<int64_t>& v) override {
    if (name == kDemandsArgument) {
      c_.demands = v;
      return;
    }
    FastIlsUcCollector::VisitIntegerArrayArgument(name, v);
  }
  void VisitIntegerExpressionArgument(const std::string& name,
                                      IntExpr* e) override {
    if (name == kCapacityArgument) {
      c_.ok &= e->Bound();
      c_.cap = e->Min();
    } else if (name == kFastIlsTcLinkStart) {
      c_.start = e;
    } else if (name == kFastIlsTcLinkPerformed) {
      c_.performed = e;
    } else {
      FastIlsUcCollector::VisitIntegerExpressionArgument(name, e);
    }
  }
  void VisitIntervalArgument(const std::string& name, IntervalVar* iv) override {
    some_ = true;
    (name == kLeftArgument ? c_.left : name == kRightArgument ? c_.right : c_.iv) = iv;
  }
  void VisitIntervalArrayArgument(const std::string&,
                                  const std::vector<IntervalVar*>& ivs) override {
    some_ = true;
    c_.ivs = ivs;
    // Times between two intervals: told by no visitor.
    for (int a = 0; disjunctive_ != nullptr && a < static_cast<int>(ivs.size()); ++a) {
      for (int b = 0; b < static_cast<int>(ivs.size()); ++b) {
        c_.ok &= a == b || const_cast<DisjunctiveConstraint*>(disjunctive_)
                                   ->TransitionTime(a, b) == 0;
      }
    }
  }
  void VisitSequenceArgument(const std::string&, SequenceVar*) override {
    some_ = true;
    c_.ok = false;
  }

  // Long to write: only written if it is told to someone (FastIlsTcText). The
  // parser needs that of MemberCt, see there.
  std::string Text(const Constraint* ct) const override {
    if (s.type == kMember || s.type == kNotMember) return ct->DebugString();
    return absl::StrCat("\x01", absl::Hex(reinterpret_cast<uintptr_t>(ct), absl::kZeroPad16));
  }

 private:
  FastIlsUcRaw* const raw_;
  std::vector<FastIlsTcCt>* const cts_;
  FastIlsTcCt c_;
  const DisjunctiveConstraint* disjunctive_ = nullptr;
  bool some_ = false;  // has interval arguments
};

}  // namespace
