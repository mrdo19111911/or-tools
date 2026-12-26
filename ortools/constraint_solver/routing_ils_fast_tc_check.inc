// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the final plan
// against the model itself, not against what was read from it: callbacks,
// constraints one by one (FastIlsTcSource) and domains of the variables as they
// are now. No propagation. CP does not see the solutions of these models, so a
// rule read wrongly must be caught here.
namespace {

class FastIlsTcAudit {
 public:
  FastIlsTcAudit(const FastIlsTc& m, const FastIlsTcPlan& p)
      : m_(m), p_(p), model_(m.model) {}

  // Empty: every rule holds; *cost: objective of the model.
  std::string Run(int64_t* cost) {
    *cost = 0;
    if (Routes(cost) && Dimensions() && Choices(cost) && Rules() && Intervals() &&
        !model_.CostVar()->Contains(*cost)) {
      Bad("domain of CostVar()");
    }
    return error_;
  }

 private:
  bool Bad(const std::string& what) {
    error_ = "the plan breaks the model: " + FastIlsTcText(what);
    return false;
  }
  bool Served(int64_t i) const { return p_.vehicle[i] >= 0; }

  bool Routes(int64_t* sum) {
    const std::vector<int64_t>& t = p_.cumul[m_.time_dim];
    rank_.assign(model_.Size(), -1);
    for (int v = 0; v < model_.vehicles(); ++v) {
      const bool used = !p_.routes[v].empty();
      if (!model_.ActiveVehicleVar(v)->Contains(used) ||
          !model_.VehicleRouteConsideredVar(v)->Contains(used) ||
          !model_.NextVar(model_.Start(v))->Contains(p_.next[model_.Start(v)])) {
        return Bad(absl::StrCat("use of vehicle ", v));
      }
      if (!Break(v)) return false;  // of an unused vehicle too
      if (!used) continue;
      int rank = 0;
      for (int64_t i = model_.Start(v); !model_.IsEnd(i); i = p_.next[i]) {
        rank_[i] = rank++;
        *sum = CapAdd(*sum, FastIlsTcCost(m_, v, i, p_.next[i]));
        if (!model_.IsStart(i) && !FastIlsVehicleAllowed(model_, v, i)) {
          return Bad("vehicle of " + FastIlsTcName(m_, i));
        }
        if (!model_.NextVar(i)->Contains(p_.next[i])) return Bad("NextVar domain");
      }
      const int64_t end = model_.End(v);
      *sum = CapAdd(*sum, model_.GetFixedCostOfVehicle(v));
      *sum = CapAdd(*sum, CapProd(m_.time->GetSpanCostCoefficientForVehicle(v),
                                  t[end] - t[model_.Start(v)]));
      if (m_.time->HasCumulVarSoftUpperBound(end)) {
        const int64_t late = t[end] - m_.time->GetCumulVarSoftUpperBound(end);
        *sum = CapAdd(*sum, CapProd(std::max<int64_t>(late, 0),
                                    m_.time->GetCumulVarSoftUpperBoundCoefficient(end)));
      }
    }
    return true;
  }

  bool Break(int v) {
    if (!m_.time->HasBreakConstraints() || m_.time->GetBreakIntervalsOfVehicle(v).empty()) {
      return true;
    }
    const std::vector<int64_t>& t = p_.cumul[m_.time_dim];
    const auto& pre = model_.TransitCallback(m_.time->GetPreTravelEvaluatorOfVehicle(v));
    for (const IntervalVar* const b : m_.time->GetBreakIntervalsOfVehicle(v)) {
      const int64_t from = p_.brk[v], to = from + b->DurationMin();
      if (from == to) {  // no length: only not within a work
        for (int64_t i = model_.Start(v); !model_.IsEnd(i); i = p_.next[i]) {
          if (t[i] < from && from < t[i] + pre(i, p_.next[i])) return Bad("break in a work");
        }
        continue;
      }
      for (int64_t i = model_.Start(v); !model_.IsEnd(i); i = p_.next[i]) {
        const int64_t j = p_.next[i];
        if (to <= t[i] || from >= t[j]) continue;
        if (from < t[i] + pre(i, j) || to > t[j] ||
            t[j] - t[i] < FastIlsTcWay(m_, v, i, j) + (to - from)) {
          return Bad(absl::StrCat("break of vehicle ", v));
        }
      }
    }
    return true;
  }

  // Visits that a rule orders if they are on one route.
  bool Order() {
    const auto& graph = m_.time->GetPathPrecedenceGraph();
    for (const auto tail : graph.AllNodes()) {
      for (const auto head : graph[tail]) {
        if (tail >= model_.Size() || head >= model_.Size()) return Bad("order on a route");
        if (Served(tail) && p_.vehicle[tail] == p_.vehicle[head] && rank_[tail] > rank_[head]) {
          return Bad("order on a route");
        }
      }
    }
    return true;
  }

  bool Dimensions() {
    if (!Order()) return false;
    const auto& dims = model_.GetDimensions();
    for (size_t k = 0; k < dims.size(); ++k) {
      const std::vector<int64_t>& c = p_.cumul[k];
      const std::string bad = "dimension " + dims[k]->name();
      for (int64_t i = 0; i < static_cast<int64_t>(c.size()); ++i) {
        const int64_t v = p_.vehicle[i];
        if (v < 0) continue;
        if (!dims[k]->CumulVar(i)->Contains(c[i])) return Bad(bad + ", domain");
        for (const ClosedInterval& x : dims[k]->forbidden_intervals()[i]) {
          if (x.start <= c[i] && c[i] <= x.end) return Bad(bad + ", forbidden");
        }
        if (c[i] > dims[k]->vehicle_capacities()[v]) return Bad(bad + ", capacity");
        if (model_.IsEnd(i)) continue;
        const int64_t j = p_.next[i];
        const int64_t slack = c[j] - c[i] - dims[k]->GetTransitValue(i, j, v);
        if (!dims[k]->SlackVar(i)->Contains(slack)) return Bad(bad + ", transit");
        if (!dims[k]->TransitVar(i)->Contains(c[j] - c[i]) ||
            !dims[k]->FixedTransitVar(i)->Contains(c[j] - c[i] - slack)) {
          return Bad(bad + ", domain of a transit");
        }
      }
      for (int v = 0; v < model_.vehicles(); ++v) {
        if (c[model_.End(v)] - c[model_.Start(v)] > dims[k]->GetSpanUpperBoundForVehicle(v)) {
          return Bad(bad + ", span");
        }
      }
      for (const auto& x : dims[k]->GetNodePrecedences()) {
        if (Served(x.first_node) && Served(x.second_node) &&
            c[x.second_node] < CapAdd(c[x.first_node], x.offset)) {
          return Bad(bad + ", precedence");
        }
      }
    }
    return true;
  }

  // Disjunctions, pairs, groups of the same vehicle or activity.
  bool Choices(int64_t* sum) {
    for (RoutingDisjunctionIndex d(0); d < model_.GetNumberOfDisjunctions(); ++d) {
      const std::vector<int64_t>& set = model_.GetDisjunctionNodeIndices(d);
      const int64_t count = absl::c_count_if(set, [this](int64_t i) { return Served(i); });
      const int64_t left = model_.GetDisjunctionMaxCardinality(d) - count;
      const int64_t penalty = model_.GetDisjunctionPenalty(d);
      if (left < 0 || (left > 0 && penalty < 0)) return Bad("disjunction");
      *sum = CapAdd(*sum, CapProd(left, penalty));
    }
    for (int64_t i = 0; i < model_.Size(); ++i) {  // those never served too
      if (m_.role[i].order < 0) continue;
      if (!model_.ActiveVar(i)->Contains(Served(i)) ||
          !model_.VehicleVar(i)->Contains(p_.vehicle[i]) ||
          !model_.NextVar(i)->Contains(p_.next[i])) {
        return Bad("domains of " + FastIlsTcName(m_, i));
      }
      for (const int k : model_.GetSameVehicleIndicesOfIndex(i)) {
        if (p_.vehicle[k] != p_.vehicle[i]) return Bad("same vehicle");
      }
      for (const int k : model_.GetSameActivityIndicesOfIndex(i)) {
        if (Served(k) != Served(i)) return Bad("same activity");
      }
    }
    for (const PickupDeliveryPair& x : model_.GetPickupAndDeliveryPairs()) {
      const auto one = [this](const std::vector<int64_t>& set) {
        const auto it = absl::c_find_if(set, [this](int64_t i) { return Served(i); });
        return it == set.end() ? int64_t{-1} : *it;
      };
      const int64_t p = one(x.pickup_alternatives), d = one(x.delivery_alternatives);
      if ((p < 0) != (d < 0)) return Bad("half of a pair");
      if (p >= 0 && (p_.vehicle[p] != p_.vehicle[d] || rank_[p] > rank_[d])) {
        return Bad("order of a pair");
      }
    }
    return true;
  }

  bool Rules() {
    bool unknown = false;
    const std::string broken = m_.source->Broken(p_, &unknown);
    if (unknown) return Bad("constraint that cannot be evaluated");
    return broken.empty() || Bad(broken);
  }

  bool Intervals() {
    FastIlsTcIntervalAudit audit(m_, p_);
    return audit.Run() || Bad(audit.error());
  }

  const FastIlsTc& m_;
  const FastIlsTcPlan& p_;
  const RoutingModel& model_;
  std::vector<int64_t> rank_;
  std::string error_;
};

}  // namespace
