// Fragment of routing_ils.cc (textual include): [d25a] strict mode of the fast
// path and the reason why the last solve did not use it. Kept outside
// RoutingModel (no change of its layout), one entry per model, erased by
// ~RoutingModel (FastIlsForget). FastIlsWhy (routing_ils_fast_sub_model.inc)
// records the refusals in FastIlsLastWhy.
namespace {

struct FastIlsRx;  // [d25g] routing_ils_fast_rx_data.inc
struct FastIlsModelState {
  bool strict = false;      // SetIlsFastPathStrict
  bool auto_solve = false;  // inside SolveWithIlsFastPath
  bool accepted = false;    // FastIlsIsApplicable already true (auto_solve)
  std::shared_ptr<const FastIlsRx> rx;  // [d25g] taken by the exact routes path
  bool rx_first_refused = false;        // [d25g] first solution of CP not usable
  // [d25m] End of the search of a first solution by SolveFromAssignmentWith-
  // IteratedLocalSearch (set by SolveWithIlsFastPath only).
  absl::Time first_deadline = absl::InfiniteFuture();
  bool memo = false;  // [d25m] a FastIlsArcMemo is alive
  FastIlsFailure failure = FastIlsFailure::kNone;
  std::string reason;
};

struct FastIlsStateRegistry {
  std::mutex mutex;
  std::unordered_map<const RoutingModel*, FastIlsModelState> states;
};

FastIlsStateRegistry& GetFastIlsStateRegistry() {
  static FastIlsStateRegistry* const registry = new FastIlsStateRegistry;
  return *registry;
}

// References to the entries stay valid until FastIlsForget (node based map); a
// model is solved by one thread at a time.
FastIlsModelState& FastIlsState(const RoutingModel* model) {
  FastIlsStateRegistry& registry = GetFastIlsStateRegistry();
  std::lock_guard<std::mutex> lock(registry.mutex);
  return registry.states[model];
}

// Last refusal recorded in this thread since the last FastIlsTakeWhy.
std::string& FastIlsLastWhy() {
  thread_local std::string why;
  return why;
}

std::string FastIlsTakeWhy() {
  std::string why;
  why.swap(FastIlsLastWhy());
  return why;
}

// Refusals not reported through FastIlsWhy: `what`, followed by `why` or else
// by the detail recorded so far.
void FastIlsNote(const char* what, const char* why = nullptr) {
  const std::string detail = why != nullptr ? why : FastIlsTakeWhy();
  FastIlsLastWhy() = detail.empty() ? what : absl::StrCat(what, ": ", detail);
}

bool FastIlsEnvStrict() {
  const char* const env = std::getenv("ORT_ILS_FAST_STRICT");
  return env != nullptr && env[0] != '\0' && std::strcmp(env, "0") != 0;
}

}  // namespace

void FastIlsForget(const RoutingModel* model) {
  FastIlsStateRegistry& registry = GetFastIlsStateRegistry();
  std::lock_guard<std::mutex> lock(registry.mutex);
  registry.states.erase(model);
}

bool FastIlsStrict(const RoutingModel& model) {
  return model.ils_fast_path_ &&
         (FastIlsState(&model).strict || FastIlsEnvStrict());
}

bool FastIlsNoFallback(const RoutingModel& model) {
  return FastIlsState(&model).auto_solve || FastIlsStrict(model);
}

absl::Duration FastIlsFirstTime(const RoutingModel& model, absl::Duration limit) {
  const absl::Duration left = FastIlsState(&model).first_deadline - absl::Now();
  return std::clamp(left, absl::ZeroDuration(), limit);
}

void FastIlsSetReason(const RoutingModel& model, FastIlsFailure failure,
                      const std::string& reason) {
  FastIlsModelState& state = FastIlsState(&model);
  state.failure = failure;
  state.reason = reason;
  if (!reason.empty() && std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: %s\n", reason.c_str());
  }
}

bool FastIlsGate(const RoutingModel& model) {
  FastIlsModelState& state = FastIlsState(&model);
  state.failure = FastIlsFailure::kNone;
  state.reason.clear();
  if (state.auto_solve && state.accepted) return true;
  FastIlsTakeWhy();
  state.accepted = FastIlsIsApplicable(model);
  const std::string why = FastIlsTakeWhy();
  if (!state.accepted) {
    FastIlsSetReason(model, FastIlsFailure::kRefused,
                     absl::StrCat("model refused by the fast path: ",
                                  why.empty() ? "unspecified" : why));
  }
  return state.accepted;
}

void FastIlsRunFail(const RoutingModel& model, const char* what,
                    FastIlsFailure failure = FastIlsFailure::kRefused) {
  const std::string why = FastIlsTakeWhy();
  FastIlsSetReason(model, failure,
                   why.empty() ? std::string(what)
                               : absl::StrCat(what, ": ", why));
}

void RoutingModel::SetIlsFastPathStrict(bool strict) {
  FastIlsState(this).strict = strict;
  if (strict) ils_fast_path_ = true;
}

bool RoutingModel::ils_fast_path_strict() const { return FastIlsStrict(*this); }

std::string RoutingModel::ils_fast_path_reason() const {
  return ils_fast_path_ ? FastIlsState(this).reason : "fast path not enabled";
}
