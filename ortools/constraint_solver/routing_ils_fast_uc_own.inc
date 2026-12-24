// Fragment of routing_ils.cc (textual include): [d25c] which constraints of the
// solver were posted by RoutingModel itself (FastIlsOwnScope, routing_ils.h).
// The scopes are opened in routing.cc around every place where the model posts
// constraints; everything else in the solver belongs to the user. Kept outside
// RoutingModel (its layout does not change), erased by ~RoutingModel.
namespace {

struct FastIlsUcRaw;    // routing_ils_fast_uc_ast.inc
struct FastIlsUcModel;  // routing_ils_fast_uc_parse.inc

struct FastIlsOwnEntry {
  std::vector<std::pair<int, int>> own;       // [begin, end) constraint ranks
  std::vector<int> silent;                    // ranks whose Accept is empty
  std::shared_ptr<const FastIlsUcRaw> raw;    // shapes of the user constraints
  int raw_count = -1;                         // solver->constraints() of raw
  std::shared_ptr<const FastIlsUcModel> uc;   // last FastIlsUcPrepare
};

struct FastIlsOwnRegistry {
  std::mutex mu;
  std::unordered_map<const RoutingModel*, FastIlsOwnEntry> map;
};

FastIlsOwnRegistry& FastIlsOwn() {
  static FastIlsOwnRegistry* const registry = new FastIlsOwnRegistry;
  return *registry;
}

}  // namespace

FastIlsOwnScope::FastIlsOwnScope(const RoutingModel* model)
    : model_(model), begin_(model->solver()->constraints()) {}

FastIlsOwnScope::~FastIlsOwnScope() {
  const int end = model_->solver()->constraints();
  if (end <= begin_) return;
  FastIlsOwnRegistry& registry = FastIlsOwn();
  std::lock_guard<std::mutex> lock(registry.mu);
  auto& own = registry.map[model_].own;
  // [d25m] Scopes may be nested, the inner one ends first: the ranges are kept
  // disjoint.
  while (!own.empty() && own.back().first >= begin_) own.pop_back();
  if (!own.empty() && own.back().second >= begin_) {
    own.back().second = end;
  } else {
    own.push_back({begin_, end});
  }
}

void FastIlsOwnForget(const RoutingModel* model) {
  FastIlsOwnRegistry& registry = FastIlsOwn();
  std::lock_guard<std::mutex> lock(registry.mu);
  registry.map.erase(model);
}

void FastIlsOwnSilent(const RoutingModel* model) {
  FastIlsOwnRegistry& registry = FastIlsOwn();
  std::lock_guard<std::mutex> lock(registry.mu);
  registry.map[model].silent.push_back(model->solver()->constraints() - 1);
}
