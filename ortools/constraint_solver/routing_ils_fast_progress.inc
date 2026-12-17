// Fragment of routing_ils.cc (textual include): [dot13] progress callbacks of
// the fast path, kept outside RoutingModel (no change of its layout, hence of
// the library ABI): one callback per model, erased by ~RoutingModel.
namespace {

struct FastIlsProgressRegistry {
  std::mutex mutex;
  std::unordered_map<const RoutingModel*, FastIlsProgressCallback> callbacks;
};

FastIlsProgressRegistry& GetFastIlsProgressRegistry() {
  static FastIlsProgressRegistry* const registry = new FastIlsProgressRegistry;
  return *registry;
}

}  // namespace

void SetIlsFastProgressCallback(const RoutingModel* model,
                                FastIlsProgressCallback callback) {
  FastIlsProgressRegistry& registry = GetFastIlsProgressRegistry();
  std::lock_guard<std::mutex> lock(registry.mutex);
  if (callback) {
    registry.callbacks[model] = std::move(callback);
  } else {
    registry.callbacks.erase(model);
  }
}

FastIlsProgressCallback GetIlsFastProgressCallback(const RoutingModel* model) {
  FastIlsProgressRegistry& registry = GetFastIlsProgressRegistry();
  std::lock_guard<std::mutex> lock(registry.mutex);
  const auto it = registry.callbacks.find(model);
  return it == registry.callbacks.end() ? nullptr : it->second;
}
