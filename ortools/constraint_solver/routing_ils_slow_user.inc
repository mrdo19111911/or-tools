// Fragment of routing_ils.cc (textual include): [d25i] whether the solver holds
// constraints that RoutingModel did not post (routing_ils_fast_uc_own.inc).
bool FastIlsHasUserConstraints(const RoutingModel& model) {
  const int all = model.solver()->constraints();
  FastIlsOwnRegistry& registry = FastIlsOwn();
  std::lock_guard<std::mutex> lock(registry.mu);
  const auto it = registry.map.find(&model);
  if (it == registry.map.end()) return all > 0;
  int own = 0;
  for (const auto& [begin, end] : it->second.own) own += end - begin;
  return all > own;
}
