// Fragment of routing_ils.cc (textual include): [d25c] + [d25d] equalities
// between two cumuls, read by the parser of the user constraints. Replaces
// routing_ils_fast_cq_links.inc of [d25d], same interface. Included before
// routing_ils_fast_reload_model.inc; the reader is in uc_claim_cq.inc.
namespace {

// CumulVar(dimension da, index ia) == CumulVar(dimension db, index ib) + offset.
struct FastIlsCumulLink {
  int da = 0, db = 0;  // positions in RoutingModel::GetDimensions()
  int64_t ia = 0, ib = 0;
  int64_t offset = 0;
};

std::vector<FastIlsCumulLink> FastIlsCumulLinks(const RoutingModel& model);

// FastIlsReloadWhy while the reload checks are only asked for their opinion
// (FastIlsCqReload): the reason is kept, nothing printed.
thread_local bool fastils_reload_quiet = false;
thread_local const char* fastils_reload_reason = "";

}  // namespace
