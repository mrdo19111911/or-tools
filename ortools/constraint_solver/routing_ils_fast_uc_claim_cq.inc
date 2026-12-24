// Fragment of routing_ils.cc (textual include): [d25c] + [d25d] the user
// constraints that the range dimensions of [d25d] enforce (FastIlsCqClaims).
// Replaces routing_ils_fast_uc_claim.inc. Both sides read the same parsed
// constraints, so a constraint is either claimed here or left to FastIlsUcOk.
namespace {

// Kept constraint t as "cumul == cumul + offset"; false: another shape.
bool FastIlsUcLinkOf(const FastIlsUcModel& uc, int t, FastIlsCumulLink* l) {
  const FastIlsUcNode *a = nullptr, *b = nullptr;
  FastIlsUcRange in;
  if (!FastIlsUcDiff(uc, t, &a, &b, &in) || a->op != kUcCum || b->op != kUcCum ||
      in.lo != in.hi) {
    return false;
  }
  *l = {a->dim, b->dim, a->a, b->a, in.lo};
  return true;
}

// An equality with a fixed cumul is not listed: the reader has already moved
// it into the domain of the other cumul.
std::vector<FastIlsCumulLink> FastIlsCumulLinks(const RoutingModel& model) {
  std::vector<FastIlsCumulLink> links;
  auto uc = FastIlsUcGet(model);
  if (uc == nullptr) {
    FastIlsUcPrepare(model);
    uc = FastIlsUcGet(model);
  }
  for (int t = 0; t < static_cast<int>(uc->tops.size()); ++t) {
    FastIlsCumulLink l;
    if (FastIlsUcLinkOf(*uc, t, &l)) links.push_back(l);
  }
  return links;
}

bool FastIlsUcClaimed(const RoutingModel& model, const FastIlsUcModel& uc, int t,
                      const FastIlsDimensions* dims) {
  FastIlsCumulLink l;
  if (!FastIlsUcLinkOf(uc, t, &l) || !FastIlsCqClaims(model, l)) return false;
  if (dims == nullptr) return true;  // FastIlsUcOk has checked the dimensions
  for (const int d : {l.da, l.db}) {
    if (std::find(dims->rg.begin(), dims->rg.end(), model.GetDimensions()[d]) ==
        dims->rg.end()) {
      return false;
    }
  }
  return true;
}

}  // namespace
