// Fragment of routing_ils.cc (textual include, before routing_ils_fast_data.inc;
// no RoutingModel, also used by ort_cpp/bench): [dot20] data of the
// disjunctions the plain optional visits do not cover, and of the
// same-activity groups (field FastIlsData::dj).
// - "Multi" disjunctions (FastIlsDisjIsMulti): several indices, a max
//   cardinality other than 1, or an index in several disjunctions. Semantics
//   (RoutingModel::CreateDisjunction, routing.cc): with n = number of active
//   members, n <= card always; penalty < 0: n == card (mandatory); else cost
//   pen x (n != card) (PENALIZE_ONCE, or card == 1) or pen x (card - n)
//   (PENALIZE_PER_INACTIVE). Their members have penalty[c] = 0 in the data
//   (-1 if forced active): the disjunction cost is kept apart (Cost).
// - Same-activity groups (RoutingModel::GetSameActivityIndicesOfIndex, e.g.
//   AddSameActivityGroup): all members served or all left out; a member keeps
//   its own (single-index disjunction) penalty.
namespace {

struct FastIlsDisj {
  // Multi disjunctions g: local members mem[first[g] .. first[g + 1]),
  // card[g], pen[g] (< 0: mandatory), once[g] (PENALIZE_ONCE or card 1).
  std::vector<int> first, mem;
  std::vector<int64_t> card, pen;
  std::vector<char> once;
  // Per local node c: its multi disjunctions of[ofirst[c] .. ofirst[c + 1])
  // (empty vectors when there is no multi disjunction).
  std::vector<int> ofirst, of;
  // Same-activity groups (size >= 2, optional members): sa[c] = 1 + group
  // (0: none), members sa_mem[sa_first[g] .. sa_first[g + 1]).
  std::vector<int> sa, sa_first, sa_mem;

  int Num() const { return first.empty() ? 0 : static_cast<int>(first.size()) - 1; }
  bool Multi() const { return Num() > 0; }
  bool Any() const { return Multi() || !sa_first.empty(); }
  bool IsMultiNode(int c) const {
    return !ofirst.empty() && ofirst[c] != ofirst[c + 1];
  }
  // Cost of disjunction g with n active members.
  int64_t Cost(int g, int64_t n) const {
    if (pen[g] < 0 || n >= card[g]) return 0;
    return once[g] ? pen[g] : pen[g] * (card[g] - n);
  }
  // Fills ofirst / of from first / mem (m: number of local customers).
  void Index(int m) {
    ofirst.assign(m + 2, 0);
    of.clear();
    if (!Multi()) {
      ofirst.clear();
      return;
    }
    for (const int c : mem) ++ofirst[c + 1];
    for (int c = 0; c <= m; ++c) ofirst[c + 1] += ofirst[c];
    of.resize(mem.size());
    std::vector<int> at(ofirst.begin(), ofirst.end() - 1);
    for (int g = 0; g < Num(); ++g) {
      for (int k = first[g]; k < first[g + 1]; ++k) of[at[mem[k]]++] = g;
    }
  }
};

}  // namespace
