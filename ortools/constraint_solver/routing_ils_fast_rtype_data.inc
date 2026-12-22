// Fragment of routing_ils.cc (textual include): [d23a] FastIlsRtData, the
// visit types of a model whose rules the old masks (FastIlsTypeMasks) do not
// take: type requirements (when adding, when removing, same vehicle),
// temporal incompatibilities of any policy, a type incompatible with itself,
// more than 64 types. Filled by FastIlsRtTables (routing_ils_fast_rtype_
// model.inc) and FastIlsBuildRt (routing_ils_fast_rtype_build.inc); used by
// the search (routing_ils_fast_rtype_check.inc, routing_ils_fast_rtype_sel.inc).
//
// Semantics (TypeRegulationsChecker, routing.cc): see rtype_check.inc.
// Types are the model's own ids (0..nt-1); a set of types is a bitset of w
// 64-bit words.
namespace {

// Policies, as RoutingModel::VisitTypePolicy.
constexpr uint8_t kRtAdded = 0;    // TYPE_ADDED_TO_VEHICLE
constexpr uint8_t kRtRemoved = 1;  // ADDED_TYPE_REMOVED_FROM_VEHICLE
constexpr uint8_t kRtUpTo = 2;     // TYPE_ON_VEHICLE_UP_TO_VISIT
constexpr uint8_t kRtSimul = 3;    // TYPE_SIMULTANEOUSLY_ADDED_AND_REMOVED
// Largest number of visit types taken (bitsets of the tables: nt * w words).
constexpr int kFastIlsRtMaxTypes = 4096;

// Alternatives of one kind (when adding / when removing / same vehicle): the
// sets of type t are sets[beg[t] .. beg[t+1]), each of w words in bits.
struct FastIlsRtAlts {
  std::vector<int> beg;        // nt + 1
  std::vector<uint64_t> bits;  // number of sets * w
  int Begin(int t) const { return beg[t]; }
  int End(int t) const { return beg[t + 1]; }
  const uint64_t* Set(int j, int w) const {
    return bits.data() + static_cast<size_t>(j) * w;
  }
};

struct FastIlsRtData {
  bool on = false;
  int nt = 0;  // number of types
  int w = 0;   // words per bitset
  // Per local node (0 = depot): type (-1: none) and policy.
  std::vector<int> type;
  std::vector<uint8_t> pol;
  // Per type: hard incompatibilities (symmetric closure: the rule of
  // TypeRegulationsFilter), temporal ones (as given), nt * w words each.
  std::vector<uint64_t> hard;
  std::vector<uint64_t> temp;
  std::vector<char> self_hard;  // per type: t in hard(t)
  FastIlsRtAlts add, rem, sv;
  // Per type: insertion order level (0: no requirement; providers first).
  std::vector<int> level;
  const uint64_t* Hard(int t) const {
    return hard.data() + static_cast<size_t>(t) * w;
  }
  const uint64_t* Temp(int t) const {
    return temp.data() + static_cast<size_t>(t) * w;
  }
};

inline bool FastIlsRtBit(const uint64_t* b, int t) {
  return (b[t >> 6] >> (t & 63)) & 1;
}
inline void FastIlsRtSet(uint64_t* b, int t) {
  b[t >> 6] |= uint64_t{1} << (t & 63);
}
inline void FastIlsRtClr(uint64_t* b, int t) {
  b[t >> 6] &= ~(uint64_t{1} << (t & 63));
}
inline bool FastIlsRtMeets(const uint64_t* a, const uint64_t* b, int w) {
  for (int k = 0; k < w; ++k) {
    if ((a[k] & b[k]) != 0) return true;
  }
  return false;
}
// a & b has exactly one bit, and it is t.
inline bool FastIlsRtOnly(const uint64_t* a, const uint64_t* b, int w,
                          int t) {
  for (int k = 0; k < w; ++k) {
    const uint64_t x = a[k] & b[k];
    const uint64_t want = k == (t >> 6) ? uint64_t{1} << (t & 63) : 0;
    if (x != want) return false;
  }
  return true;
}

}  // namespace
