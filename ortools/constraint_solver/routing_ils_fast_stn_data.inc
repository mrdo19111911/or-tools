// Fragment of routing_ils.cc (textual include), [c21]: data of the time
// bounds inside pickup-delivery pairs. Included before
// routing_ils_fast_data.inc (FastIlsData::stn). No model dependency.
namespace {

// Pickup-to-delivery limits (RoutingDimension::
// SetPickupToDeliveryLimitFunctionForPair) and node precedences between the
// two visits of a pair (RoutingDimension::AddNodePrecedence) on the time
// dimension, as lo <= t(delivery) - t(pickup) <= hi on the visit start times
// (cumuls; waiting is free, see routing_ils_fast_pdlimit.inc). Set at the
// delivery; -/+kFastIlsStnInf when absent. Bounds implied by the time windows
// are dropped (routing_ils_fast_pdlimit_build.inc), so `on` marks only the
// pairs whose bounds can bind.
constexpr int64_t kFastIlsStnInf = std::numeric_limits<int64_t>::max() / 4;

struct FastIlsStnData {
  bool has = false;             // some pair has a binding bound
  std::vector<char> on;         // per node (both visits of a bounded pair)
  std::vector<int64_t> lo, hi;  // per node, used at the delivery
  // Some window was narrowed for a precedence across routes
  // (FastIlsNarrowPrec): the loaded routes may break it (StnFilterLoad).
  bool narrow = false;
};

}  // namespace
