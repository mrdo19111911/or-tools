// One run of the search, from the first plan to the last.
#ifndef TC_RUN_H_
#define TC_RUN_H_

#include <algorithm>
#include <memory>

#include "tc_convert.h"
#include "tc_race.h"

namespace operations_research::ils_tc {

class TcRun : public TcRace {
 public:
  using TcRace::TcRace;

  void Start(const TcSolution* start) {
    if (start != nullptr && !TcImport(*start, search_.get())) {
      search_ = std::make_unique<TcSearch>(p_, par_.seed);
      search_->place.hubs = par_.use_hubs;
      start = nullptr;
    }
    search_->Construct([this] { return Late(); });
    Keep();
  }

  bool Complete() const { return best_.absent.empty(); }
  bool BestUsesHub() const { return NeedHubs(best_) || UsesHub(best_); }
  // The best plan with its true cost and times.
  const TcPlan& Finish() {
    if (timed_) {
      older_.push_back(best_);
      best_ = final_.End(search_.get(), &older_,
                         [this] { return asked_ || Seconds() >= par_.seconds; });
    }
    return best_;
  }
};

}  // namespace operations_research::ils_tc

#endif  // TC_RUN_H_
