// The order in which orders are put back into the routes, by chance one of several.
#ifndef TC_ORDER_H_
#define TC_ORDER_H_

#include <algorithm>
#include <cstdint>
#include <vector>

#include "tc_prep.h"
#include "tc_scan.h"

namespace operations_research::ils_tc {

class TcOrderSort {
 public:
  explicit TcOrderSort(const TcPrep& prep) : p_(prep) {}

  void operator()(TcRng* rng, std::vector<int>* x) {
    keys_.resize(p_.N);
    const int how = rng->Int(14);
    for (const int o : *x) {
      keys_[o] = how < 4    ? static_cast<int64_t>(rng->Next() >> 2)
                 : how < 8  ? -p_.size[o]
                 : how < 10 ? -p_.far[o]
                 : how < 11 ? p_.far[o]
                 : how < 13 ? p_.tight[o]
                            : -p_.miss[o];
    }
    std::stable_sort(x->begin(), x->end(),
                     [&](int a, int b) { return keys_[a] < keys_[b]; });
  }

 private:
  const TcPrep& p_;
  std::vector<int64_t> keys_;  // [order]
};

}  // namespace operations_research::ils_tc

#endif  // TC_ORDER_H_
