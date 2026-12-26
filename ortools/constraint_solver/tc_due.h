// Doors and floors at which something has changed, and when.
#ifndef TC_DUE_H_
#define TC_DUE_H_

#include <algorithm>
#include <cstdint>
#include <vector>

namespace operations_research::ils_tc {

class TcDue {
 public:
  explicit TcDue(size_t groups) : lo(groups, 0), hi(groups, 0), due_(groups, 0) {}

  int size() const { return due_.size(); }
  // Something changed in group i between `from` and `to`.
  void Add(int i, int64_t from, int64_t to) {
    if (!due_[i]) {
      due_[i] = 1, lo[i] = from, hi[i] = to;
    } else {
      lo[i] = std::min(lo[i], from), hi[i] = std::max(hi[i], to);
    }
  }
  // A group to look at, no longer due; -1: none.
  int Next() {
    const auto it = std::find(due_.begin(), due_.end(), 1);
    if (it == due_.end()) return -1;
    *it = 0;
    return it - due_.begin();
  }
  void Clear() { std::fill(due_.begin(), due_.end(), 0); }

  std::vector<int64_t> lo, hi;  // [group] if due

 private:
  std::vector<uint8_t> due_;
};

}  // namespace operations_research::ils_tc

#endif  // TC_DUE_H_
