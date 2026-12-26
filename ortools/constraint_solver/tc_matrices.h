// The arcs of TcData for the inner loops: one square matrix per kind of vehicle,
// with its start and end points as further locations.
#ifndef TC_MATRICES_H_
#define TC_MATRICES_H_

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "tc_data.h"

namespace operations_research::ils_tc {

constexpr int64_t kTcInf = int64_t{1} << 60;

struct TcMatrices {
  const TcData* d;
  int L, V, K;  // locations, vehicles, types
  int W;  // locations + start points + end points: side of the matrices below
  // Matrices W * W per vehicle; vehicles with equal content share them. The
  // costs hold the pay by the hour (TcVehicle::time_cost) of the arc. Rows
  // L.. are start points, the columns after them end points.
  std::vector<const int32_t*> cost, time;
  // The same transposed: [to * W + from]. The scan asks for all arcs into one
  // location, which are then side by side.
  std::vector<const int32_t*> cost_in, time_in;
  std::vector<int> start_loc, end_loc;  // expanded indices
  std::vector<int> vtype;
  std::vector<std::unique_ptr<std::vector<int32_t>>> pool;

  explicit TcMatrices(const TcData& data)
      : d(&data), L(data.num_locs), V(data.vehicles.size()), K(data.types.size()) {
    // Start and end points are numbered within each type.
    std::vector<Points> st(K), en(K);
    std::vector<int> si(V), ei(V);
    vtype.resize(V);
    size_t ns = 0, ne = 0;
    for (int v = 0; v < V; ++v) {
      const TcVehicle& x = d->vehicles[v];
      const int k = vtype[v] = x.type;
      si[v] = st[k].try_emplace({x.first_cost, x.first_time}, st[k].size())
                  .first->second;
      ei[v] = en[k].try_emplace({x.last_cost, x.last_time}, en[k].size())
                  .first->second;
      ns = std::max(ns, st[k].size()), ne = std::max(ne, en[k].size());
    }
    W = L + static_cast<int>(ns + ne);
    std::map<std::pair<int, int64_t>, std::array<const int32_t*, 4>> made;
    for (int v = 0; v < V; ++v) {
      const int k = vtype[v];
      const int64_t pay = d->vehicles[v].time_cost;
      const auto [it, fresh] = made.try_emplace({k, pay});
      auto& [tc, tt, ci, ti] = it->second;
      for (const bool is_time : {false, true}) {
        if (!fresh) break;
        auto m = Expanded(k, is_time, pay, ns, st[k], en[k]);
        auto in = std::make_unique<std::vector<int32_t>>(m->size());
        for (size_t i = 0; i < static_cast<size_t>(W); ++i) {
          for (size_t j = 0; j < static_cast<size_t>(W); ++j) {
            (*in)[j * W + i] = (*m)[i * W + j];
          }
        }
        (is_time ? tt : tc) = Share(std::move(m));
        (is_time ? ti : ci) = Share(std::move(in));
      }
      cost.push_back(tc), time.push_back(tt);
      cost_in.push_back(ci), time_in.push_back(ti);
      start_loc.push_back(L + si[v]);
      end_loc.push_back(L + static_cast<int>(ns) + ei[v]);
    }
  }

 private:
  // Start or end points of one type: {row of costs, row of times} -> number.
  using Points = std::map<std::pair<int, int>, int>;

  // Times, or costs with `pay` for each second, of type k.
  std::unique_ptr<std::vector<int32_t>> Expanded(int k, bool is_time, int64_t pay, size_t ns,
                                                 const Points& starts, const Points& ends) const {
    auto m = std::make_unique<std::vector<int32_t>>(
        static_cast<size_t>(W) * W, 0);
    const auto& src =
        d->mats[is_time ? d->types[k].time_mat : d->types[k].cost_mat];
    const auto& sec = d->mats[d->types[k].time_mat];
    const int64_t per = is_time ? 0 : pay;
    for (int i = 0; i < L; ++i) {
      for (int j = 0; j < L; ++j) {
        (*m)[static_cast<size_t>(i) * W + j] =
            static_cast<int32_t>(src[static_cast<size_t>(i) * L + j] +
                                 per * sec[static_cast<size_t>(i) * L + j]);
      }
    }
    for (const auto& [key, s] : starts) {
      const auto& r = d->rows[is_time ? key.second : key.first];
      const auto& q = d->rows[key.second];
      for (int j = 0; j < L; ++j) {
        (*m)[static_cast<size_t>(L + s) * W + j] =
            static_cast<int32_t>(r[j] + per * q[j]);
      }
    }
    for (const auto& [key, e] : ends) {
      const auto& r = d->rows[is_time ? key.second : key.first];
      const auto& q = d->rows[key.second];
      for (int i = 0; i < L; ++i) {
        (*m)[static_cast<size_t>(i) * W + L + ns + e] =
            static_cast<int32_t>(r[i] + per * q[i]);
      }
    }
    return m;
  }

  const int32_t* Share(std::unique_ptr<std::vector<int32_t>> m) {
    for (const auto& x : pool) {
      if (*x == *m) return x->data();
    }
    pool.push_back(std::move(m));
    return pool.back()->data();
  }
};

}  // namespace operations_research::ils_tc

#endif  // TC_MATRICES_H_
