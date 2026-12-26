#include "big_sub.h"

#include <algorithm>
#include <utility>

namespace operations_research::ils_tc {

namespace {
constexpr int64_t kNo = int64_t{1} << 59;

int Index(int x, std::vector<int>* map, std::vector<int>* list) {
  if ((*map)[x] < 0) (*map)[x] = list->size(), list->push_back(x);
  return (*map)[x];
}
void Reset(std::vector<int>* map, std::vector<int>* list) {
  for (const int x : *list) (*map)[x] = -1;
  list->clear();
}
}  // namespace

BigSub::BigSub(const TcData& full)
    : f_(full), dock_binds_(full.num_locs, 0), hub_binds_(full.hubs.size(), 0),
      hub_at_(full.num_locs, -1), loc_(full.num_locs, -1),
      mat_(full.mats.size(), -1), row_(full.rows.size(), -1),
      type_(full.types.size(), -1), hub_(full.hubs.size(), -1),
      order_(full.orders.size(), -1), inside_(full.vehicles.size(), 0) {
  const int V = full.vehicles.size(), D = full.num_dims;
  for (int l = 0; l < full.num_locs; ++l) {
    dock_binds_[l] = full.docks[l] > 0 && full.docks[l] < V;
  }
  std::vector<int64_t> all(full.hubs.size() * D, 0);
  for (size_t o = 0; o < full.orders.size(); ++o) {
    for (const TcOrderHub& x : full.orders[o].hubs) {
      for (int i = 0; i < D; ++i) all[x.hub * D + i] += full.quantity[o * D + i];
    }
  }
  for (size_t h = 0; h < full.hubs.size(); ++h) {
    hub_at_[full.hubs[h].loc] = h;
    if (!full.hubs[h].storage || !full.hubs[h].has_cap) continue;
    for (int i = 0; i < D; ++i) {
      hub_binds_[h] |= all[h * D + i] > full.hub_cap[h * D + i];
    }
  }
}

int BigSub::Loc(int l) {
  if (loc_[l] < 0) {
    loc_[l] = real_.size();
    real_.push_back(l), lo_.push_back(-kNo), hi_.push_back(kNo);
  }
  return loc_[l];
}

int BigSub::Copy(int hub_loc, int64_t lo, int64_t hi) {
  for (size_t i = 0; i < real_.size(); ++i) {
    if (real_[i] == hub_loc && lo_[i] == lo && hi_[i] == hi) return i;
  }
  real_.push_back(hub_loc), lo_.push_back(lo), hi_.push_back(hi);
  return real_.size() - 1;
}

bool BigSub::AddOrder(const BigPlan& plan, int o, bool hubs) {
  const TcOrder& x = f_.orders[o];
  const BigAt* a = &plan.at[4 * o];
  const bool a_in = a[kTcLoad].veh >= 0 && inside_[a[kTcLoad].veh];
  const bool b_in = a[kTcDeliver].veh >= 0 && inside_[a[kTcDeliver].veh];
  Order y{o, kWhole};
  TcOrder z;
  z.penalty = x.penalty, z.mandatory = x.mandatory;
  z.var_load = x.var_load, z.var_deliver = x.var_deliver;
  z.slack_load = x.slack_load, z.slack_deliver = x.slack_deliver;
  z.direct = x.direct;
  if (plan.absent[o] || (a_in && b_in)) {
    const bool via = a[kTcDrop].veh >= 0;
    via_hub |= via;
    z.depot = Loc(x.depot), z.customer = Loc(x.customer);
    if (hubs || via || !x.direct) {
      for (TcOrderHub h : x.hubs) {
        Loc(f_.hubs[h.hub].loc);
        h.hub = Index(h.hub, &hub_, &hubs_);
        z.hubs.push_back(h);
      }
    }
  } else {
    // Half of a transfer: the other vehicle stays as it is.
    const TcOrderHub* h = nullptr;
    int loc = -1;
    for (const TcAct& w : plan.routes[a[kTcDrop].veh].acts) {
      if (w.order == o && w.kind == kTcDrop) loc = w.loc;
    }
    for (const TcOrderHub& w : x.hubs) {
      if (f_.hubs[w.hub].loc == loc) h = &w;
    }
    if (h == nullptr || dock_binds_[loc] || hub_binds_[h->hub]) return false;
    const TcHub& hub = f_.hubs[h->hub];
    z.mandatory = true;
    if (a_in) {
      y.half = kLoadSide;
      const int64_t t = a[kTcTake].t;
      y.loc = hub.storage ? Copy(loc, -kNo, t - h->buffer)
                          : Copy(loc, t, t + h->var_drop);
      z.depot = Loc(x.depot), z.customer = y.loc;
      z.var_deliver = h->var_drop;
      z.slack_deliver = h->slack_drop, z.direct = true;
    } else {
      y.half = kTakeSide;
      const int64_t t = a[kTcDrop].t;
      y.loc = hub.storage ? Copy(loc, t + h->var_drop + h->buffer, kNo)
                          : Copy(loc, t, t + h->var_take);
      z.depot = y.loc, z.customer = Loc(x.customer);
      z.var_load = h->var_take;
      z.slack_load = h->slack_take, z.direct = true;
    }
  }
  order_[o] = orders_.size();
  orders_.push_back(y);
  data.orders.push_back(std::move(z));
  return true;
}

bool BigSub::Build(const BigPlan& plan, const BigGroup& g, bool hubs) {
  for (const int l : real_) loc_[l] = -1;
  real_.clear(), lo_.clear(), hi_.clear();
  Reset(&mat_, &mats_), Reset(&row_, &rows_), Reset(&type_, &types_);
  Reset(&hub_, &hubs_);
  for (const Order& o : orders_) order_[o.id] = -1;
  for (const int v : vehicles_) inside_[v] = 0;
  orders_.clear(), data.orders.clear(), via_hub = false;
  vehicles_ = g.used;
  vehicles_.insert(vehicles_.end(), g.empty.begin(), g.empty.end());
  for (const int v : vehicles_) inside_[v] = 1;
  for (const int v : g.used) {
    for (const TcAct& a : plan.routes[v].acts) {
      if (order_[a.order] < 0 && !AddOrder(plan, a.order, hubs)) return false;
    }
  }
  for (const int o : g.absent) {
    if (!AddOrder(plan, o, hubs)) return false;
  }
  Vehicles(g);
  Tables();
  if (!Limits(plan)) return false;
  start.routes.clear(), start.dropped.clear(), start.cost = 0;
  for (size_t i = 0; i < g.used.size(); ++i) {
    TcRoute r = plan.routes[g.used[i]];
    r.vehicle = i;
    for (TcAct& a : r.acts) {
      a.order = order_[a.order];
      const Order& o = orders_[a.order];
      a.loc = loc_[a.loc];
      if (o.half == kLoadSide && a.kind == kTcDrop) {
        a.kind = kTcDeliver, a.loc = o.loc;
      } else if (o.half == kTakeSide && a.kind == kTcTake) {
        a.kind = kTcLoad, a.loc = o.loc;
      }
    }
    start.routes.push_back(std::move(r));
  }
  for (const int o : g.absent) start.dropped.push_back(order_[o]);
  return true;
}

void BigSub::Vehicles(const BigGroup&) {
  const int D = f_.num_dims;
  data.num_dims = D;
  data.vehicles.clear(), data.types.clear(), data.capacity.clear();
  for (const int v : vehicles_) {
    TcVehicle x = f_.vehicles[v];
    const TcType& k = f_.types[x.type];
    x.type = Index(x.type, &type_, &types_);
    if (x.type == static_cast<int>(data.types.size())) {
      TcType y = k;
      y.cost_mat = Index(k.cost_mat, &mat_, &mats_);
      y.time_mat = Index(k.time_mat, &mat_, &mats_);
      data.types.push_back(y);
    }
    for (int* r : {&x.first_cost, &x.first_time, &x.last_cost, &x.last_time}) {
      *r = Index(*r, &row_, &rows_);
    }
    data.vehicles.push_back(x);
    const int64_t* c = f_.capacity.data() + v * D;
    data.capacity.insert(data.capacity.end(), c, c + D);
  }
}

void BigSub::Tables() {
  const int L = real_.size(), D = f_.num_dims;
  data.num_locs = L;
  data.mats.resize(mats_.size());
  for (size_t m = 0; m < mats_.size(); ++m) {
    data.mats[m].resize(static_cast<size_t>(L) * L);
    int64_t* to = data.mats[m].data();
    for (int i = 0; i < L; ++i) {
      const int64_t* from =
          f_.mats[mats_[m]].data() + static_cast<size_t>(real_[i]) * f_.num_locs;
      for (int j = 0; j < L; ++j) *to++ = from[real_[j]];
    }
  }
  data.rows.resize(rows_.size());
  for (size_t r = 0; r < rows_.size(); ++r) {
    data.rows[r].resize(L);
    for (int i = 0; i < L; ++i) data.rows[r][i] = f_.rows[rows_[r]][real_[i]];
  }
  data.win.clear(), data.allowed.clear(), data.win_begin.assign(1, 0);
  for (const int k : types_) {
    for (int i = 0; i < L; ++i) {
      const size_t key = static_cast<size_t>(k) * f_.num_locs + real_[i];
      for (int w = f_.win_begin[key]; w < f_.win_begin[key + 1]; ++w) {
        const TcWindow x{std::max(f_.win[w].lo, lo_[i]),
                         std::min(f_.win[w].hi, hi_[i])};
        if (x.lo <= x.hi) data.win.push_back(x);
      }
      data.win_begin.push_back(data.win.size());
      data.allowed.push_back(f_.allowed[key]);
    }
  }
  data.quantity.clear();
  for (const Order& o : orders_) {
    const int64_t* q = f_.quantity.data() + o.id * D;
    data.quantity.insert(data.quantity.end(), q, q + D);
  }
  data.hubs.clear(), data.hub_cap.clear();
  for (const int h : hubs_) {
    TcHub x = f_.hubs[h];
    x.loc = loc_[x.loc];
    x.has_cap = hub_binds_[h] != 0;
    data.hubs.push_back(x);
    const int64_t* c = f_.hub_cap.data() + h * D;
    data.hub_cap.insert(data.hub_cap.end(), c, c + D);
  }
}

bool BigSub::Merge(const TcSolution& s, BigPlan* plan) const {
  for (const int o : s.dropped) {
    if (orders_[o].half != kWhole) return false;
  }
  for (const int v : vehicles_) plan->Clear(v);
  for (const Order& o : orders_) {
    if (o.half == kWhole) plan->absent[o.id] = 0;
  }
  for (const int o : s.dropped) plan->absent[orders_[o].id] = 1;
  for (const TcRoute& from : s.routes) {
    TcRoute r = from;
    r.vehicle = vehicles_[r.vehicle];
    for (TcAct& a : r.acts) {
      const Order& o = orders_[a.order];
      a.order = o.id, a.loc = real_[a.loc];
      if (o.half == kLoadSide && a.kind == kTcDeliver) a.kind = kTcDrop;
      if (o.half == kTakeSide && a.kind == kTcLoad) a.kind = kTcTake;
    }
    plan->Set(std::move(r));
  }
  return true;
}
}  // namespace operations_research::ils_tc
