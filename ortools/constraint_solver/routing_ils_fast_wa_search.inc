// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [d24b]
// exact allowed-vehicle checks of the wide mode (data: FastIlsWa,
// routing_ils_fast_wa_data.inc). In wide mode the 64-bit masks (class_mask,
// rmask_, GroupClassMask) are supersets; every place that accepts a vehicle
// for a visit confirms here with the byte table d_.allowed[c * nv + v]:
//   ScanCompact routes (WaFilter, scan.inc), fresh vehicles (WaCls,
//   scan_apply.inc), pairs (WaCls2 pair.inc / pdalt.inc, WaVeh2
//   pair_eval.inc), reload trips (WaVeh, reload_ins.inc), upgrades of a
//   route to an empty vehicle (WaVeh + WaRoute, upgrade.inc), vehicle type
//   changes / exchanges (WaRoute in RouteAllowed, times.inc).
// Without wide mode wa_on_ is false and only a [[unlikely]] test is added.
  bool wa_on_ = false;  // [d24b] d_.wa.on (set by the ctor)

  // Vehicle v may serve c.
  bool WaVeh(int c, int v) const {
    return d_.allowed[static_cast<size_t>(c) * d_.num_vehicles + v] != 0;
  }
  // Vehicle v may serve both p and q.
  bool WaVeh2(int p, int q, int v) const { return WaVeh(p, v) && WaVeh(q, v); }
  // A fresh vehicle of class cls may serve both p and q.
  bool WaCls2(int p, int q, int cls) const {
    return WaVeh2(p, q, d_.wa.rep[cls]);
  }
  // Every member of the same-vehicle group of c may go on vehicle v.
  bool WaGroupVeh(int c, int v) const {
    const int g = d_.grp[c] - 1;
    for (int j = d_.grp_first[g]; j < d_.grp_first[g + 1]; ++j) {
      if (!WaVeh(d_.grp_mem[j], v)) return false;
    }
    return true;
  }
  // A fresh vehicle of class cls may take c; when c is in a same-vehicle
  // group (c is then its first member, ScanFresh runs only with can_open),
  // the whole group: every member allowed, and room (as GroupClassMask).
  bool WaCls(int c, int cls) const {
    const int w = d_.wa.rep[cls];
    if (!WaVeh(c, w)) return false;
    if (d_.grp.empty() || d_.grp[c] == 0) return true;
    if (!WaGroupVeh(c, w)) return false;
    const int g = d_.grp[c] - 1;
    const int nd = d_.num_dims;
    for (int k = 0; k < nd; ++k) {
      int64_t load = 0;
      for (int j = d_.grp_first[g]; j < d_.grp_first[g + 1]; ++j) {
        load += d_.demand[static_cast<size_t>(d_.grp_mem[j]) * nd + k];
      }
      if (load > d_.capacity[static_cast<size_t>(w) * nd + k]) return false;
    }
    return true;
  }
  // Keeps in fit_ (nfit routes from ScanCompact) the vehicles allowed for c
  // and, first: c is the first routed member of its group, for every
  // member of the group. Returns the new count (order kept).
  int WaFilter(int c, int nfit, bool first) {
    const char* a = &d_.allowed[static_cast<size_t>(c) * d_.num_vehicles];
    int out = 0;
    for (int f = 0; f < nfit; ++f) {
      const int v = fit_[f];
      fit_[out] = v;
      out += a[v] != 0 && (!first || WaGroupVeh(c, v));
    }
    return out;
  }
  // Vehicle w may serve every visit of route v (O(length of v)).
  bool WaRoute(int v, int w) const {
    for (const int c : seq_[v]) {
      if (!WaVeh(c, w)) return false;
    }
    return true;
  }
