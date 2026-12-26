// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: what was read
// from the model, as JSON (ORT_ILS_FAST_TC_DUMP=file), to compare it with the
// data the model was built from. For tests only.
namespace {

template <typename T>
std::string FastIlsTcJson(const std::vector<T>& v) {
  return absl::StrCat("[", absl::StrJoin(v, ","), "]");
}

void FastIlsTcDump(const FastIlsTc& m) {
  const char* const path = FastIlsTcDumpFile();
  if (path == nullptr) return;
  FILE* const f = fopen(path, "w");
  if (f == nullptr) return;
  const TcData& d = m.d;
  const auto put = [f](const std::string& s) { fputs(s.c_str(), f); };
  const auto list = [&](const char* name, size_t n, const auto& item) {
    put(absl::StrCat(",\n\"", name, "\":["));
    for (size_t i = 0; i < n; ++i) put(absl::StrCat(i > 0 ? ",\n" : "\n", item(i)));
    put("]");
  };
  put(absl::StrCat("{\"why\":\"", absl::StrReplaceAll(m.why, {{"\\", "/"}, {"\"", "'"}}),
                   "\",\"num_locs\":", d.num_locs, ",\"num_dims\":", d.num_dims));
  list("types", d.types.size(), [&](size_t i) {
    return absl::StrCat("[", d.types[i].cost_mat, ",", d.types[i].time_mat, "]");
  });
  list("vehicles", d.vehicles.size(), [&](size_t i) {
    const TcVehicle& v = d.vehicles[i];
    return FastIlsTcJson(std::vector<int64_t>{
        v.type, v.first_cost, v.first_time, v.last_cost, v.last_time, v.fixed_cost,
        v.time_cost, v.shift_lo, v.shift_hi, v.ot_max, v.ot_cost, v.has_break,
        v.brk_dur, v.brk_lo, v.brk_hi, v.leave_hi, v.slack_start});
  });
  list("hubs", d.hubs.size(), [&](size_t i) {
    const TcHub& h = d.hubs[i];
    return FastIlsTcJson(std::vector<int64_t>{h.loc, h.storage, h.has_cap});
  });
  list("orders", d.orders.size(), [&](size_t i) {
    const TcOrder& o = d.orders[i];
    std::vector<int64_t> v = {o.depot, o.customer, o.penalty, o.mandatory,
                              o.var_load, o.var_deliver};
    for (const TcOrderHub& h : o.hubs) v.insert(v.end(), {h.hub, h.var_drop, h.var_take});
    return FastIlsTcJson(v);
  });
  list("limits", d.orders.size(), [&](size_t i) {  // direct or not, slack_*, buffer
    const TcOrder& o = d.orders[i];
    std::vector<int64_t> v = {o.direct, o.slack_load, o.slack_deliver};
    for (const TcOrderHub& h : o.hubs) v.insert(v.end(), {h.slack_drop, h.slack_take, h.buffer});
    return FastIlsTcJson(v);
  });
  list("mats", d.mats.size(), [&](size_t i) { return FastIlsTcJson(d.mats[i]); });
  list("rows", d.rows.size(), [&](size_t i) { return FastIlsTcJson(d.rows[i]); });
  list("win", d.win.size(), [&](size_t i) {
    return absl::StrCat("[", d.win[i].lo, ",", d.win[i].hi, "]");
  });
  const std::vector<int> allowed(d.allowed.begin(), d.allowed.end());
  put(absl::StrCat(",\n\"win_begin\":", FastIlsTcJson(d.win_begin), ",\n\"allowed\":",
                   FastIlsTcJson(allowed), ",\n\"docks\":", FastIlsTcJson(d.docks),
                   ",\n\"capacity\":", FastIlsTcJson(d.capacity), ",\n\"quantity\":",
                   FastIlsTcJson(d.quantity), ",\n\"hub_cap\":", FastIlsTcJson(d.hub_cap),
                   "}\n"));
  fclose(f);
}

}  // namespace
