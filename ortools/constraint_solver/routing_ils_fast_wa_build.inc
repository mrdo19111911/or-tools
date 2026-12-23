// Fragment of routing_ils.cc (textual include): [d24b] FastIlsWaMasks, the
// wide-mode class masks (data: routing_ils_fast_wa_data.inc). Called by
// FastIlsMdimMasks (hook in routing_ils_fast_mdim_build.inc) when the model
// has allowed vehicles, more than 64 vehicle classes and either more than 64
// distinct allowed columns or same-vehicle groups. Included before
// routing_ils_fast_mdim_build.inc.
namespace {

// [d24b] Sets d->wa (on, rep, num_cols), md.cbit / md.vbit / md.num_bits /
// md.wide (bit = cluster of columns, FastIlsWaCluster) and the superset
// class_mask of every node. Always true (the model checks capped the
// columns at kFastIlsWaMaxColumns).
bool FastIlsWaMasks(FastIlsData* d, int num_classes) {
  const int nv = d->num_vehicles;
  const int n = d->m + 1;
  FastIlsMdim& md = d->md;
  FastIlsWa& wa = d->wa;
  wa.rep.assign(num_classes, -1);
  for (int v = 0; v < nv; ++v) {
    if (wa.rep[d->vehicle_class[v]] < 0) wa.rep[d->vehicle_class[v]] = v;
  }
  // Column of each class (vehicles of one class share it), as a bitset over
  // the nodes; classes with equal columns share one column index.
  const int words = (n + 63) / 64;
  std::vector<uint64_t> cols;
  std::vector<int> col_of(num_classes, 0);
  std::unordered_map<std::string, int> seen;
  std::vector<uint64_t> x(words);
  for (int k = 0; k < num_classes; ++k) {
    std::fill(x.begin(), x.end(), 0);
    const int w = wa.rep[k];
    for (int c = 1; c < n && w >= 0; ++c) {
      if (d->allowed[static_cast<size_t>(c) * nv + w]) {
        x[c >> 6] |= uint64_t{1} << (c & 63);
      }
    }
    std::string key(reinterpret_cast<const char*>(x.data()), words * 8);
    const auto [it, fresh] = seen.emplace(key, seen.size());
    if (fresh) cols.insert(cols.end(), x.begin(), x.end());
    col_of[k] = it->second;
  }
  wa.num_cols = seen.size();
  const std::vector<int> bit =
      FastIlsWaCluster(cols, wa.num_cols, words, kFastIlsMaxMaskClasses);
  int num_bits = 0;
  for (int k = 0; k < num_classes; ++k) {
    md.cbit[k] = bit[col_of[k]];
    num_bits = std::max(num_bits, md.cbit[k] + 1);
  }
  for (int v = 0; v < nv; ++v) md.vbit[v] = md.cbit[d->vehicle_class[v]];
  md.num_bits = num_bits;
  md.wide = true;
  wa.on = true;
  for (int c = 1; c < n; ++c) {
    uint64_t mask = 0;
    for (int k = 0; k < num_classes; ++k) {
      const int w = wa.rep[k];
      if (w >= 0 && d->allowed[static_cast<size_t>(c) * nv + w]) {
        mask |= uint64_t{1} << md.cbit[k];
      }
    }
    d->class_mask[c] = mask;
  }
  return true;
}

}  // namespace
