// Fragment of routing_ils.cc (textual include): [d23c] FastIlsMdimFinalize,
// called by FinalizeFastIlsData in place of the class_mask block (vehicle
// classes known). Included before finalize.inc.
namespace {

// [d23c] (b) Class mask bits (FastIlsMdim::vbit / cbit) and class_mask.
// Returns false (with a reason) if the model is rejected.
bool FastIlsMdimMasks(FastIlsData* d, int num_classes) {
  const int nv = d->num_vehicles;
  const int n = d->m + 1;
  FastIlsMdim& md = d->md;
  md.vbit = d->vehicle_class;
  md.cbit.resize(num_classes);
  for (int k = 0; k < num_classes; ++k) md.cbit[k] = k;
  md.num_bits = num_classes;
  md.wide = false;
  d->class_mask.assign(n, ~uint64_t{0});
  if (!d->has_allowed) return true;
  if (num_classes > 64) {
    // Classes with the same allowed column share a bit. Vehicles of one class
    // have the same column (FinalizeFastIlsData), so the first vehicle of
    // each class stands for it.
    md.wide = true;
    std::vector<int> first(num_classes, -1);
    for (int v = 0; v < nv; ++v) {
      if (first[d->vehicle_class[v]] < 0) first[d->vehicle_class[v]] = v;
    }
    std::vector<int> rep;  // first class of each bit
    for (int k = 0; k < num_classes; ++k) {
      int bit = -1;
      for (int b = 0; b < static_cast<int>(rep.size()) && bit < 0; ++b) {
        const int w = first[rep[b]];
        const int v = first[k];
        bool same = true;
        for (int c = 1; c < n && same; ++c) {
          same = d->allowed[static_cast<size_t>(c) * nv + w] ==
                 d->allowed[static_cast<size_t>(c) * nv + v];
        }
        if (same) bit = b;
      }
      if (bit < 0) {
        bit = rep.size();
        rep.push_back(k);
      }
      md.cbit[k] = bit;
    }
    if (rep.size() > 64) {
      return FastIlsWhy("too many distinct allowed vehicle sets (over 64)");
    }
    // Same-vehicle groups build masks over classes (GroupClassMask).
    if (!d->grp.empty()) {
      return FastIlsWhy("same-vehicle groups with over 64 vehicle classes");
    }
    md.num_bits = rep.size();
    for (int v = 0; v < nv; ++v) md.vbit[v] = md.cbit[d->vehicle_class[v]];
  }
  for (int c = 1; c < n; ++c) {
    uint64_t mask = 0;
    for (int v = 0; v < nv; ++v) {
      if (d->allowed[static_cast<size_t>(c) * nv + v]) {
        mask |= uint64_t{1} << md.vbit[v];
      }
    }
    d->class_mask[c] = mask;
  }
  return true;
}

// [d23c] (a) Extra running dimensions: the capacity dimensions other than
// run_dim with a negative demand. Returns false if the model is rejected.
bool FastIlsMdimRunning(FastIlsData* d) {
  FastIlsMdim& md = d->md;
  md.dims.clear();
  const int nd = d->num_dims;
  if (d->run_dim < 0) return true;
  for (int k = 0; k < nd; ++k) {
    if (k == d->run_dim) continue;
    for (int a = 1; a <= d->m; ++a) {
      if (d->demand[static_cast<size_t>(a) * nd + k] < 0) {
        md.dims.push_back(k);
        break;
      }
    }
  }
  if (md.dims.empty()) return true;
  if (!d->has_pd) {
    return FastIlsWhy("negative demands outside pickup and delivery pairs");
  }
  // Not certain yet with several running dimensions: reloads (the running
  // load restarts at reload nodes), locked pickups with a free delivery
  // (single negative visits).
  if (d->rl.on) return FastIlsWhy("several running dimensions with reloads");
  if (d->has_half) {
    return FastIlsWhy("several running dimensions with locked pickups");
  }
  return true;
}

void FastIlsMdimFinalize(FastIlsData* d, int num_classes) {
  if (!FastIlsMdimMasks(d, num_classes) || !FastIlsMdimRunning(d)) {
    d->valid = false;
  }
}

}  // namespace
