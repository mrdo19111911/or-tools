// Fragment of routing_ils.cc (textual include, before
// routing_ils_fast_build.inc): [d25e] capacities of the load dimensions with
// loaded starts (routing_ils_fast_sl_model.inc).
namespace {

// Called at the end of BuildFastIlsData (the other builders index the columns
// by dims.capacity), before FinalizeFastIlsData: the capacity
// of column k is lowered by the start load; the load on board delivered
// outside pairs gets a column of its own, appended (the columns of
// dims.capacity keep their place).
void FastIlsBuildSl(const RoutingModel& model, const FastIlsDimensions& dims,
                    FastIlsData* d) {
  const int num = dims.capacity.size();
  for (int k = 0; k < num; ++k) {
    const RoutingDimension* dim = dims.capacity[k];
    if (!FastIlsSlIs(model, dim)) continue;
    const int nd = d->num_dims;
    const int nv = d->num_vehicles;
    const int n = d->m + 1;
    for (int v = 0; v < nv; ++v) {
      d->capacity[static_cast<size_t>(v) * nd + k] -= FastIlsSlStart(model, dim, v);
    }
    if (!FastIlsSlDrops(model, dim)) continue;
    std::vector<int64_t> demand(static_cast<size_t>(n) * (nd + 1), 0);
    std::vector<int64_t> capacity(static_cast<size_t>(nv) * (nd + 1), 0);
    int64_t max_start = 1;
    for (int v = 0; v < nv; ++v) {
      std::copy_n(&d->capacity[static_cast<size_t>(v) * nd], nd,
                  &capacity[static_cast<size_t>(v) * (nd + 1)]);
      const int64_t s = FastIlsSlStart(model, dim, v);
      capacity[static_cast<size_t>(v) * (nd + 1) + nd] = s;
      max_start = std::max(max_start, s);
    }
    for (int a = 1; a < n; ++a) {
      std::copy_n(&d->demand[static_cast<size_t>(a) * nd], nd,
                  &demand[static_cast<size_t>(a) * (nd + 1)]);
      const int64_t i = d->local_to_index[a];
      if (model.IsPickup(i) || model.IsDelivery(i)) continue;
      const int64_t q = -d->demand[static_cast<size_t>(a) * nd + k];
      demand[static_cast<size_t>(a) * (nd + 1) + nd] = q;
      d->demand_key[a] += 2.0 * static_cast<double>(q) / max_start;
    }
    d->demand = std::move(demand);
    d->capacity = std::move(capacity);
    d->num_dims = nd + 1;
    d->run_dim = k;
    d->stock = true;
  }
}

}  // namespace
