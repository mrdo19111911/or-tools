// Fragment of routing_ils.cc (textual include): [d24b] wide allowed vehicles
// (plain data, member `wa` of FastIlsData; filled by FastIlsWaMasks,
// routing_ils_fast_wa_build.inc). Included before routing_ils_fast_data.inc.
namespace {

// [d24b] Wide mode: the classes have more than 64 distinct allowed columns
// (or same-vehicle groups meet more than 64 vehicle classes). class_mask,
// rmask_ and GroupClassMask stay 64-bit, but a bit (md.cbit / md.vbit) now
// stands for a CLUSTER of columns: the masks are supersets (a set bit means
// "maybe allowed"), a clear bit still means "not allowed". Every place that
// accepts a vehicle for a visit then confirms with the exact table
// FastIlsData::allowed (WaVeh / WaCls / WaRoute, see wa_search.inc). Models
// with at most 64 columns and no group keep the exact 64-bit path (on false).
struct FastIlsWa {
  bool on = false;       // exact checks needed (wide mode)
  int num_cols = 0;      // distinct allowed columns (classes sharing one)
  std::vector<int> rep;  // per vehicle class: one vehicle of the class

  // Mock data for unit tests: nv vehicles, each its own class.
  static FastIlsWa Mock(int nv) {
    FastIlsWa w;
    w.on = true;
    w.num_cols = nv;
    for (int v = 0; v < nv; ++v) w.rep.push_back(v);
    return w;
  }
};

// [d24b] Clusters the columns (bitsets over the nodes, `words` 64-bit words
// each, column k at cols[k * words]) into at most `bits` clusters; returns
// the cluster of each column. Exact (cluster = column) when there are at
// most `bits` columns. Greedy, biggest columns first: a column opens a new
// cluster while there are fewer than `bits`, else joins the cluster whose
// union grows least (fewest new nodes), ties to the smallest union. The
// union of a cluster is a superset of each of its columns, which is all the
// masks need (wide mode confirms with the exact table). O(cols * bits *
// words).
inline std::vector<int> FastIlsWaCluster(const std::vector<uint64_t>& cols,
                                         int num_cols, int words, int bits) {
  std::vector<int> out(num_cols, 0);
  if (num_cols <= bits) {
    for (int k = 0; k < num_cols; ++k) out[k] = k;
    return out;
  }
  auto pop = [&](const uint64_t* x) {
    int s = 0;
    for (int w = 0; w < words; ++w) s += static_cast<int>(__popcnt64(x[w]));
    return s;
  };
  std::vector<int> order(num_cols), size(num_cols);
  for (int k = 0; k < num_cols; ++k) {
    order[k] = k;
    size[k] = pop(&cols[static_cast<size_t>(k) * words]);
  }
  std::stable_sort(order.begin(), order.end(),
                   [&](int a, int b) { return size[a] > size[b]; });
  std::vector<uint64_t> uni(static_cast<size_t>(bits) * words, 0);
  std::vector<int> usize(bits, 0);
  int used = 0;
  for (const int k : order) {
    const uint64_t* x = &cols[static_cast<size_t>(k) * words];
    int b = -1;
    if (used < bits) {
      b = used++;
    } else {
      int best_add = 0, best_size = 0;
      for (int u = 0; u < bits; ++u) {
        const uint64_t* y = &uni[static_cast<size_t>(u) * words];
        int add = 0;
        for (int w = 0; w < words; ++w) {
          add += static_cast<int>(__popcnt64(x[w] & ~y[w]));
        }
        if (b < 0 || add < best_add ||
            (add == best_add && usize[u] < best_size)) {
          b = u;
          best_add = add;
          best_size = usize[u];
        }
      }
    }
    uint64_t* y = &uni[static_cast<size_t>(b) * words];
    for (int w = 0; w < words; ++w) y[w] |= x[w];
    usize[b] = pop(y);
    out[k] = b;
  }
  return out;
}

}  // namespace
