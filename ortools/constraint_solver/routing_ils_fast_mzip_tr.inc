// Fragment of class FastSisrSearch (routing_ils_fast_search.inc), [d24c]:
// transposes of the arc matrices, stored only for the asymmetric ones.
//
// The search reads the arcs entering a node c of class k through
// base[k] + c * n (colp_, lcolp_, tcolp_, gcolp_ in the scan). For a symmetric
// matrix base[k] is the matrix itself (its rows are its columns), so no copy
// is held; for an asymmetric one it points into `store`, which holds the
// transposes of the asymmetric matrices only, one after the other. Values
// are the same as with a full transpose, so the search is unchanged.
  std::vector<const int64_t*> dt_base_, lt_base_, tt_base_, gt_base_;

  static void MzipTranspose(const std::vector<int64_t>& src, int n,
                            std::vector<int64_t>* store,
                            std::vector<const int64_t*>* base) {
    const size_t nn = static_cast<size_t>(n) * n;
    std::vector<uint8_t> sym;
    const int asym = FastIlsMzipCountAsym(src, n, &sym);
    store->clear();
    store->shrink_to_fit();
    store->resize(nn * asym);
    base->assign(sym.size(), nullptr);
    size_t next = 0;
    for (size_t k = 0; k < sym.size(); ++k) {
      const int64_t* m = src.data() + nn * k;
      if (sym[k]) {
        (*base)[k] = m;
      } else {
        int64_t* t = store->data() + nn * next++;
        FastIlsMzipTransposeOne(m, n, t);
        (*base)[k] = t;
      }
    }
  }

  // Whether every matrix of base is its own transpose (symmetric_).
  static bool MzipAllSymmetric(const std::vector<const int64_t*>& base,
                               const std::vector<int64_t>& src, int n) {
    const size_t nn = static_cast<size_t>(n) * n;
    for (size_t k = 0; k < base.size(); ++k) {
      if (base[k] != src.data() + nn * k) return false;
    }
    return !base.empty();
  }
