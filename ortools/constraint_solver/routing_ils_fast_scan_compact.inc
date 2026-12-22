// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): RecreateScan
// piece ScanCompact ([merge23] moved out of routing_ils_fast_scan_routes.inc).
  // RecreateScan: compacts into fit_ the routes that may take c (room;
  // kExt: allowed classes, [patch inc] visit types). Returns their number.
  template <bool kExt>
  ORT_FAST_INLINE int ScanCompact(int c, uint64_t cmask) {
    // Branch-free compaction of the routes with enough room.
    int nfit = 0;
    if constexpr (kExt) {
      const int* vcls = d_.md.vbit.data();  // [d23c] mask bits
      if (inc_) {
        // [patch inc] Routes holding a type incompatible with c are cut
        // before their positions are scanned (emptied routes: mask 0).
        const uint64_t bad_c = d_.ibad[c];
        const uint64_t* im = imask_.data();
        for (const int v : active_) {
          fit_[nfit] = v;
          nfit += FitsFlag(v, c) &
                  static_cast<int>((cmask >> vcls[v]) & 1) &
                  static_cast<int>((bad_c & im[v]) == 0);
        }
        for (const int v : opened_) {
          fit_[nfit] = v;
          nfit += FitsFlag(v, c) &
                  static_cast<int>((cmask >> vcls[v]) & 1) &
                  static_cast<int>((bad_c & im[v]) == 0);
        }
      } else {
        for (const int v : active_) {
          fit_[nfit] = v;
          nfit += FitsFlag(v, c) & static_cast<int>((cmask >> vcls[v]) & 1);
        }
        for (const int v : opened_) {
          fit_[nfit] = v;
          nfit += FitsFlag(v, c) & static_cast<int>((cmask >> vcls[v]) & 1);
        }
      }
    } else {
      for (const int v : active_) {
        fit_[nfit] = v;
        nfit += FitsFlag(v, c);
      }
      for (const int v : opened_) {
        fit_[nfit] = v;
        nfit += FitsFlag(v, c);
      }
    }
    return nfit;
  }
