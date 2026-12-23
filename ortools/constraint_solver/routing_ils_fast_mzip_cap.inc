// Fragment of routing_ils.cc (textual include), [d24c]: memory cap of the
// fast path's arc matrices.
//
// Until dot23 FastIlsIsApplicable refused a model when
//   (number of vehicle groups) * 2 * n * n * 8 bytes > 1 GiB,
// counting every matrix before identical ones are merged, and a transpose for
// each. Since [d24c] the transposes of symmetric matrices are not stored (the
// matrix is its own transpose, routing_ils_fast_mzip_tr.inc), so:
//  - FastIlsIsApplicable only checks the matrices themselves (an upper bound
//    of their storage, as identical matrices get merged) against the cap;
//  - RunFastIls checks the exact size (merged matrices + transposes of the
//    asymmetric ones) with FastIlsMzipFits (routing_ils_fast_mzip_fits.inc)
//    and falls back to the CP-based search if it is over the cap.
// The cap is 4 GiB, or ORT_ILS_FAST_MAX_MATRIX_MB megabytes when set (> 0).
namespace {

int64_t FastIlsMzipCapBytes() {
  static const int64_t cap = [] {
    int64_t mb = 4096;
    if (const char* s = std::getenv("ORT_ILS_FAST_MAX_MATRIX_MB")) {
      char* end = nullptr;
      const long long v = std::strtoll(s, &end, 10);
      if (end != s && v > 0 && v < (int64_t{1} << 40)) mb = v;
    }
    return mb << 20;
  }();
  return cap;
}

// Bytes of `count` n x n int64 matrices, saturated at 2^62.
int64_t FastIlsMzipBytes(int64_t count, int64_t n) {
  const int64_t nn8 = n * n * static_cast<int64_t>(sizeof(int64_t));
  if (count <= 0 || nn8 <= 0) return 0;
  const int64_t top = int64_t{1} << 62;
  return count > top / nn8 ? top : count * nn8;
}

// Pre-check of FastIlsIsApplicable (before any matrix is built).
bool FastIlsMzipTooBig(int64_t num_matrices, int64_t n) {
  return FastIlsMzipBytes(num_matrices, n) > FastIlsMzipCapBytes();
}

// Whether the n x n matrix m equals its transpose (exact, every entry).
// Tiled so that the column reads stay in cache.
bool FastIlsMzipSymmetric(const int64_t* m, int n) {
  constexpr int kTile = 32;
  for (int a0 = 0; a0 < n; a0 += kTile) {
    const int a1 = std::min(n, a0 + kTile);
    for (int b0 = a0; b0 < n; b0 += kTile) {
      const int b1 = std::min(n, b0 + kTile);
      for (int a = a0; a < a1; ++a) {
        const int64_t* row = m + static_cast<size_t>(a) * n;
        for (int b = std::max(b0, a + 1); b < b1; ++b) {
          if (row[b] != m[static_cast<size_t>(b) * n + a]) return false;
        }
      }
    }
  }
  return true;
}

// Tiled transpose of the n x n matrix src into dst.
void FastIlsMzipTransposeOne(const int64_t* src, int n, int64_t* dst) {
  constexpr int kTile = 32;
  for (int a0 = 0; a0 < n; a0 += kTile) {
    const int a1 = std::min(n, a0 + kTile);
    for (int b0 = 0; b0 < n; b0 += kTile) {
      const int b1 = std::min(n, b0 + kTile);
      for (int a = a0; a < a1; ++a) {
        const int64_t* row = src + static_cast<size_t>(a) * n;
        for (int b = b0; b < b1; ++b) {
          dst[static_cast<size_t>(b) * n + a] = row[b];
        }
      }
    }
  }
}

// Number of n x n matrices in `mats` (a whole number of them) that are not
// symmetric; sym (if not null) gets one flag per matrix.
int FastIlsMzipCountAsym(const std::vector<int64_t>& mats, int n,
                         std::vector<uint8_t>* sym) {
  const size_t nn = static_cast<size_t>(n) * n;
  const size_t k = nn == 0 ? 0 : mats.size() / nn;
  if (sym != nullptr) sym->assign(k, 0);
  int asym = 0;
  for (size_t i = 0; i < k; ++i) {
    const bool s = FastIlsMzipSymmetric(mats.data() + nn * i, n);
    if (sym != nullptr) (*sym)[i] = s;
    asym += !s;
  }
  return asym;
}

}  // namespace
