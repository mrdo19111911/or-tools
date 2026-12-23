// Fragment of routing_ils.cc (textual include), [d24c]: exact memory check
// of the arc matrices, run by RunFastIls once FastIlsData is built (see
// routing_ils_fast_mzip_cap.inc). Counts what FastSisrSearch will hold:
// the merged matrices of FastIlsData (cost, length, time, global span) and
// the transposes of the asymmetric ones (routing_ils_fast_mzip_tr.inc).
// ORT_MZIP_STAT=1 prints the counts; ORT_ILS_FAST_WHY=1 prints a refusal.
namespace {

bool FastIlsMzipFits(const FastIlsData& d) {
  const absl::Time t0 = absl::Now();
  const int n = d.m + 1;
  const int64_t nn = static_cast<int64_t>(n) * n;
  if (nn <= 0) return true;
  // Matrix sets the search transposes (same conditions as its constructor).
  const std::vector<int64_t>* sets[4] = {
      &d.dist, d.has_limit ? &d.len : nullptr, d.has_tw ? &d.tt : nullptr,
      d.has_gs ? &d.gs : nullptr};
  int64_t mats = 0;
  int64_t asym = 0;
  int64_t per[4] = {0, 0, 0, 0};
  int64_t per_asym[4] = {0, 0, 0, 0};
  for (const std::vector<int64_t>* v : {&d.dist, &d.len, &d.tt, &d.gs}) {
    mats += static_cast<int64_t>(v->size()) / nn;
  }
  for (int i = 0; i < 4; ++i) {
    if (sets[i] == nullptr) continue;
    per[i] = static_cast<int64_t>(sets[i]->size()) / nn;
    per_asym[i] = FastIlsMzipCountAsym(*sets[i], n, nullptr);
    asym += per_asym[i];
  }
  const int64_t bytes = FastIlsMzipBytes(mats + asym, n);
  const bool fits = bytes <= FastIlsMzipCapBytes();
  if (std::getenv("ORT_MZIP_STAT") != nullptr) {
    const double ms = absl::ToDoubleMilliseconds(absl::Now() - t0);
    fprintf(stderr,
            "mzip: n=%d matrices cost=%lld/%lld len=%lld/%lld time=%lld/%lld "
            "gs=%lld/%lld (total/asymmetric) bytes=%lldMB cap=%lldMB "
            "check=%.0fms\n",
            n, static_cast<long long>(per[0]),
            static_cast<long long>(per_asym[0]),
            static_cast<long long>(per[1]),
            static_cast<long long>(per_asym[1]),
            static_cast<long long>(per[2]),
            static_cast<long long>(per_asym[2]),
            static_cast<long long>(per[3]),
            static_cast<long long>(per_asym[3]),
            static_cast<long long>(bytes >> 20),
            static_cast<long long>(FastIlsMzipCapBytes() >> 20), ms);
  }
  if (!fits && std::getenv("ORT_ILS_FAST_WHY") != nullptr) {
    fprintf(stderr, "fastils: arc matrices too large (%lld MB > %lld MB)\n",
            static_cast<long long>(bytes >> 20),
            static_cast<long long>(FastIlsMzipCapBytes() >> 20));
  }
  return fits;
}

}  // namespace
