// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: the switches of the
// environment, all read here, and the notes on stderr. None changes what is
// done but the first three, which are for tests.
namespace {

// ORT_ILS_FAST_TC=0: these models are left to the other ways.
bool FastIlsTcOff() {
  static const bool off = [] {
    const char* const e = std::getenv("ORT_ILS_FAST_TC");
    return e != nullptr && std::strcmp(e, "0") == 0;
  }();
  return off;
}

// ORT_ILS_FAST_TC_ALL: every model with pairs is read, to see why it is refused.
bool FastIlsTcReadAll() { return std::getenv("ORT_ILS_FAST_TC_ALL") != nullptr; }

// ORT_ILS_FAST_TC_ITERS=n: one search of n steps, the result then depends on the
// seed alone; none: searches by time.
std::optional<int64_t> FastIlsTcFixedSteps() {
  const char* const n = std::getenv("ORT_ILS_FAST_TC_ITERS");
  if (n == nullptr) return std::nullopt;
  return std::atoll(n);
}

// ORT_ILS_FAST_TC_DUMP=file: see FastIlsTcDump.
const char* FastIlsTcDumpFile() { return std::getenv("ORT_ILS_FAST_TC_DUMP"); }

// ORT_ILS_FAST_WHY: tells what is done.
template <class... Args>
void FastIlsTcSay(const absl::FormatSpec<Args...>& format, const Args&... args) {
  if (std::getenv("ORT_ILS_FAST_WHY") == nullptr) return;
  fprintf(stderr, "fastils 2E-VRP%s\n", absl::StrFormat(format, args...).c_str());
}

}  // namespace
