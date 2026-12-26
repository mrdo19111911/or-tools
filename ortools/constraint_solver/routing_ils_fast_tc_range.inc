// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: arithmetic on
// ranges of values, for FastIlsTcSource.
namespace {

FastIlsUcRange FastIlsTcAbs(const FastIlsUcRange& x) {
  if (x.lo >= 0) return x;
  if (x.hi <= 0) return FastIlsUcScale(x, -1);
  return {0, std::max(CapOpp(x.lo), x.hi)};
}

// x `type` y, one of the binary expressions of ModelVisitor; none: not known.
std::optional<FastIlsUcRange> FastIlsTcCombine(const std::string& type, const FastIlsUcRange& x,
                                               const FastIlsUcRange& y) {
  using V = ModelVisitor;
  using Range = FastIlsUcRange;
  if (type == V::kSum) return Range{CapAdd(x.lo, y.lo), CapAdd(x.hi, y.hi)};
  if (type == V::kDifference) return Range{CapSub(x.lo, y.hi), CapSub(x.hi, y.lo)};
  if (type == V::kMin) return Range{std::min(x.lo, y.lo), std::min(x.hi, y.hi)};
  if (type == V::kMax) return Range{std::max(x.lo, y.lo), std::max(x.hi, y.hi)};
  if (type != V::kProduct) return std::nullopt;
  const int64_t v[4] = {CapProd(x.lo, y.lo), CapProd(x.lo, y.hi), CapProd(x.hi, y.lo),
                        CapProd(x.hi, y.hi)};
  return Range{*std::min_element(v, v + 4), *std::max_element(v, v + 4)};
}

}  // namespace
