// Fragment of routing_ils.cc (textual include): [d25d] range dimensions
// (FastIlsData::rg) whose transits depend on the origin only (loads), with
// start cumuls that may be linked. No RoutingModel here.
namespace {

constexpr int64_t kFastIlsCqFar = int64_t{1} << 59;  // beyond every cumul

struct FastIlsCq {
  bool on = false;
  int k = 0;           // = FastIlsRg::k
  bool linked = false;  // some start cumuls are linked
  // Dimension e, transit class t, local node a: {lowest, highest cumul,
  // smallest, largest change of the cumul when leaving a (transit + slack)}
  // at node[e][4 * (t * n + a)].
  std::vector<std::vector<int64_t>> node;
  // Vehicle v, at [e * nv + v]: change of the cumul when leaving the start,
  // group (smallest dimension linked with e, e if none) and offset:
  // start cumul of e = start cumul of the group + off.
  std::vector<int64_t> d0, d1, off;
  std::vector<int> grp;
  std::vector<char> first;  // per node: mandatory unload, inserted first
  bool any_first = false;

  bool SameVeh(int nv, int v, int w) const {
    for (int o = 0; o < (on ? k * nv : 0); o += nv) {
      if (d0[o + v] != d0[o + w] || d1[o + v] != d1[o + w] ||
          off[o + v] != off[o + w] || grp[o + v] != grp[o + w]) {
        return false;
      }
    }
    return true;
  }
};

}  // namespace
