// Fragment of routing_ils.cc (textual include): [d22c] reload data of
// FastIlsData (member rl): depot copies that empty the capacities (several
// trips per route, samples/cvrp_reload.py). Filled by FastIlsBuildReload
// (routing_ils_fast_reload_build.inc); used by the search fragment
// routing_ils_fast_reload.inc. The demands of reload nodes are 0 in
// FastIlsData::demand; the capacities stay the real ones (per trip).
namespace {

struct FastIlsReload {
  bool on = false;
  std::vector<char> reset_dim;  // per capacity dim k: emptied at reloads
  // Per local node: site of a reload node, -1 for the other nodes. A site
  // groups copies that are interchangeable (same arcs, windows, vehicles).
  std::vector<int> site;
  std::vector<std::vector<int>> site_nodes;  // per site, local nodes
  int num_sites = 0;
  bool Is(int a) const { return on && site[a] >= 0; }
};

}  // namespace
