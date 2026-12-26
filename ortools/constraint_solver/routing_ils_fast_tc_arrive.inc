// Fragment of routing_ils.cc (textual include): [d27d] 2E-VRP: models with the
// work time in the arcs that lead to a visit (transit = way + work of the
// destination) and not in those that leave it. The cumul of such a visit is the
// end of its work: FastIlsTc::shift turns it into its begin.
namespace {

// Tells which of the two it is by arcs between visits of two orders at one
// place. No such arcs with different work times: both readings are the same.
bool FastIlsTcArrives(const FastIlsTc& m) {
  const int n = std::min<int>(m.orders.size(), 64);
  const auto free = [&m](int64_t i, int64_t j) {
    return FastIlsTcCost(m, 0, i, j) == 0 && FastIlsTcCost(m, 0, j, i) == 0;
  };
  // j and its mate are at one place, i at the same: way of the work only.
  const auto tell = [&](int64_t i, int64_t mate_i, int64_t j, int64_t mate_j) {
    if (!free(i, j) || !free(i, mate_j) || !free(j, mate_j)) return 0;
    const int64_t t = FastIlsTcWay(m, 0, i, j);
    const bool leaves = t == FastIlsTcWay(m, 0, i, mate_i);
    const bool arrives = t == FastIlsTcWay(m, 0, mate_j, j);
    return leaves == arrives ? 0 : leaves ? -1 : 1;
  };
  for (int a = 0; a < std::min(n, 8); ++a) {
    for (int b = 0; b < n; ++b) {
      const FastIlsTcOrder &x = m.orders[a], &y = m.orders[b];
      if (a == b || x.q < 0 || y.q < 0) continue;
      int r = x.p < 0 || y.p < 0 ? 0 : tell(x.p, x.q, y.p, y.q);
      for (size_t h = 0; h < std::min(x.u.size(), y.u.size()) && r == 0; ++h) {
        r = tell(x.u[h], x.l[h], y.u[h], y.l[h]);
      }
      if (r != 0) return r > 0;
    }
  }
  return false;
}

// Fills m->shift. Deliveries keep their work in the arcs (shift 0).
bool FastIlsTcShift(FastIlsTc* m, const std::vector<int64_t>& dock) {
  if (!FastIlsTcArrives(*m)) return true;
  m->arrive = true;
  if (m->time->HasBreakConstraints()) return m->Fail("breaks with the work before the cumuls");
  if (std::any_of(dock.begin(), dock.end(), [](int64_t x) { return x > 0; })) {
    return m->Fail("intervals with the work before the cumuls");
  }
  std::vector<int64_t> shift(m->shift.size(), 0), seen;
  for (const FastIlsTcOrder& o : m->orders) {
    if (o.q < 0) continue;
    if (o.p >= 0) {
      shift[o.p] = FastIlsTcWay(*m, 0, o.q, o.p);
      shift[o.q] = FastIlsTcWay(*m, 0, o.p, o.q);
      if (seen.size() < 64) seen.push_back(o.p);
    }
    for (size_t h = 0; h < o.u.size(); ++h) {
      shift[o.u[h]] = FastIlsTcWay(*m, 0, o.l[h], o.u[h]);
      shift[o.l[h]] = FastIlsTcWay(*m, 0, o.u[h], o.l[h]);
    }
  }
  for (const FastIlsTcOrder& o : m->orders) {  // from another at its place
    if (o.dead || (o.p >= 0 && o.q >= 0)) continue;
    const int64_t i = o.load();
    const auto r = absl::c_find_if(seen, [&](int64_t x) {
      return FastIlsTcCost(*m, 0, x, i) == 0 && FastIlsTcCost(*m, 0, i, x) == 0;
    });
    if (r != seen.end()) {
      shift[i] = FastIlsTcWay(*m, 0, *r, i);
      shift[*r] = FastIlsTcWay(*m, 0, i, *r);
    } else if (seen.size() < 64) {
      seen.push_back(i);
    }
  }
  m->shift = std::move(shift);
  return true;
}

}  // namespace
