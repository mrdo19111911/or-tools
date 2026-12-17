// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): [dot15]
// interbreak checks (FastIlsBdRun) of routes and insertions. The break
// tables (BreakTimes, BreakInsertOk) stay a relaxation; BreakTimes and
// BreakFits add this exact check, so routes violating it are tbad_ (moves
// rejected), and the scans call BdInsOk for the candidates beating the best.
// The labels of each position of the feasible route of a vehicle are kept
// (bdc_*, checked against a copy of the route), so BdInsOk starts at the
// gap and stops once its labels beat the saved ones.
  FastIlsBdLeg BdLeg(const FastIlsBreaks& br, int w, int u, int c,
                     bool end) const {
    const int n = d_.m + 1;
    const int64_t* tt = d_.Tt(d_.time_class[w]);
    if (end) return FastIlsBdLeg{tt[u * n], br.svc[u], br.emin, d_.tend[w], 0};
    return FastIlsBdLeg{tt[u * n + c], br.svc[u], d_.open[c], d_.close[c],
                        br.svc[c]};
  }
  // True if the visits s[0..len) fit the interbreak rule of vehicle w (true
  // without one).
  // [dot16] from > 0: own route whose saved labels of positions 0..from
  // are those of s (BdRouteInserted); only the rest is computed.
  // npre > 0: positions from + 1..from + npre are those kept by the last
  // BdInsOk (bdx_*).
  bool BdFits(const int* s, int len, int w, int from = 0, int npre = 0) const {
    const FastIlsBreaks* br = BrkOf(w);
    if (br == nullptr || br->xlim < 0) return true;
    const bool own = s == seq_[w].data() && len == static_cast<int>(seq_[w].size());
    if (bdc_ok_.size() < seq_.size()) {
      bdc_ok_.resize(seq_.size(), 0);
      bdc_lab_.resize(seq_.size());
      bdc_cnt_.resize(seq_.size());
      bdc_seq_.resize(seq_.size());
    }
    if (own) bdc_ok_[w] = 0;
    // [dot16] Other routes (not bds_) keep their labels in bdu_* (BdInsOk).
    const bool keep = !own && s != bds_.data();
    if (keep) bdu_ok_ = false;
    FastIlsBdRun run;
    run.Setup(*br, d_.tend[w], &bdw_);
    const int S = run.J + 1;
    std::vector<FastIlsBdLab>* olab = own ? &bdc_lab_[w] : keep ? &bdu_lab_ : nullptr;
    std::vector<int>* ocnt = own ? &bdc_cnt_[w] : keep ? &bdu_cnt_ : nullptr;
    if (olab != nullptr) {
      olab->resize(static_cast<size_t>(len + 2) * S * FastIlsBdRun::C);
      ocnt->resize(static_cast<size_t>(len + 2) * S);
    }
    auto save = [&](int p) {
      if (olab != nullptr) {
        run.Save(olab->data() + static_cast<size_t>(p) * S * FastIlsBdRun::C,
                 ocnt->data() + static_cast<size_t>(p) * S);
      }
    };
    if (own && from > 0) {
      const size_t SC = static_cast<size_t>(S) * FastIlsBdRun::C;
      std::copy(bdx_lab_.begin(), bdx_lab_.begin() + npre * SC,
                bdc_lab_[w].begin() + (from + 1) * SC);
      std::copy(bdx_cnt_.begin(), bdx_cnt_.begin() + npre * S,
                bdc_cnt_[w].begin() + static_cast<size_t>(from + 1) * S);
      from += npre;
      run.Load(bdc_lab_[w].data() + from * SC,
               bdc_cnt_[w].data() + static_cast<size_t>(from) * S);
    } else {
      from = 0;
      run.Begin(d_.tstart[w]);
      save(0);
    }
    int u = from == 0 ? 0 : s[from - 1];
    for (int j = from + 1; j <= len + 1; ++j) {
      const int c = j <= len ? s[j - 1] : 0;
      if (!run.Step(BdLeg(*br, w, u, c, j > len))) return false;
      save(j);
      u = c;
    }
    if (!run.Finish()) return false;
    if (own) {
      bdc_seq_[w].assign(s, s + len);
      bdc_ok_[w] = 1;
    } else if (keep) {
      bdu_seq_.assign(s, s + len);
      bdu_w_ = w;
      bdu_ok_ = true;
    }
    return true;
  }
  // BdFits of the visits s with visit c inserted at gap i, under vehicle w.
  bool BdInsOk(const std::vector<int>& s, int w, int i, int c) const {
    const FastIlsBreaks* br = BrkOf(w);
    if (br == nullptr || br->xlim < 0) return true;
    const int len = s.size();
    const bool own = s.data() == seq_[w].data();
    bdx_ok_ = false;
    if (own && !(static_cast<int>(bdc_ok_.size()) > w && bdc_ok_[w] &&
                 bdc_seq_[w] == s) &&
        !BdRoute(w)) {
      return false;  // the route itself fails: never extended (safe side)
    }
    if (own) {
      FastIlsBdRun run;
      run.Setup(*br, d_.tend[w], &bdw_);
      const size_t S = run.J + 1;
      const FastIlsBdLab* lab = bdc_lab_[w].data();
      const int* cnt = bdc_cnt_[w].data();
      run.Load(lab + i * S * FastIlsBdRun::C, cnt + i * S);
      int u = i == 0 ? 0 : s[i - 1];
      if (!run.Step(BdLeg(*br, w, u, c, false))) return false;
      BdKeep(run, 0, S);
      u = c;
      for (int p = i + 1; p <= len + 1; ++p) {  // old path position p
        const int x = p <= len ? s[p - 1] : 0;
        if (!run.Step(BdLeg(*br, w, u, x, p > len))) return false;
        BdKeep(run, p - i, S);
        if (p <= len &&
            run.Covers(lab + p * S * FastIlsBdRun::C, cnt + p * S)) {
          BdKept(s, w, i, c, p - i + 1);
          return true;
        }
        u = x;
      }
      if (!run.Finish()) return false;
      BdKept(s, w, i, c, len + 2 - i);
      return true;
    }
    if (bdu_ok_ && bdu_w_ == w && bdu_seq_ == s) return BdInsKept(s, w, i, c);
    bds_.assign(s.begin(), s.begin() + i);
    bds_.push_back(c);
    bds_.insert(bds_.end(), s.begin() + i, s.end());
    return BdFits(bds_.data(), bds_.size(), w);
  }
  bool BdRoute(int v) const {
    return BdFits(seq_[v].data(), seq_[v].size(), v);
  }
#include "ortools/constraint_solver/routing_ils_fast_bd_reuse.inc"
  mutable FastIlsBdWork bdw_;
  mutable std::vector<int> bds_;
  mutable std::vector<char> bdc_ok_;
  mutable std::vector<std::vector<FastIlsBdLab>> bdc_lab_;
  mutable std::vector<std::vector<int>> bdc_cnt_;
  mutable std::vector<std::vector<int>> bdc_seq_;
