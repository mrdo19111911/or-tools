// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): touch /
// revert, SISR ruin, fits and blinks.
  void Touch(int v) {
    if (is_touched_[v]) return;
    is_touched_[v] = 1;
    touched_.push_back(v);
    bak_seq_[v] = seq_[v];
    bak_arc_[v] = arc_[v];
    bak_cost_[v] = rcost_[v];
    bak_rlen_[v] = rlen_[v];
    if (xl_on_) [[unlikely]] XlDirty(v);  // [d24a]
    if (gs_) bak_glen_[v] = glen_[v];  // [patch bal]
    if (d_.has_allowed) bak_rmask_[v] = rmask_[v];
    if (inc_) bak_imask_[v] = imask_[v];  // [patch inc]
    if (hetero_) {
      const size_t o = static_cast<size_t>(v) * ncs_;
      std::copy_n(&csum_[o], ncs_, &bak_csum_[o]);
    }
    if (tw_) {
      bak_es_[v] = es_[v];
      bak_ls_[v] = ls_[v];
      bak_tbad_[v] = tbad_[v];
      if (tc_) {
        bak_tcost_[v] = tcost_[v];
        bak_twlo_[v] = twlo_[v];
      }
      if (brk_) {  // [patch brk]
        bak_bE_[v] = bE_[v];
        bak_bL_[v] = bL_[v];
        bak_bR_[v] = bR_[v];
      }
    }
    if (run_) {
      bak_rl_[v] = rl_[v];
      bak_smax_[v] = smax_[v];
      if (md_on_) [[unlikely]] MdTouch(v);  // [d23c]
    }
    if (pol_) {  // [patch lifo]
      bak_lab_[v] = lab_[v];
      bak_okl_[v] = okl_[v];
      bak_okf_[v] = okf_[v];
    }
    for (int k = 0; k < d_.num_dims; ++k) {
      bak_load_[v * d_.num_dims + k] = load_[v * d_.num_dims + k];
    }
  }
  void Revert() {
    for (const int v : touched_) {
      seq_[v].swap(bak_seq_[v]);
      arc_[v].swap(bak_arc_[v]);
      rcost_[v] = bak_cost_[v];
      rlen_[v] = bak_rlen_[v];
      if (xl_on_) [[unlikely]] XlDirty(v);  // [d24a]
      if (gs_) glen_[v] = bak_glen_[v];  // [patch bal]
      if (d_.has_allowed) rmask_[v] = bak_rmask_[v];
      if (inc_) imask_[v] = bak_imask_[v];  // [patch inc]
      if (hetero_) {
        const size_t o = static_cast<size_t>(v) * ncs_;
        std::copy_n(&bak_csum_[o], ncs_, &csum_[o]);
      }
      if (tw_) {
        es_[v].swap(bak_es_[v]);
        ls_[v].swap(bak_ls_[v]);
        tbad_[v] = bak_tbad_[v];
        if (tc_) {
          tcost_[v] = bak_tcost_[v];
          twlo_[v] = bak_twlo_[v];
        }
        if (brk_) {  // [patch brk]
          bE_[v].swap(bak_bE_[v]);
          bL_[v].swap(bak_bL_[v]);
          bR_[v].swap(bak_bR_[v]);
        }
      }
      if (run_) {
        rl_[v].swap(bak_rl_[v]);
        smax_[v].swap(bak_smax_[v]);
        if (md_on_) [[unlikely]] MdRevert(v);  // [d23c]
      }
      if (pol_) {  // [patch lifo]
        lab_[v].swap(bak_lab_[v]);
        okl_[v] = bak_okl_[v];
        okf_[v] = bak_okf_[v];
      }
      for (int k = 0; k < d_.num_dims; ++k) {
        load_[v * d_.num_dims + k] = bak_load_[v * d_.num_dims + k];
      }
      UpdatePositions(v);
    }
    // [patch] Left-out visits pulled by the ruin stay out.
    for (const int c : pulled_) route_of_[c] = -1;
    if (rl_on_) [[unlikely]] RlRevert();  // [d22c]
    if (pa_any_) [[unlikely]] PaRevert();  // [dot20 pdalt]
  }
  void RemoveCustomer(int v, int c) {
    route_of_[c] = -1;
    removed_.push_back(c);
    for (int k = 0; k < d_.num_dims; ++k) {
      load_[v * d_.num_dims + k] -= d_.demand[c * d_.num_dims + k];
    }
  }

  // SISR ruin: adjacent string removal (string or split string).
  void Ruin() {
    removed_.clear();
    emptied_.clear();
    pulled_.clear();
    rl_taken_.clear();  // [d22c]
    const int non_empty = active_.size();
    if (non_empty == 0 && unserved_.empty()) return;
    ++ruin_stamp_;
    const double avg_card = static_cast<double>(d_.m) / std::max(non_empty, 1);
    const double ls_max = std::min(cfg_.max_string, avg_card);
    const double ks_max = 4.0 * RsAvg(avg_card) / (1.0 + ls_max) - 1.0;  // [d24e]
    const int ks =
        static_cast<int>(std::floor(1.0 + Uniform() * std::max(ks_max, 0.0)));
    const int seed = PopRuinSeed();  // [d23g] 1 + RandInt(d_.m) if no seams
    int ruined = 0;
    const std::vector<int>& adj = d_.neighbors[seed];
    for (int i = -1; i < static_cast<int>(adj.size()) && ruined < ks; ++i) {
      const int c = i < 0 ? seed : adj[i];
      const int v = route_of_[c];
      if (v < 0) {
        // [patch] A left-out optional visit close to the seed gets a chance
        // to come back.
        if (unserved_flag_[c] == 1 && pull_stamp_[c] != ruin_stamp_) {
          pull_stamp_[c] = ruin_stamp_;
          pulled_.push_back(c);
          removed_.push_back(c);
          // [patch pdo] A left-out pair comes back whole.
          if (pdo_) {
            const int sib = d_.sibling[c];
            if (sib != 0) {
              pull_stamp_[sib] = ruin_stamp_;
              pulled_.push_back(sib);
              removed_.push_back(sib);
            }
          }
          if (!d_.grp.empty() && d_.grp[c] != 0) [[unlikely]] {
            PullGroupMates(c);  // [dot17] a left-out group comes back whole
          }
        }
        continue;
      }
      if (is_touched_[v]) continue;
      if (locks_ && lkc_[c]) [[unlikely]] continue;  // [dot14]
      const int off = lk_[v];  // [dot14] locked first visits kept
      const int len = static_cast<int>(seq_[v].size()) - off;
      const double lt_max = std::min<double>(len, ls_max);
      int l = static_cast<int>(std::floor(1.0 + Uniform() * lt_max));
      l = std::clamp(l, 1, len);
      Touch(v);
      if (l < len && Uniform() < cfg_.split_rate) {
        SplitStringRemoval(v, pos_[c], l, off);
      } else {
        StringRemoval(v, pos_[c], l, off);
      }
      if (pd_) RemoveSiblings(v);
      if (!d_.grp.empty()) [[unlikely]] RemoveGroupMates(v);  // [dot13]
      if (rl_on_) [[unlikely]] RlFixRuin(v);  // [d22c]
      if (rt_on_) [[unlikely]] RtFixRuin(v);  // [d23a]
      if (rg_on_) [[unlikely]] RgFixRuin(v);  // [d25b]
      if (d_.stock) [[unlikely]] SlFixRuin(v);  // [d25e]
      RebuildArcs(v);
      if (seq_[v].empty()) {
        emptied_.push_back(v);
        --used_;
      }
      ++ruined;
    }
    if (md_on_) [[unlikely]] MdRouteRuin();  // [d23c2]
  }
  // [patch pd] Removes from route v the visits whose pair sibling was just
  // removed (a pair is always on one route).
  void RemoveSiblings(int v) {
    std::vector<int>& s = seq_[v];
    int out = 0;
    for (const int c : s) {
      const int sib = d_.sibling[c];
      if (sib != 0 && route_of_[sib] < 0) {
        RemoveCustomer(v, c);
      } else {
        s[out++] = c;
      }
    }
    s.resize(out);
  }
  void StringRemoval(int v, int p, int l, int off) {
    std::vector<int>& s = seq_[v];
    const int len = s.size();
    const int lo = std::max(off, p - l + 1);
    const int hi = std::min(p, len - l);
    const int start = lo + RandInt(hi - lo + 1);
    for (int i = start; i < start + l; ++i) RemoveCustomer(v, s[i]);
    s.erase(s.begin() + start, s.begin() + start + l);
  }
  void SplitStringRemoval(int v, int p, int l, int off) {
    std::vector<int>& s = seq_[v];
    const int len = s.size();
    const int max_kept = len - off - l;
    int kept = 1;
    while (kept < max_kept && Uniform() > cfg_.split_depth) ++kept;
    const int w = l + kept;
    const int lo = std::max(off, p - w + 1);
    const int hi = std::min(p, len - w);
    const int start = lo + RandInt(hi - lo + 1);
    const int before = RandInt(l + 1);  // removed visits before kept block
    int out = start;
    for (int i = start; i < start + w; ++i) {
      if (i - start < before || i - start >= before + kept) {
        RemoveCustomer(v, s[i]);
      } else {
        s[out++] = s[i];
      }
    }
    s.erase(s.begin() + out, s.begin() + start + w);
  }

  void SortRemoved() {
    const int r = RandInt(11);
    if (r < 4) {
      std::shuffle(removed_.begin(), removed_.end(), rng_);
    } else if (r < 8) {
      std::sort(removed_.begin(), removed_.end(), [this](int a, int b) {
        return d_.demand_key[a] > d_.demand_key[b];
      });
    } else if (r < 10) {
      const int64_t* key = d_.depot_key.data();
      std::sort(removed_.begin(), removed_.end(),
                [key](int a, int b) { return key[a] > key[b]; });
    } else {
      const int64_t* key = d_.depot_key.data();
      std::sort(removed_.begin(), removed_.end(),
                [key](int a, int b) { return key[a] < key[b]; });
    }
    if (op_on_) [[unlikely]] OpSort();  // [d25h]
    if (op_on_) [[unlikely]] PsBegin();  // [d25k]
    if (!d_.grp.empty()) [[unlikely]] GroupsTogether();  // [dot13]
    if (rt_on_) [[unlikely]] RtSort();  // [d23a] providers first
    if (type_order_) {
      // [patch inc] Initial completion: visits grouped by type, those
      // incompatible with the most types first (they open their own routes
      // before the others fill them), visits without type last.
      auto key = [this](int c) -> int {
        const uint64_t b = d_.ibit[c];
        if (b == 0) return -1;
        int k = 0;
        for (uint64_t x = d_.ibad[c]; x != 0; x &= x - 1) k += 64;
        for (uint64_t x = b; (x & 1) == 0; x >>= 1) ++k;
        return k;
      };
      std::stable_sort(removed_.begin(), removed_.end(),
                       [&key](int a, int b) { return key(a) > key(b); });
    }
    if (d_.stock) [[unlikely]] SlSort();  // [d25e]
    if (rg_on_ || rgb_on_) [[unlikely]] RgBegin();  // [d25b] stations last
  }
  int FitsFlag(int v, int c) const {
    bool f = true;
    for (int k = 0; k < d_.num_dims; ++k) {
      f &= load_[v * d_.num_dims + k] + d_.demand[c * d_.num_dims + k] <=
           d_.capacity[v * d_.num_dims + k];
    }
    return f;
  }
  void RebuildActive() {
    active_.clear();
    opened_.clear();
    for (std::vector<int>& e : empties_) e.clear();
    std::fill(empty_idx_.begin(), empty_idx_.end(), 0);
    for (int v = 0; v < d_.num_vehicles; ++v) {
      if (Closed(v)) [[unlikely]] continue;  // [dot14] nothing inserted
      if (seq_[v].empty()) {
        empties_[d_.vehicle_class[v]].push_back(v);
      } else {
        active_.push_back(v);
      }
    }
  }
  bool Fits(int v, int c) const {
    for (int k = 0; k < d_.num_dims; ++k) {
      if (load_[v * d_.num_dims + k] + d_.demand[c * d_.num_dims + k] >
          d_.capacity[v * d_.num_dims + k]) {
        return false;
      }
    }
    return true;
  }
  // Blinks: returns true if the current insertion position must be skipped.
  bool Blink() {
    if (blink_left_ > 0) {
      --blink_left_;
      return false;
    }
    DrawBlink();
    return true;
  }
