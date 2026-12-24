// Fragment of class FastSisrSearch (routing_ils_fast_search.inc): constructor.
  FastSisrSearch(const FastIlsData& data, const FastIlsConfig& config,
                 uint64_t seed)
      : d_(data), cfg_(config), rng_(seed) {
    InitLocks();  // [dot14]
    const int n = d_.m + 1;
    const int nv = d_.num_vehicles;
    seq_.assign(nv, {});
    load_.assign(static_cast<size_t>(nv) * d_.num_dims, 0);
    rcost_.assign(nv, 0);
    route_of_.assign(n, -1);
    pos_.assign(n, -1);
    is_touched_.assign(nv, 0);
    bak_seq_.assign(nv, {});
    arc_.assign(nv, {});
    num_classes_ = 0;
    for (const int cls : d_.vehicle_class) {
      num_classes_ = std::max(num_classes_, cls + 1);
    }
    empties_.assign(num_classes_, {});
    empty_idx_.assign(num_classes_, 0);
    fit_.assign(nv + 1, 0);
    prof_on_ = std::getenv("ORT_ILS_FAST_PROFILE") != nullptr;
    symmetric_ = dist_t_ == d_.dist;
    tw_ = d_.has_tw;
    // [patch pd] Pairs use the generic (hetero_, ext_) recreate.
    pd_ = d_.has_pd;
    pdo_ = pd_ && d_.has_pdo;  // [patch pdo]
    run_ = pd_ && d_.run_dim >= 0;
    if (run_) {
      rl_.assign(nv, {0});
      smax_.assign(nv, {0});
      bak_rl_.assign(nv, {0});
      bak_smax_.assign(nv, {0});
    }
    // [patch lifo] Pair order labels (see RebuildPolicy).
    pol_ = pd_ && d_.has_pol;
    if (pol_) {
      lab_.assign(nv, {PolLab{}});
      bak_lab_.assign(nv, {PolLab{}});
      okl_.assign(nv, 2);
      okf_.assign(nv, 2);
      bak_okl_.assign(nv, 2);
      bak_okf_.assign(nv, 2);
      pol_drop_.assign(n, 0);
    }
    // [patch bal] The global span uses the generic (hetero_) recreate.
    gs_ = d_.has_gs;
    hetero_ = d_.num_cost_classes > 1 || d_.has_limit || num_classes_ > 1 ||
              tw_ || pd_ || gs_ || d_.td.on() ||  // [d24a]
              d_.rg.on || d_.uc.on;  // [d25b] [d25c]
    if (gs_) {
      glen_.assign(nv, 0);
      bak_glen_.assign(nv, 0);
      MzipTranspose(d_.gs, n, &gs_t_, &gt_base_);  // [d24c]
      growp_.assign(d_.num_gs_classes, nullptr);
      gcolp_.assign(d_.num_gs_classes, nullptr);
      // gub_[c] >= the length added by inserting c anywhere (lengths >= 0).
      gub_.assign(n, 0);
      const size_t nn = static_cast<size_t>(n) * n;
      for (int gc = 0; gc < d_.num_gs_classes; ++gc) {
        const int64_t* gm = d_.gs.data() + nn * gc;
        for (int c = 1; c < n; ++c) {
          int64_t in = 0, out = 0;
          for (int a = 0; a < n; ++a) {
            in = std::max(in, gm[static_cast<size_t>(a) * n + c]);
            out = std::max(out, gm[static_cast<size_t>(c) * n + a]);
          }
          gub_[c] = std::max(gub_[c], in + out);
        }
      }
    }
    // [patch md] Several length / time matrices.
    multi_len_ = d_.has_limit && d_.num_len_classes > 1;
    multi_time_ = tw_ && d_.num_time_classes > 1;
    if (tw_) {
      es_.assign(nv, {});
      ls_.assign(nv, {});
      bak_es_.assign(nv, {});
      bak_ls_.assign(nv, {});
      tbad_.assign(nv, 0);
      bak_tbad_.assign(nv, 0);
      MzipTranspose(d_.tt, n, &tt_t_, &tt_base_);  // [d24c]
      trowp_.assign(d_.num_time_classes, nullptr);
      tcolp_.assign(d_.num_time_classes, nullptr);
      // [patch soft] Time costs.
      tc_ = d_.has_tcost;
      if (tc_) {
        tcost_.assign(nv, 0);
        twlo_.assign(nv, 0);
        bak_tcost_.assign(nv, 0);
        bak_twlo_.assign(nv, 0);
        tc_c_.resize(n + 2);
        tc_s_.resize(n + 2);
        tc_l_.resize(n + 2);
        tc_seq_.reserve(n + 2);
        for (auto* x : {&t19_lo_, &t19_c_, &t19_s_, &t19_l_, &t19_kp_, &t19_kw_}) {
          x->resize(n + 8);  // [dot19]
        }
      }
      // [patch brk] Driver breaks ([dot12] with span costs, see TimeCostOf).
      brk_ = d_.has_brk;
      if (brk_) {
        bE_.assign(nv, {});
        bL_.assign(nv, {});
        bR_.assign(nv, {});
        bak_bE_.assign(nv, {});
        bak_bL_.assign(nv, {});
        bak_bR_.assign(nv, {});
        int max_k = 1;
        for (const FastIlsBreaks& br : d_.brk) max_k = std::max(max_k, br.nb + 1);
        bf_a_.resize(max_k);
        bf_b_.resize(max_k);
        pb_p_.resize(max_k);
        pb_c_.resize(max_k);
        pb_t_.resize(max_k);
        single_ok_.assign(static_cast<size_t>(num_classes_) * n, 0);
      }
    }
    rlen_.assign(nv, 0);
    bak_rlen_.assign(nv, 0);
    // [patch md] With cost families, csum_ holds per family the arc cost
    // between customers only (depot arcs added by CostUnder).
    fam_mode_ = d_.num_cost_families < d_.num_cost_classes;
    ncs_ = fam_mode_ ? d_.num_cost_families : d_.num_cost_classes;
    csum_.assign(static_cast<size_t>(nv) * ncs_, 0);
    if (fam_mode_) {
      // Compact copies of the start/end arcs of every cost class.
      dep_out_.resize(static_cast<size_t>(d_.num_cost_classes) * n);
      dep_in_.resize(dep_out_.size());
      for (int cc = 0; cc < d_.num_cost_classes; ++cc) {
        const int64_t* dc = d_.Dist(cc);
        for (int a = 0; a < n; ++a) {
          // [d24d] Layout [a * classes + cc]: CostUnder(v, cc) over the
          // classes reads consecutive entries.
          const size_t o = static_cast<size_t>(a) * d_.num_cost_classes + cc;
          dep_out_[o] = dc[a];  // [d24d]
          dep_in_[o] = dc[static_cast<size_t>(a) * n];  // [d24d]
        }
      }
    }
    bak_csum_.assign(csum_.size(), 0);
    rowp_.assign(d_.num_cost_classes, nullptr);
    colp_.assign(d_.num_cost_classes, nullptr);
    // The neighbor-restricted insertion only handles a single cost class
    // without route length limits.
    // [patch] Optional visits, allowed vehicles, limit on the routes.
    // [patch inc] Incompatible visit types use the generic (ext_) recreate.
    inc_ = d_.has_inc;
    ext_ = d_.has_optional || d_.has_allowed || d_.max_routes < nv || pd_ ||
           inc_ || !d_.grp.empty() || d_.rt.on ||  // [dot13] groups [d23a]
           d_.td.on() || d_.rg.on || d_.uc.on;  // [d24a] [d25b] [d25c]
    if (inc_) {
      imask_.assign(nv, 0);
      bak_imask_.assign(nv, 0);
    }
    max_routes_ = d_.max_routes;
    if (d_.has_allowed) {
      rmask_.assign(nv, ~uint64_t{0});
      bak_rmask_.assign(nv, ~uint64_t{0});
      wa_on_ = d_.wa.on;  // [d24b]
    }
    unserved_flag_.assign(n, 0);
    pull_stamp_.assign(n, 0);
    knn_ = hetero_ || ext_ || locks_ ? 0 : std::max(0, cfg_.insert_neighbors);
    if (knn_ > 0) {
      pred_.assign(n, 0);
      succ_.assign(n, 0);
      arcin_.assign(n, 0);
      arcout_.assign(n, 0);
      first_.assign(nv, 0);
      last_.assign(nv, 0);
      nb_out_.assign(static_cast<size_t>(n) * knn_, 0);
      nb_in_.assign(static_cast<size_t>(n) * knn_, 0);
      for (int c = 1; c < n; ++c) {
        const std::vector<int>& adj = d_.neighbors[c];
        const int lim = std::min<int>(knn_, adj.size());
        for (int j = 0; j < lim; ++j) {
          nb_out_[static_cast<size_t>(c) * knn_ + j] = d_.D(c, adj[j]);
          nb_in_[static_cast<size_t>(c) * knn_ + j] = d_.D(adj[j], c);
        }
      }
    }
    bak_arc_.assign(nv, {});
    // [d24c] Transposes of the asymmetric cost matrices only; symmetric_
    // (row c = column c) when there is none (was always false: tested
    // before dist_t_ was filled).
    MzipTranspose(d_.dist, n, &dist_t_, &dt_base_);  // [d24c]
    symmetric_ = MzipAllSymmetric(dt_base_, d_.dist, n);  // [d24c]
    if (d_.has_limit) {
      MzipTranspose(d_.len, n, &len_t_, &lt_base_);  // [d24c]
      lrowp_.assign(d_.num_len_classes, nullptr);
      lcolp_.assign(d_.num_len_classes, nullptr);
    }
    bak_load_.assign(static_cast<size_t>(nv) * d_.num_dims, 0);
    bak_cost_.assign(nv, 0);
    class_stamp_.assign(nv, 0);
    blink_log_ = cfg_.blink_rate > 0 ? std::log1p(-cfg_.blink_rate) : 0.0;
    DrawBlink();
    DjSetup();  // [dot20]
    PaSetup();  // [dot20 pdalt]
    RlSetup();  // [d22c]
    XcSetup();  // [d23b]
    RtSetup();  // [d23a]
    FdSetup();  // [d24d] routing_ils_fast_fd.inc
  }
