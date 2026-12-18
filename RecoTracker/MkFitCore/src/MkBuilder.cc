#include <memory>
#include <limits>
#include <algorithm>
#include <stdexcept>

#include "RecoTracker/MkFitCore/interface/cms_common_macros.h"

#include "RecoTracker/MkFitCore/interface/MkBuilder.h"
#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"
#include "RecoTracker/MkFitCore/interface/binnor.h"

#include "Pool.h"
#include "CandCloner.h"
#include "FindingFoos.h"
#include "MkFitter.h"
#include "MkFinder.h"
#include "MkFinderV2p2.h"
#include "PropagationMPlex.h"

#ifdef MKFIT_STANDALONE
#include "RecoTracker/MkFitCore/standalone/Event.h"
#include "RecoTracker/MkFitCore/standalone/V2p2Diag.h"
#endif

#ifdef MKFIT_TRACE
#include "RecoTracker/MkFitCore/interface/TraceStore.h"
#include "TraceConversions.h"
#endif

//#define DEBUG
#include "Debug.h"
//#define DEBUG_FINAL_FIT
//#define DEBUG_FIT

#include "oneapi/tbb/parallel_for.h"
#include "oneapi/tbb/parallel_for_each.h"
#include "MkFitTbb.h"

namespace mkfit {

  //==============================================================================
  // Execution context -- Pools of helper objects
  //==============================================================================

  struct ExecutionContext {
    ExecutionContext() = default;
    ~ExecutionContext() = default;

    Pool<CandCloner> m_cloners;
    Pool<MkFitter> m_fitters;
    Pool<MkFinder> m_finders;
    Pool<MkFinderV2p2> m_findersV2p2;

    void populate(int n_thr) {
      m_cloners.populate(n_thr - m_cloners.size());
      m_fitters.populate(n_thr - m_fitters.size());
      m_finders.populate(n_thr - m_finders.size());
      m_findersV2p2.populate(n_thr - m_findersV2p2.size());
    }

    void clear() {
      m_cloners.clear();
      m_fitters.clear();
      m_finders.clear();
      m_findersV2p2.clear();
    }
  };

  CMS_SA_ALLOW ExecutionContext g_exe_ctx;

#ifdef MKFIT_TRACE
  //==============================================================================
  // Trace of findTracksStandardv2p2()
  //==============================================================================

  namespace {
    // Before the search: a new stage per seed, rooted at the seed's single TrackCand.
    void trace_begin_v2p2_search(TraceStore *tr, EventOfCombCandidates &eoccs, SteeringParams::IterationType_e dir) {
      // trace_end_v2p2_search() marks the best candidate of the backward search as final. The gate can
      // replace that candidate afterwards, in the post-search filter, and the trace would describe a track
      // that is not exported.
      if (dir == SteeringParams::IT_BkwSearch && eoccs.hasBkwSearchGate())
        throw std::runtime_error(
            "MkBuilder::findTracksStandardv2p2: tracing does not support the backward-search gate");
      for (int i = 0; i < eoccs.size(); ++i) {
        CombCandidate &cc = eoccs[i];
        assert(cc.size() == 1 && "CombCandidate expected to have a single TrackCand at this point");
        if (cc.m_trace_meta_id == -1)
          cc.m_trace_meta_id = tr->trace_new_cand_meta(tr->tr_event_id(), cc.seed_origin_index());
        TrackCand &tc = cc.front();
        auto [stage_id, state_id] = tr->trace_new_cand_stage_and_state(
            cc.m_trace_meta_id, cc.m_trace_stage_id, dir, cc.pickupLayer(), track2bivec3(tc), tc.state());
        cc.m_trace_stage_id = stage_id;
        tc.m_trace_state_id = state_id;
        tr->tr_candmeta(cc.m_trace_meta_id).stage_ids[dir] = stage_id;
      }
    }

    // After the search: mark each seed's best candidate and its ancestry as the final path; after the
    // forward search also record the candidate's rank history, stop reason and hits in the meta.
    void trace_end_v2p2_search(TraceStore *tr, EventOfCombCandidates &eoccs, SteeringParams::IterationType_e dir) {
      for (int i = 0; i < eoccs.size(); ++i) {
        CombCandidate &cc = eoccs[i];
        assert(!cc.empty());
        const TrackCand &bcand = cc.front();
        auto &cstate = tr->tr_candstate(bcand.m_trace_state_id);
        tr->tr_candstage(cc.m_trace_stage_id).final_state_id = cstate.id;
        cstate.on_final_path = true;
        if (dir == SteeringParams::IT_FwdSearch) {
          auto &cmeta = tr->tr_candmeta(cstate.meta_id);
          cmeta.fwd_rank_max = bcand.m_rank_max;
          cmeta.fwd_rank_max_layer = bcand.m_rank_max_layer;
          cmeta.fwd_rank_over_layer = bcand.m_rank_over_layer;
          cmeta.fwd_stop_reason = bcand.stopReason();
          cmeta.fwd_hits_hash = hits_hash(bcand.exportTrack());
        }
        for (int pid = cstate.parent_id; pid >= 0;) {
          auto &pstate = tr->tr_candstate(pid);
          pstate.on_final_path = true;
          pid = pstate.parent_id;
        }
      }
    }
  }  // namespace
#endif

  //==============================================================================
  // Track scorers of MkFinderV2p2
  //==============================================================================

  namespace {
    // For the final pick of the forward search, where score_in is the summed
    // layer-step score of the search (V2p2Score.h). It compares candidates of one
    // seed only, since that sum starts at 0 at pickup
    // (MkFinderV2p2::awaken_candidates()).
    float trackScoreV2p2Llh(const TrackScoreInput &in) {
      namespace po = Config::V2p2::Policy;
      return in.score_in - po::final_pick_hole_penalty * in.n_inside_holes -
             po::final_pick_tail_penalty * in.n_tail_holes;
    }

    CMS_SA_ALLOW struct register_v2p2_track_scorers {
      register_v2p2_track_scorers() { IterationConfig::register_track_scorer("v2p2:llh", trackScoreV2p2Llh); }
    } rv2p2ts_instance;
  }  // namespace

}  // end namespace mkfit

//------------------------------------------------------------------------------

namespace {
  using namespace mkfit;

  // Region of seed indices processed in a single TBB parallel for.
  struct RegionOfSeedIndices {
    int m_reg_beg, m_reg_end;

    RegionOfSeedIndices(const std::vector<int> &seedEtaSeparators, int region) {
      m_reg_beg = (region == 0) ? 0 : seedEtaSeparators[region - 1];
      m_reg_end = seedEtaSeparators[region];
    }

    int count() const { return m_reg_end - m_reg_beg; }

    tbb::blocked_range<int> tbb_blk_rng_std(int thr_hint = -1) const {
      if (thr_hint < 0)
        thr_hint = Config::numSeedsPerTask;
      return tbb::blocked_range<int>(m_reg_beg, m_reg_end, thr_hint);
    }
  };

#ifdef DEBUG
  [[maybe_unused]] void pre_prop_print(int ilay, MkBase *fir) {
    const float pt = 1.f / fir->getPar(0, 0, 3);
    std::cout << "propagate to lay=" << ilay << " start from x=" << fir->getPar(0, 0, 0)
              << " y=" << fir->getPar(0, 0, 1) << " z=" << fir->getPar(0, 0, 2)
              << " r=" << hipo(fir->getPar(0, 0, 0), fir->getPar(0, 0, 1))
              << " px=" << pt * std::cos(fir->getPar(0, 0, 4)) << " py=" << pt * std::sin(fir->getPar(0, 0, 4))
              << " pz=" << pt / std::tan(fir->getPar(0, 0, 5)) << " pT=" << pt << std::endl;
  }

  [[maybe_unused]] void post_prop_print(int ilay, MkBase *fir) {
    std::cout << "propagate to lay=" << ilay << " arrive at x=" << fir->getPar(0, 1, 0) << " y=" << fir->getPar(0, 1, 1)
              << " z=" << fir->getPar(0, 1, 2) << " r=" << hipo(fir->getPar(0, 1, 0), fir->getPar(0, 1, 1))
              << std::endl;
  }

  void print_seed(const Track &seed) {
    std::cout << "MX - found seed with label=" << seed.label() << " nHits=" << seed.nFoundHits()
              << " chi2=" << seed.chi2() << " posEta=" << seed.posEta() << " posPhi=" << seed.posPhi()
              << " posR=" << seed.posR() << " posZ=" << seed.z() << " pT=" << seed.pT() << std::endl;
  }

  void print_seed2(const TrackCand &seed) {
    std::cout << "MX - found seed with nFoundHits=" << seed.nFoundHits() << " chi2=" << seed.chi2() << " x=" << seed.x()
              << " y=" << seed.y() << " z=" << seed.z() << " px=" << seed.px() << " py=" << seed.py()
              << " pz=" << seed.pz() << " pT=" << seed.pT() << std::endl;
  }

  [[maybe_unused]] void print_seeds(const TrackVec &seeds) {
    std::cout << "found total seeds=" << seeds.size() << std::endl;
    for (auto &&seed : seeds) {
      print_seed(seed);
    }
  }

  [[maybe_unused]] void print_seeds(const EventOfCombCandidates &event_of_comb_cands) {
    for (int iseed = 0; iseed < event_of_comb_cands.size(); iseed++) {
      print_seed2(event_of_comb_cands[iseed].front());
    }
  }
#endif

#ifdef RNT_DUMP_MkF_SelHitIdcs
  constexpr bool alwaysUseHitSelectionV2 = true;
#else
  constexpr bool alwaysUseHitSelectionV2 = false;
#endif
}  // end unnamed namespace

//------------------------------------------------------------------------------
// Constructor and destructor
//------------------------------------------------------------------------------

namespace mkfit {

  std::unique_ptr<MkBuilder> MkBuilder::make_builder(bool silent) { return std::make_unique<MkBuilder>(silent); }

  void MkBuilder::populate() { g_exe_ctx.populate(Config::numThreadsFinder); }
  void MkBuilder::clear() { g_exe_ctx.clear(); }

  std::pair<int, int> MkBuilder::max_hits_layer(const EventOfHits &eoh) const {
    int maxN = 0;
    int maxL = 0;
    for (int l = 0; l < eoh.nLayers(); ++l) {
      int lsize = eoh[l].nHits();
      if (lsize > maxN) {
        maxN = lsize;
        maxL = eoh[l].layer_id();
      }
    }
    return {maxN, maxL};
  }

  int MkBuilder::total_cands() const {
    int res = 0;
    for (int i = 0; i < m_event_of_comb_cands.size(); ++i)
      res += m_event_of_comb_cands[i].size();
    return res;
  }

  //------------------------------------------------------------------------------
  // Common functions
  //------------------------------------------------------------------------------

  void MkBuilder::begin_event(MkJob *job, Event *ev, const char *build_type, TraceStore *trace) {
    m_cands_from_v2p2 = false;
    m_nan_n_silly_per_layer_count = 0;

    m_job = job;
    m_event = ev;
    m_trace = trace;
#if defined(MKFIT_TRACE) && defined(MKFIT_STANDALONE)
    if (m_trace == nullptr)
      m_trace = ev;
#endif

    m_seedEtaSeparators.resize(m_job->num_regions());
    m_seedMinLastLayer.resize(m_job->num_regions());
    m_seedMaxLastLayer.resize(m_job->num_regions());

    for (int i = 0; i < m_job->num_regions(); ++i) {
      m_seedEtaSeparators[i] = 0;
      m_seedMinLastLayer[i] = 9999;
      m_seedMaxLastLayer[i] = 0;
    }

    if (!m_silent) {
      std::cout << "MkBuilder building tracks with '" << build_type << "'"
                << ", iteration_index=" << job->m_iter_config.m_iteration_index
                << ", track_algorithm=" << job->m_iter_config.m_track_algorithm << std::endl;
    }
  }

  void MkBuilder::end_event() {
    m_job = nullptr;
    m_event = nullptr;
    m_trace = nullptr;
  }

  void MkBuilder::release_memory() {
    TrackVec tmp;
    m_tracks.swap(tmp);
    m_event_of_comb_cands.releaseMemory();
  }

  void MkBuilder::import_seeds(const TrackVec &in_seeds,
                               const bool seeds_sorted,
                               std::function<insert_seed_foo> insert_seed) {
    // bool debug = true;

    const int size = in_seeds.size();

    IterationSeedPartition part(size);
    std::vector<unsigned> ranks;
    if (!seeds_sorted) {
      // We don't care about bins in phi, use low N to reduce overall number of bins.
      axis_pow2_u1<float, unsigned short, 10, 4> ax_phi(-Const::PI, Const::PI);
      axis<float, unsigned short, 8, 8> ax_eta(-3.0, 3.0, 64u);
      binnor<unsigned int, decltype(ax_phi), decltype(ax_eta), 20, 12> phi_eta_binnor(ax_phi, ax_eta);
      part.m_phi_eta_foo = [&](float phi, float eta) { phi_eta_binnor.register_entry_safe(phi, eta); };

      phi_eta_binnor.begin_registration(size);
      m_job->m_iter_config.m_seed_partitioner(m_job->m_trk_info, in_seeds, m_job->m_event_of_hits, part);
      phi_eta_binnor.finalize_registration();
      ranks.swap(phi_eta_binnor.m_ranks);
    } else {
      m_job->m_iter_config.m_seed_partitioner(m_job->m_trk_info, in_seeds, m_job->m_event_of_hits, part);
    }

    for (int i = 0; i < size; ++i) {
      int j = seeds_sorted ? i : ranks[i];
      int reg = part.m_region[j];
      ++m_seedEtaSeparators[reg];
    }

    // Sum up region counts to contain actual ending indices and prepare insertion cursors.
    // Fix min/max layers.
    std::vector<int> seed_cursors(m_job->num_regions());
    for (int reg = 1; reg < m_job->num_regions(); ++reg) {
      seed_cursors[reg] = m_seedEtaSeparators[reg - 1];
      m_seedEtaSeparators[reg] += m_seedEtaSeparators[reg - 1];
    }

    // Actually imports seeds, detect last-hit layer range per region.
    for (int i = 0; i < size; ++i) {
      int j = seeds_sorted ? i : ranks[i];
      int reg = part.m_region[j];
      const Track &seed = in_seeds[j];
      insert_seed(seed, j, reg, seed_cursors[reg]++);

      HitOnTrack hot = seed.getLastHitOnTrack();
      m_seedMinLastLayer[reg] = std::min(m_seedMinLastLayer[reg], hot.layer);
      m_seedMaxLastLayer[reg] = std::max(m_seedMaxLastLayer[reg], hot.layer);
    }

    // Fix min/max layers
    for (int reg = 0; reg < m_job->num_regions(); ++reg) {
      if (m_seedMinLastLayer[reg] == 9999)
        m_seedMinLastLayer[reg] = -1;
      if (m_seedMaxLastLayer[reg] == 0)
        m_seedMaxLastLayer[reg] = -1;
    }

    // clang-format off
    dprintf("MkBuilder::import_seeds finished import of %d seeds (last seeding layer min, max):\n"
            "  ec- = %d(%d,%d), t- = %d(%d,%d), brl = %d(%d,%d), t+ = %d(%d,%d), ec+ = %d(%d,%d).\n",
            size,
            m_seedEtaSeparators[0],                          m_seedMinLastLayer[0], m_seedMaxLastLayer[0],
            m_seedEtaSeparators[1] - m_seedEtaSeparators[0], m_seedMinLastLayer[1], m_seedMaxLastLayer[1],
            m_seedEtaSeparators[2] - m_seedEtaSeparators[1], m_seedMinLastLayer[2], m_seedMaxLastLayer[2],
            m_seedEtaSeparators[3] - m_seedEtaSeparators[2], m_seedMinLastLayer[3], m_seedMaxLastLayer[3],
            m_seedEtaSeparators[4] - m_seedEtaSeparators[3], m_seedMinLastLayer[4], m_seedMaxLastLayer[4]);
    // dcall(print_seeds(m_event_of_comb_cands));
    // clang-format on
  }

  //------------------------------------------------------------------------------

  int MkBuilder::filter_comb_cands(filter_candidates_func filter,
                                   bool attempt_all_cands,
                                   std::vector<signed char> *filter_mask,
                                   std::vector<signed char> *gate_mask) {
    EventOfCombCandidates &eoccs = m_event_of_comb_cands;
    int i = 0, place_pos = 0;

    dprintf("MkBuilder::filter_comb_cands Entering filter size eoccs.size=%d\n", eoccs.size());

    // After the backward search, with its gate on, the best candidate must add found hits on enough
    // pixel layers, else the candidate from before the search replaces it (cms-sw#52015). The other
    // candidates are not tried against the gate.
    const bool bkw_gate = eoccs.cands_in_backward_rep() && eoccs.hasBkwSearchGate();

    std::vector<int> removed_cnts(m_job->num_regions());
    while (i < eoccs.size()) {
      const int seed = eoccs[i].seed_origin_index();
      if (eoccs.cands_in_backward_rep() && !eoccs.bestCandsRepacked())
        eoccs[i].repackCandPostBkwSearch(0);
      if (bkw_gate) {
        const bool kept = eoccs.passesBkwSearchGate(i, eoccs[i].front(), m_job->m_trk_info);
        if (!kept)
          eoccs.restorePreBkwSearchCand(i);  // leaves one candidate
        if (gate_mask)
          gate_mask->at(seed) = kept ? 1 : 0;
      }
      bool passed = filter(eoccs[i].front(), *m_job);
      int passed_idx = passed ? 0 : -1;

      if (!passed && attempt_all_cands) {
        for (int j = 1; j < (int)eoccs[i].size(); ++j) {
          if (eoccs.cands_in_backward_rep())
            eoccs[i].repackCandPostBkwSearch(j);
          if (filter(eoccs[i][j], *m_job)) {
            eoccs[i][0] = eoccs[i][j];  // overwrite front, no need to std::swap() them
            passed = true;
            passed_idx = j;
            break;
          }
        }
      }
      if (filter_mask)
        filter_mask->at(seed) = passed_idx;
      if (passed) {
        if (place_pos != i)
          std::swap(eoccs[place_pos], eoccs[i]);
        ++place_pos;
      } else {
        assert(eoccs[i].front().getEtaRegion() < m_job->num_regions());
        ++removed_cnts[eoccs[i].front().getEtaRegion()];
      }
      ++i;
    }

    int n_removed = 0;
    for (int reg = 0; reg < m_job->num_regions(); ++reg) {
      dprintf("MkBuilder::filter_comb_cands reg=%d: n_rem_was=%d removed_in_r=%d n_rem=%d, es_was=%d es_new=%d\n",
              reg,
              n_removed,
              removed_cnts[reg],
              n_removed + removed_cnts[reg],
              m_seedEtaSeparators[reg],
              m_seedEtaSeparators[reg] - n_removed - removed_cnts[reg]);

      n_removed += removed_cnts[reg];
      m_seedEtaSeparators[reg] -= n_removed;
    }

    eoccs.resizeAfterFiltering(n_removed);

    dprintf("MkBuilder::filter_comb_cands n_removed = %d, eoccs.size=%d\n", n_removed, eoccs.size());

    return n_removed;
  }

  void MkBuilder::find_min_max_hots_size() {
    const EventOfCombCandidates &eoccs = m_event_of_comb_cands;
    int min[5], max[5], gmin = 0, gmax = 0;
    int i = 0;
    for (int reg = 0; reg < 5; ++reg) {
      min[reg] = 9999;
      max[reg] = 0;
      for (; i < m_seedEtaSeparators[reg]; i++) {
        min[reg] = std::min(min[reg], eoccs[i].hotsSize());
        max[reg] = std::max(max[reg], eoccs[i].hotsSize());
      }
      gmin = std::max(gmin, min[reg]);
      gmax = std::max(gmax, max[reg]);
    }
    // clang-format off
    printf("MkBuilder::find_min_max_hots_size MIN %3d -- [ %3d | %3d | %3d | %3d | %3d ]   "
           "MAX %3d -- [ %3d | %3d | %3d | %3d | %3d ]\n",
           gmin, min[0], min[1], min[2], min[3], min[4],
           gmax, max[0], max[1], max[2], max[3], max[4]);
    // clang-format on
  }

  void MkBuilder::select_best_comb_cands(bool clear_m_tracks, bool remove_missing_hits) {
    if (clear_m_tracks)
      m_tracks.clear();
    export_best_comb_cands(m_tracks, remove_missing_hits);
  }

  void MkBuilder::export_best_comb_cands(TrackVec &out_vec, bool remove_missing_hits) {
    const EventOfCombCandidates &eoccs = m_event_of_comb_cands;
    out_vec.reserve(out_vec.size() + eoccs.size());
    for (int i = 0; i < eoccs.size(); i++) {
      // Take the first candidate, if it exists.
      if (!eoccs[i].empty()) {
        const TrackCand &bcand = eoccs[i].front();
        out_vec.emplace_back(bcand.exportTrack(remove_missing_hits));
#ifdef MKFIT_TRACE
        // Only the v2p2 path assigns trace states (MkFinderV2p2,
        // findTracksStandardv2p2()); for the other finders m_trace_state_id
        // stays -1, and tr_candstate() does not check its index. Without a
        // store no state has an id.
        if (m_trace && bcand.m_trace_state_id >= 0) {
          auto &cs = m_trace->tr_candstate(bcand.m_trace_state_id);
          auto &cm = m_trace->tr_candmeta(cs.meta_id);
          cm.global_seed = m_trace->tr_seed_label(cm.seed);
          cm.cand = out_vec.size() - 1;
        }
#endif
      }
    }
  }

  void MkBuilder::export_best_comb_cands_to_slots(TrackVec &slots, bool remove_missing_hits) const {
    const EventOfCombCandidates &eoccs = m_event_of_comb_cands;
    assert(!eoccs.cands_in_backward_rep() || eoccs.bestCandsRepacked());
    for (int i = 0; i < eoccs.size(); i++) {
      if (!eoccs[i].empty())
        slots.at(eoccs[i].seed_origin_index()) = eoccs[i].front().exportTrack(remove_missing_hits);
    }
  }

  void MkBuilder::export_tracks(TrackVec &out_vec) {
    out_vec.reserve(out_vec.size() + m_tracks.size());
    for (auto &t : m_tracks) {
      out_vec.emplace_back(t);
    }
  }

  void MkBuilder::import_tracks(const TrackVec &in_vec) {
    m_tracks.clear();
    m_tracks.reserve(in_vec.size());
    for (const auto &it : in_vec)
      m_tracks.emplace_back(it);
  };

  //------------------------------------------------------------------------------
  // PrepareSeeds
  //------------------------------------------------------------------------------

  void MkBuilder::seed_post_cleaning(TrackVec &tv) {
    if constexpr (Const::nan_n_silly_check_seeds) {
      int count = 0;

      for (int i = 0; i < (int)tv.size(); ++i) {
        bool silly = tv[i].hasSillyValues(Const::nan_n_silly_print_bad_seeds,
                                          Const::nan_n_silly_fixup_bad_seeds,
                                          "Post-cleaning seed silly value check and fix");
        if (silly) {
          ++count;
          if constexpr (Const::nan_n_silly_remove_bad_seeds) {
            // XXXX MT
            // Could do somethin smarter here: set as Stopped ?  check in seed cleaning ?
            tv.erase(tv.begin() + i);
            --i;
          }
        }
      }

      if (count > 0 && !m_silent) {
        printf("Nan'n'Silly detected %d silly seeds (fix=%d, remove=%d).\n",
               count,
               Const::nan_n_silly_fixup_bad_seeds,
               Const::nan_n_silly_remove_bad_seeds);
      }
    }
  }

  //------------------------------------------------------------------------------
  // FindTracksCombinatorial: seed loading (clone engine and MkFinderV2p2), the clone engine's layer helpers
  //------------------------------------------------------------------------------

  void MkBuilder::find_tracks_load_seeds(const TrackVec &in_seeds, const bool seeds_sorted) {
    // This will sort seeds according to iteration configuration.
    assert(!in_seeds.empty());
    m_tracks.clear();

    m_event_of_comb_cands.reset((int)in_seeds.size(), m_job->max_max_cands());

    import_seeds(in_seeds, seeds_sorted, [&](const Track &seed, int seed_idx, int region, int pos) {
      m_event_of_comb_cands.insertSeed(seed, seed_idx, m_job->steering_params(region).m_track_scorer, region, pos);
    });
  }

  int MkBuilder::find_tracks_unroll_candidates(std::vector<std::pair<int, int>> &seed_cand_vec,
                                               int start_seed,
                                               int end_seed,
                                               int layer,
                                               int prev_layer,
                                               bool pickup_only,
                                               SteeringParams::IterationType_e iteration_dir) {
    int silly_count = 0;

    seed_cand_vec.clear();

    auto &iter_params = (iteration_dir == SteeringParams::IT_BkwSearch) ? m_job->m_iter_config.m_backward_params
                                                                        : m_job->m_iter_config.m_params;

    for (int iseed = start_seed; iseed < end_seed; ++iseed) {
      CombCandidate &ccand = m_event_of_comb_cands[iseed];

      if (ccand.state() == CombCandidate::Dormant && ccand.pickupLayer() == prev_layer) {
        ccand.setState(CombCandidate::Finding);
      }
      if (!pickup_only && ccand.state() == CombCandidate::Finding) {
        bool active = false;
        for (int ic = 0; ic < (int)ccand.size(); ++ic) {
          if (ccand[ic].getLastHitIdx() != -2) {
            // Stop candidates with pT<X GeV
            if (ccand[ic].pT() < iter_params.minPtCut) {
              ccand[ic].addHitIdx(-2, layer, 0.0f);
              continue;
            }
            // Stop a low-pT candidate near its maximum radius, a looper: the
            // transverse angle between position and momentum exceeds
            // pi/2 - 0.2 rad (78.5 deg). dphi = |posPhi - momPhi| lies in
            // [0, 2pi), so the angle is past the limit when
            // kMaxAngPosMom < dphi < TwoPI - kMaxAngPosMom; the upper bound is
            // the wrap image of the lower.
            if (iteration_dir == SteeringParams::IT_FwdSearch && ccand[ic].pT() < 1.2f) {
              constexpr float kMaxAngPosMom = Const::PIOver2 - 0.2f;
              const float dphi = std::abs(ccand[ic].posPhi() - ccand[ic].momPhi());
              if (ccand[ic].posRsq() > 625.f && dphi > kMaxAngPosMom && dphi < Const::TwoPI - kMaxAngPosMom) {
                // printf("Stopping cand at r=%f, posPhi=%.1f momPhi=%.2f pt=%.2f emomEta=%.2f\n",
                //        ccand[ic].posR(), ccand[ic].posPhi(), ccand[ic].momPhi(), ccand[ic].pT(), ccand[ic].momEta());
                ccand[ic].addHitIdx(-2, layer, 0.0f);
                continue;
              }
            }

            active = true;
            seed_cand_vec.push_back(std::pair<int, int>(iseed, ic));
            ccand[ic].resetOverlaps();

            if constexpr (Const::nan_n_silly_check_cands_every_layer) {
              if (ccand[ic].hasSillyValues(Const::nan_n_silly_print_bad_cands_every_layer,
                                           Const::nan_n_silly_fixup_bad_cands_every_layer,
                                           "Per layer silly check"))
                ++silly_count;
            }
          }
        }
        if (!active) {
          ccand.setState(CombCandidate::Finished);
        }
      }
    }

    if constexpr (Const::nan_n_silly_check_cands_every_layer && silly_count > 0) {
      m_nan_n_silly_per_layer_count += silly_count;
    }

    return seed_cand_vec.size();
  }

  void MkBuilder::find_tracks_handle_missed_layers(MkFinder *mkfndr,
                                                   const LayerInfo &layer_info,
                                                   std::vector<std::vector<TrackCand>> &tmp_cands,
                                                   const std::vector<std::pair<int, int>> &seed_cand_idx,
                                                   const int region,
                                                   const int start_seed,
                                                   const int itrack,
                                                   const int end) {
    // XXXX-1 If I miss a layer, insert the original track into tmp_cands.
    // One could also do a pre-check ... so as not to use up a slot.

    // bool debug = true;

    for (int ti = itrack; ti < end; ++ti) {
      TrackCand &cand = m_event_of_comb_cands[seed_cand_idx[ti].first][seed_cand_idx[ti].second];
      WSR_Result &w = mkfndr->m_XWsrResult[ti - itrack];

      // Low pT tracks can miss a barrel layer ... and should be stopped
      dprintf("WSR Check label %d, seed %d, cand %d score %f -> wsr %d, in_gap %d\n",
              cand.label(),
              seed_cand_idx[ti].first,
              seed_cand_idx[ti].second,
              cand.score(),
              w.m_wsr,
              w.m_in_gap);

      if (w.m_wsr == WSR_Failed) {
        // Fake outside so that the clone engine does not process it.
        // [ Should add handling of WSR_Failed there, perhaps. ]
        w.m_wsr = WSR_Outside;

        if (layer_info.is_barrel()) {
          dprintf("Barrel cand propagation failed, got to r=%f ... layer is %f - %f\n",
                  mkfndr->radius(ti - itrack, MkBase::iP),
                  layer_info.rin(),
                  layer_info.rout());
          // In barrel region, create a stopped replica. In transition region keep the original copy
          // as there is still a chance to hit endcaps.
          tmp_cands[seed_cand_idx[ti].first - start_seed].push_back(cand);
          if (region == TrackerInfo::Reg_Barrel) {
            dprintf(" creating extra stopped held back candidate\n");
            tmp_cands[seed_cand_idx[ti].first - start_seed].back().addHitIdx(-2, layer_info.layer_id(), 0);
          }
        }
        // Never happens for endcap / propToZ
      } else if (w.m_wsr == WSR_Outside) {
        dprintf(" creating extra held back candidate\n");
        tmp_cands[seed_cand_idx[ti].first - start_seed].push_back(cand);
      } else if (w.m_wsr == WSR_Edge) {
        // Do nothing special here, this case is handled in MkFinder::findCandidatesCloneEngine().
      }
    }
  }

  //------------------------------------------------------------------------------
  // findTracksStandardv2p2 -- the MkFinderV2p2 search
  //------------------------------------------------------------------------------

  void MkBuilder::findTracksStandardv2p2(SteeringParams::IterationType_e iteration_dir) {
    m_cands_from_v2p2 = true;
    // debug = true;

    EventOfCombCandidates &eoccs = m_event_of_comb_cands;

#ifdef MKFIT_TRACE
    // Without a store the hooks record nothing: the states keep their id -1.
    if (m_trace)
      trace_begin_v2p2_search(m_trace, eoccs, iteration_dir);
#endif

    TBB_PARALLEL_FOR_EACH(m_job->regions_begin(), m_job->regions_end(), [&](int region) {
      if (iteration_dir == SteeringParams::IT_BkwSearch && !m_job->steering_params(region).has_bksearch_plan()) {
        printf("No backward search plan for region %d\n", region);
        skipBkwSearchRegion(region);
        return;
      }

      const SteeringParams &st_par = m_job->steering_params(region);

      const RegionOfSeedIndices rosi(m_seedEtaSeparators, region);

      // adaptive seeds per task based on the total estimated amount of work to divide among all threads
      const int adaptiveSPT = std::clamp(
          Config::numThreadsEvents * eoccs.size() / Config::numThreadsFinder + 1, 4, Config::numSeedsPerTask);
      dprint("adaptiveSPT " << adaptiveSPT << " fill " << rosi.count() << "/" << eoccs.size() << " region " << region);

      // loop over seeds
      TBB_PARALLEL_FOR(rosi.tbb_blk_rng_std(adaptiveSPT), [&](const tbb::blocked_range<int> &seeds) {
        auto mkfndr = g_exe_ctx.m_findersV2p2.makeOrGet();

        const int start_seed = seeds.begin();
        const int end_seed = seeds.end();

        auto layer_plan_it = st_par.make_iterator(iteration_dir);

        dprintf("Made iterator for %d, first layer=%d ... end layer=%d\n",
                iteration_dir,
                layer_plan_it.layer(),
                layer_plan_it.last_layer());

        assert(layer_plan_it.is_pickup_only());

        mkfndr->setup(m_job, eoccs, start_seed, end_seed, layer_plan_it, m_trace);

        mkfndr->awaken_candidates();

        // clang-format off
        dprintf("\nMkBuilder::FindTracksStandardv2p2 region=%d, seed_pickup_layer=%d/%d, first_layer=%d/%d\n",
                region,
                layer_plan_it.layer(), layer_plan_it.layer_sec(),
                layer_plan_it.next_layer(), layer_plan_it.next_layer_sec());
        // clang-format on

        // Loop over layers, starting from after the initial pickup-only.
        while (++layer_plan_it) {
          dprintf("\n* Processing layer %d/%d\n", layer_plan_it.layer(), layer_plan_it.layer_sec());

          mkfndr->begin_layer();

          dprintf("  Number of candidates to process: %d, nHits in layer: %d\n",
                  mkfndr->batch_mgr().n_finding(),
                  m_job->m_event_of_hits[layer_plan_it.layer()].nHits());

          mkfndr->process_layer();

          mkfndr->end_layer();

        }  // end of layer loop

        // final sorting
        for (int iseed = start_seed; iseed < end_seed; ++iseed) {
#if defined(MKFIT_STANDALONE)
          if (Config::V2p2::Diag::final_beam_purity && iteration_dir == SteeringParams::IT_FwdSearch)
            v2p2_final_pick_record(eoccs[iseed]);
#endif
          if (iteration_dir == SteeringParams::IT_BkwSearch)
            eoccs[iseed].addPreBkwSearchHoles();
          // score() still holds the summed layer-step score of the search, which a
          // final-pick scorer sees as TrackScoreInput::score_in (e.g. "v2p2:llh").
          eoccs[iseed].mergeCandsAndBestShortOne(
              m_job->params(),
              iteration_dir == SteeringParams::IT_FwdSearch ? st_par.m_final_pick_track_scorer : st_par.m_track_scorer,
              true,
              true);
        }
      });  // end parallel-for over chunk of seeds within region
    });    // end of parallel-for-each over eta regions

#if defined(MKFIT_STANDALONE)
    if (Config::V2p2::Diag::final_beam_purity && iteration_dir == SteeringParams::IT_FwdSearch)
      v2p2_final_beam_diag(m_event, eoccs);
#endif

#ifdef MKFIT_TRACE
    if (m_trace)
      trace_end_v2p2_search(m_trace, eoccs, iteration_dir);
#endif

    // debug = false;
  }

  //------------------------------------------------------------------------------
  // FindTracksCombinatorial: CloneEngine TBB
  //------------------------------------------------------------------------------

  void MkBuilder::findTracksCloneEngine(SteeringParams::IterationType_e iteration_dir) {
    m_cands_from_v2p2 = false;
    // debug = true;

    EventOfCombCandidates &eoccs = m_event_of_comb_cands;

    TBB_PARALLEL_FOR_EACH(m_job->regions_begin(), m_job->regions_end(), [&](int region) {
      if (iteration_dir == SteeringParams::IT_BkwSearch && !m_job->steering_params(region).has_bksearch_plan()) {
        printf("No backward search plan for region %d\n", region);
        skipBkwSearchRegion(region);
        return;
      }

      const RegionOfSeedIndices rosi(m_seedEtaSeparators, region);

      // adaptive seeds per task based on the total estimated amount of work to divide among all threads
      const int adaptiveSPT = std::clamp(
          Config::numThreadsEvents * eoccs.size() / Config::numThreadsFinder + 1, 4, Config::numSeedsPerTask);
      dprint("adaptiveSPT " << adaptiveSPT << " fill " << rosi.count() << "/" << eoccs.size() << " region " << region);

      TBB_PARALLEL_FOR(rosi.tbb_blk_rng_std(adaptiveSPT), [&](const tbb::blocked_range<int> &seeds) {
        auto cloner = g_exe_ctx.m_cloners.makeOrGet();
        auto mkfndr = g_exe_ctx.m_finders.makeOrGet();

        cloner->setup(m_job->params());

        // loop over layers
        find_tracks_in_layers(*cloner, mkfndr.get(), iteration_dir, seeds.begin(), seeds.end(), region);
      });
    });

    // debug = false;
  }

  void MkBuilder::find_tracks_in_layers(CandCloner &cloner,
                                        MkFinder *mkfndr,
                                        SteeringParams::IterationType_e iteration_dir,
                                        const int start_seed,
                                        const int end_seed,
                                        const int region) {
    EventOfCombCandidates &eoccs = m_event_of_comb_cands;
    const TrackerInfo &trk_info = m_job->m_trk_info;
    const SteeringParams &st_par = m_job->steering_params(region);
    const IterationParams &params = m_job->params();
    const PropagationConfig &prop_config = trk_info.prop_config();

    const int n_seeds = end_seed - start_seed;

    std::vector<std::pair<int, int>> seed_cand_idx;
    std::vector<UpdateIndices> seed_cand_update_idx, seed_cand_overlap_idx;
    seed_cand_idx.reserve(n_seeds * params.maxCandsPerSeed);
    seed_cand_update_idx.reserve(n_seeds * params.maxCandsPerSeed);
    seed_cand_overlap_idx.reserve(n_seeds * params.maxCandsPerSeed);

    std::vector<std::vector<TrackCand>> extra_cands(n_seeds);
    for (int ii = 0; ii < n_seeds; ++ii)
      extra_cands[ii].reserve(params.maxCandsPerSeed);

    cloner.begin_eta_bin(&eoccs, &seed_cand_update_idx, &seed_cand_overlap_idx, &extra_cands, start_seed, n_seeds);

    // The candidates hold curvilinear errors. Without prop-to-plane the layer loop works in CCS: MkFinder converts
    // them when it loads the candidates and when it stores them (m_cand_err_curv false).
    mkfndr->m_cand_err_curv = Config::usePropToPlane;

    // Loop over layers, starting from after the seed.

    auto layer_plan_it = st_par.make_iterator(iteration_dir);

    dprintf("Made iterator for %d, first layer=%d ... end layer=%d\n",
            iteration_dir,
            layer_plan_it.layer(),
            layer_plan_it.last_layer());

    assert(layer_plan_it.is_pickup_only());

    int curr_layer = layer_plan_it.layer(), prev_layer;

    dprintf(
        "\nMkBuilder::find_tracks_in_layers region=%d, seed_pickup_layer=%d, first_layer=%d; start_seed=%d, "
        "end_seed=%d\n",
        region,
        curr_layer,
        layer_plan_it.next_layer(),
        start_seed,
        end_seed);

    auto &iter_params = (iteration_dir == SteeringParams::IT_BkwSearch) ? m_job->m_iter_config.m_backward_params
                                                                        : m_job->m_iter_config.m_params;

    // Loop over layers according to plan.
    while (++layer_plan_it) {
      prev_layer = curr_layer;
      curr_layer = layer_plan_it.layer();
      mkfndr->setup(prop_config,
                    m_job->m_iter_config,
                    iter_params,
                    m_job->m_iter_config.m_layer_configs[curr_layer],
                    st_par,
                    m_job->get_mask_for_layer(curr_layer),
                    m_event,
                    region,
                    m_job->m_in_fwd);

      const bool pickup_only = layer_plan_it.is_pickup_only();

      const LayerInfo &layer_info = trk_info.layer(curr_layer);
      const LayerOfHits &layer_of_hits = m_job->m_event_of_hits[curr_layer];
      const FindingFoos &fnd_foos = FindingFoos::get_finding_foos(layer_info.is_barrel());

      dprintf("\n\n* Processing layer %d, %s\n\n", curr_layer, pickup_only ? "pickup only" : "full finding");
      mkfndr->begin_layer(layer_of_hits);

      const int theEndCand = find_tracks_unroll_candidates(
          seed_cand_idx, start_seed, end_seed, curr_layer, prev_layer, pickup_only, iteration_dir);

      dprintf("  Number of candidates to process: %d, nHits in layer: %d\n", theEndCand, layer_of_hits.nHits());

      // Don't bother messing with the clone engine if there are no candidates
      // (actually it crashes, so this protection is needed).
      // If there are no cands on this iteration, there won't be any later on either,
      // by the construction of the seed_cand_idx vector.
      // XXXXMT There might be cases in endcap where all tracks will miss the
      // next layer, but only relevant if we do geometric selection before.

      if (pickup_only || theEndCand == 0)
        continue;

      cloner.begin_layer(curr_layer);
      mkfndr->m_prop_states.clear();

      //vectorized loop
      for (int itrack = 0; itrack < theEndCand; itrack += NN) {
        const int end = std::min(itrack + NN, theEndCand);

#ifdef DEBUG
        dprintf("\nProcessing track=%d, start_seed=%d, n_seeds=%d, theEndCand=%d, end=%d, nn=%d, end_eq_tec=%d\n",
                itrack,
                start_seed,
                n_seeds,
                theEndCand,
                end,
                end - itrack,
                end == theEndCand);
        dprintf("  (seed,cand): ");
        for (int i = itrack; i < end; ++i)
          dprintf("(%d,%d)  ", seed_cand_idx[i].first, seed_cand_idx[i].second);
        dprintf("\n");
#endif

        mkfndr->inputTracksAndHitIdx(eoccs.refCandidates(), seed_cand_idx, itrack, end, false);

#ifdef DEBUG
        for (int i = itrack; i < end; ++i)
          dprintf("  track %d, idx %d is from seed %d\n", i, i - itrack, mkfndr->m_Label(i - itrack, 0, 0));
#endif

        // propagate to current layer
        mkfndr->clearFailFlag();
        if (Config::usePropToPlane) {
          // only the position errors are needed (hit selection)
          mkfndr->propagateTracksToLayerCurv(layer_info, end - itrack, prop_config.finding_inter_layer_pflags);
        } else {
          (mkfndr->*fnd_foos.m_propagate_foo)(
              layer_info.propagate_to(), end - itrack, prop_config.finding_inter_layer_pflags);
        }

        dprint("now get hit range");

        if (alwaysUseHitSelectionV2 || iter_params.useHitSelectionV2)
          mkfndr->selectHitIndicesV2(layer_of_hits, end - itrack);
        else
          mkfndr->selectHitIndices(layer_of_hits, end - itrack);

        find_tracks_handle_missed_layers(
            mkfndr, layer_info, extra_cands, seed_cand_idx, region, start_seed, itrack, end);

        // copy_out the propagated track params, errors only.
        // Do not, keep cands at last valid hit until actual update,
        // this requires change to propagation flags used in MkFinder::updateWithLastHit()
        // from intra-layer to inter-layer.
        // mkfndr->copyOutParErr(eoccs.refCandidates_nc(), end - itrack, true);

        // For prop-to-plane propagate from the last hit, not layer center.
        if /*constexpr*/ (Config::usePropToPlane) {
          mkfndr->inputTracksAndHitIdx(eoccs.refCandidates(), seed_cand_idx, itrack, end, false);
        }

        dprint("make new candidates");
        cloner.begin_iteration();

        mkfndr->findCandidatesCloneEngine(layer_of_hits, cloner, start_seed, end - itrack, fnd_foos);

        cloner.end_iteration();
      }  //end of vectorized loop

      cloner.end_layer();

      // Update loop of best candidates. CandCloner prepares the list of those
      // that need update (excluding all those with negative last hit index).
      // This is split into two sections - candidates without overlaps and with overlaps.
      // On CMS PU-50 the ratio of those is ~ 65 : 35 over all iterations.
      // Note, overlap recheck is only enabled for some iterations, e.g. pixelLess.

      const int theEndUpdater = seed_cand_update_idx.size();

      for (int itrack = 0; itrack < theEndUpdater; itrack += NN) {
        const int end = std::min(itrack + NN, theEndUpdater);

        mkfndr->inputTracksAndHits(eoccs.refCandidates(), layer_of_hits, seed_cand_update_idx, itrack, end, true);

        mkfndr->updateWithLoadedHit(end - itrack, layer_of_hits, fnd_foos);

        // copy_out the updated track params, errors only (hit-idcs and chi2 already set)
        mkfndr->copyOutParErr(eoccs.refCandidates_nc(), end - itrack, false);
      }

      const int theEndOverlapper = seed_cand_overlap_idx.size();

      for (int itrack = 0; itrack < theEndOverlapper; itrack += NN) {
        const int end = std::min(itrack + NN, theEndOverlapper);

        mkfndr->inputTracksAndHits(eoccs.refCandidates(), layer_of_hits, seed_cand_overlap_idx, itrack, end, true);

        mkfndr->updateWithLoadedHit(end - itrack, layer_of_hits, fnd_foos);

        mkfndr->copyOutParErr(eoccs.refCandidates_nc(), end - itrack, false);

        mkfndr->inputOverlapHits(layer_of_hits, seed_cand_overlap_idx, itrack, end);

        // XXXX Could also be calcChi2AndUpdate(), then copy-out would have to be done
        // below, choosing appropriate slot (with or without the overlap hit).
        // Probably in a dedicated MkFinder copyOutXyzz function.
        mkfndr->chi2OfLoadedHit(end - itrack, layer_of_hits, fnd_foos);

        for (int ii = itrack; ii < end; ++ii) {
          const int fi = ii - itrack;
          TrackCand &tc = eoccs[seed_cand_overlap_idx[ii].seed_idx][seed_cand_overlap_idx[ii].cand_idx];

          // XXXX For now we DO NOT use chi2 as this was how things were done before the post-update
          // chi2 check. To use it we should retune scoring function (might be even simpler).
          auto chi2Ovlp = mkfndr->m_Chi2[fi];
          if (mkfndr->m_FailFlag[fi] == 0 && chi2Ovlp >= 0.0f && chi2Ovlp <= 60.0f) {
            auto scoreCand =
                getScoreCand(st_par.m_track_scorer, tc, true /*penalizeTailMissHits*/, true /*inFindCandidates*/);
            tc.addHitIdx(seed_cand_overlap_idx[ii].ovlp_idx, curr_layer, chi2Ovlp);
            tc.incOverlapCount();
            auto scoreCandOvlp = getScoreCand(st_par.m_track_scorer, tc, true, true);
            if (scoreCand > scoreCandOvlp)
              tc.popOverlap();
          }
        }
      }

      // Check if cands are sorted, as expected.
#ifdef DEBUG
      for (int iseed = start_seed; iseed < end_seed; ++iseed) {
        auto &cc = eoccs[iseed];

        for (int i = 0; i < ((int)cc.size()) - 1; ++i) {
          if (cc[i].score() < cc[i + 1].score()) {
            printf("CloneEngine - NOT SORTED: layer=%d, iseed=%d (size=%lu)-- %d : %f smaller than %d : %f\n",
                   curr_layer,
                   iseed,
                   cc.size(),
                   i,
                   cc[i].score(),
                   i + 1,
                   cc[i + 1].score());
          }
        }
      }
#endif
      mkfndr->end_layer();
    }  // end of layer loop

    cloner.end_eta_bin();

    // final sorting
    const track_score_func &final_scorer =
        iteration_dir == SteeringParams::IT_FwdSearch ? st_par.m_final_pick_track_scorer : st_par.m_track_scorer;
    for (int iseed = start_seed; iseed < end_seed; ++iseed) {
      if (iteration_dir == SteeringParams::IT_BkwSearch)
        eoccs[iseed].addPreBkwSearchHoles();
      eoccs[iseed].mergeCandsAndBestShortOne(m_job->params(), final_scorer, true, true);
    }

    mkfndr->m_cand_err_curv = false;
  }

  //==============================================================================
  // BackwardFit
  //==============================================================================

#ifdef DEBUG_FINAL_FIT
  namespace {
    // clang-format off
    void dprint_tcand(const TrackCand &t, int i) {
      dprintf("  %4d with q=%+d chi2=%7.3f pT=%7.3f eta=% 7.3f x=%.3f y=%.3f z=%.3f"
              " nHits=%2d  label=%4d findable=%d\n",
              i, t.charge(), t.chi2(), t.pT(), t.momEta(), t.x(), t.y(), t.z(),
              t.nFoundHits(), t.label(), t.isFindable());
      }
    // clang-format on
  }  // namespace
#endif

  //------------------------------------------------------------------------------

  void MkBuilder::beginBkwSearch() {
    const IterationConfig &itconf = m_job->m_iter_config;
    const BeamSpot &bs = m_job->m_beam_spot;
    m_event_of_comb_cands.beginBkwSearch(
        itconf.m_backward_search_min_pixel_layers, itconf.m_backward_search_prompt_max_d0, bs.x, bs.y);
  }

  void MkBuilder::skipBkwSearchRegion(int region) {
    // EventOfCombCandidates::beginBkwSearch() zeroed the hole counts of every candidate. A searched
    // region adds them back in its final sort; a region without a backward-search plan has no final
    // sort, so its candidates get them back here.
    const RegionOfSeedIndices rosi(m_seedEtaSeparators, region);
    for (int iseed = rosi.m_reg_beg; iseed < rosi.m_reg_end; ++iseed)
      m_event_of_comb_cands[iseed].addPreBkwSearchHoles();
  }

  void MkBuilder::backwardFit() {
    EventOfCombCandidates &eoccs = m_event_of_comb_cands;

    TBB_PARALLEL_FOR_EACH(m_job->regions_begin(), m_job->regions_end(), [&](int region) {
      const RegionOfSeedIndices rosi(m_seedEtaSeparators, region);

      // adaptive seeds per task based on the total estimated amount of work to divide among all threads
      const int adaptiveSPT = std::clamp(
          Config::numThreadsEvents * eoccs.size() / Config::numThreadsFinder + 1, 4, Config::numSeedsPerTask);
      dprint("adaptiveSPT " << adaptiveSPT << " fill " << rosi.count() << "/" << eoccs.size() << " region " << region);

      TBB_PARALLEL_FOR(rosi.tbb_blk_rng_std(adaptiveSPT), [&](const tbb::blocked_range<int> &cands) {
        auto mkfndr = g_exe_ctx.m_finders.makeOrGet();

        fit_cands(mkfndr.get(), cands.begin(), cands.end(), region);
      });
    });
  }

  void MkBuilder::propagateToPCA() {
    const PropagationConfig &prop_config = m_job->m_trk_info.prop_config();
    if (!prop_config.propagate_to_pca)
      return;

    EventOfCombCandidates &eoccs = m_event_of_comb_cands;
    // v2p2 always propagates to planes, whatever Config::usePropToPlane says.
    const bool curv = Config::usePropToPlane || m_cands_from_v2p2;

    TBB_PARALLEL_FOR_EACH(m_job->regions_begin(), m_job->regions_end(), [&](int region) {
      const RegionOfSeedIndices rosi(m_seedEtaSeparators, region);

      const int adaptiveSPT = std::clamp(
          Config::numThreadsEvents * eoccs.size() / Config::numThreadsFinder + 1, 4, Config::numSeedsPerTask);

      TBB_PARALLEL_FOR(rosi.tbb_blk_rng_std(adaptiveSPT), [&](const tbb::blocked_range<int> &cands) {
        auto mkfndr = g_exe_ctx.m_finders.makeOrGet();
        mkfndr->setup_bkfit(prop_config, m_job->m_iter_config, m_job->steering_params(region), m_event, m_trace);

        for (int icand = cands.begin(); icand < cands.end(); icand += NN) {
          const int end = std::min(icand + NN, cands.end());
          // The candidates' states are fitted: no error scaling.
          mkfndr->bkFitInputTracks(eoccs, icand, end, false);
          if (curv) {
            mkfndr->bkFitPropTracksToPCACurv(end - icand);
          } else {
            // The propagation to the PCA without prop-to-plane works in CCS.
            mkfndr->trackErrsToCCS(MkBase::iC);
            mkfndr->bkFitPropTracksToPCA(end - icand);
            mkfndr->trackErrsFromCCS(MkBase::iP);
          }
          // The input resets the chi2: keep the chi2 and the score the fit and the backward search set.
          mkfndr->bkFitOutputTracks(eoccs, icand, end, true, false);
        }
      });
    });
  }

  void MkBuilder::fit_cands(MkFinder *mkfndr, int start_cand, int end_cand, int region) {
    EventOfCombCandidates &eoccs = m_event_of_comb_cands;
    const SteeringParams &st_par = m_job->steering_params(region);
    const PropagationConfig &prop_config = m_job->m_trk_info.prop_config();
    mkfndr->setup_bkfit(prop_config, m_job->m_iter_config, st_par, m_event, m_trace);

    int step = NN;
    for (int icand = start_cand; icand < end_cand; icand += step) {
      int end = std::min(icand + NN, end_cand);

      bool chi_debug = false;

#ifdef DEBUG_FINAL_FIT
      bool debug = true;
      dprintf("Pre Final fit for %d - %d\n", icand, end);
      for (int i = icand; i < end; ++i) {
        dprint_tcand(eoccs[i][0], i);
      }
      chi_debug = true;
      static bool first = true;
      if (first) {
        // ./mkFit ... | perl -ne 'if (/^BKF_OVERLAP/) { s/^BKF_OVERLAP //og; print; }' > bkf_ovlp.rtt
        dprintf(
            "BKF_OVERLAP event/I:label/I:prod_type/I:is_findable/I:layer/I:is_stereo/I:is_barrel/I:"
            "pt/F:pt_cur/F:eta/F:phi/F:phi_cur/F:r_cur/F:z_cur/F:chi2/F:isnan/I:isfin/I:gtzero/I:hit_label/I:"
            "sx_t/F:sy_t/F:sz_t/F:d_xy/F:d_z/F\n");
        first = false;
      }
#endif

      // v2p2 always propagates to planes, whatever Config::usePropToPlane says.
      if (Config::usePropToPlane || m_cands_from_v2p2) {
        // input tracks
        mkfndr->bkFitInputTracks(eoccs, icand, end);
        // fit tracks back to first layer
        if (m_cands_from_v2p2) {
          mkfndr->bkFitFitTracksV2p2(m_job->m_event_of_hits, st_par, end - icand, chi_debug);
        } else
          mkfndr->bkFitFitTracksProp2Plane(m_job->m_event_of_hits, st_par, end - icand, chi_debug);
        // tracks are put back into correcponding TrackCand when finsihed in the above function
      } else {
        // input tracks; the fit without prop-to-plane works in CCS, converted back before the output
        mkfndr->bkFitInputTracks(eoccs, icand, end);
        mkfndr->trackErrsToCCS(MkBase::iC);
        // fit tracks back to first layer
        mkfndr->bkFitFitTracks(m_job->m_event_of_hits, st_par, end - icand, chi_debug);

        mkfndr->trackErrsFromCCS(MkBase::iC);
        mkfndr->bkFitOutputTracks(eoccs, icand, end, false);
      }

#ifdef DEBUG_FINAL_FIT
      dprintf("Post Final fit for %d - %d\n", icand, end);
      for (int i = icand; i < end; ++i) {
        dprint_tcand(eoccs[i][0], i);
      }
#endif
    }
  }

  //==============================================================================
  // ReFit
  //==============================================================================

  namespace {
    // outlier cut for the innermost and outermost hits: the EstimateCut of the CKF final fit (KFFittingSmoother)
    constexpr float kEndHitChi2Cut = 20.f;
  }  // namespace

  void MkBuilder::fit_tracks(MkFitter *mkfitter,
                             int nFoundHits,
                             std::vector<int> inds,
                             int start_trk,
                             int end_trk,
                             std::map<int, std::vector<int>> *remap) {
    //could be wrapped into some setup_fit
    const TrackerInfo &ti = m_job->m_trk_info;
    //clean at the end
    mkfitter->refit_flags = &ti.prop_config().final_fit_pflags;
    mkfitter->refit_ffflags = &ti.prop_config().final_fit_ffflags;
    mkfitter->set_cpe(m_job->m_cpe_corr_func);

    mkfitter->m_event = m_event;

    // per-hit states: each lane writes into its track's entries (reset: a refit after outlier removal
    // uses fewer hits)
    mkfitter->m_storeHitStates = m_hsOut && m_hsOut->perHit;
    mkfitter->m_validateHitStates = mkfitter->m_storeHitStates && m_hsOut->validate;
    mkfitter->m_storeOuter = m_hsOut != nullptr;

    int size_trks = (end_trk - start_trk);
    int size_hits = size_trks * nFoundHits;

    float chi2fwd[size_hits];
    float chi2bkwd[size_hits];
    int sortedIdxs[size_hits];
    int n_removed[(end_trk - start_trk)];

    for (int ic = 0; ic < size_trks; ic++)
      n_removed[ic] = 0;
    for (int ic = 0; ic < size_hits; ic++) {
      chi2fwd[ic] = 0;
      chi2bkwd[ic] = 0;
      sortedIdxs[ic] = 0;
    }

    for (int icand = start_trk; icand < end_trk; icand += NN) {
      // size
      const int end = std::min(icand + NN, end_trk);
      for (int i = 0; i < NN; ++i) {
        const int it = icand + i < end ? inds[icand + i] : -1;
        auto lane = [&](HitStatesOnTracks &out) -> HitStateOnTrack * {
          if (it < 0)
            return nullptr;
          const auto hs = out[it];
          assert(int(hs.size()) == m_tracks[it].nTotalHits());
          std::fill(hs.begin(), hs.end(), HitStateOnTrack{});
          return hs.data();
        };
        mkfitter->m_hsOut[i] = mkfitter->m_storeHitStates ? lane(m_hsOut->smoothed) : nullptr;
        mkfitter->m_outerOut[i] = m_hsOut && it >= 0 ? &(m_hsOut->outer[it] = OuterHitState{}) : nullptr;
        mkfitter->m_hsFwdOut[i] = mkfitter->m_validateHitStates ? lane(m_hsOut->fwd) : nullptr;
        mkfitter->m_hsBwdOut[i] = mkfitter->m_validateHitStates ? lane(m_hsOut->bwd) : nullptr;
      }
      // input candidate tracks
      mkfitter->fwdFitInputTracks(m_tracks, inds, icand, end);
      //prepare indices
      std::vector<std::vector<int>> indices_R2 =
          mkfitter->reFitIndices(m_job->m_event_of_hits, end - icand, nFoundHits);
      // fit the tracks from the input in fwd direction
      mkfitter->fwdFitFitTracks(m_job->m_event_of_hits, end - icand, nFoundHits, indices_R2, chi2fwd);
      // fwdFitOutput
      mkfitter->reFitOutputTracks(m_tracks, inds, icand, end, nFoundHits);
      // input candidate tracks
      mkfitter->bkReFitInputTracks(m_tracks, inds, icand, end, nFoundHits);
      // fit the tracks from the input in bkw direction
      mkfitter->bkReFitFitTracks(m_job->m_event_of_hits, end - icand, nFoundHits, indices_R2, chi2bkwd);
      // fwdFitOutput
      mkfitter->reFitOutputTracks(m_tracks, inds, icand, end, nFoundHits, true);

      if (remap) {
        for (int i = 0; i < end_trk - start_trk; i++) {
          for (int j = 0; j < nFoundHits; j++) {
            sortedIdxs[j + nFoundHits * i] = indices_R2[i][j];
          }
        }
      }  //do the copy of indices ---- only if remap is there
    }

    //do the processing of the chi2
    if (remap) {
      for (int i = 0; i < end_trk - start_trk; i++) {
        //sort by worst
#ifdef DEBUG_FIT
        std::cout << "FWD ";
        for (int j = 0; j < nFoundHits; j++) {
          std::cout << chi2fwd[j + nFoundHits * i] << " ";
        }
        std::cout << "\n ";
        std::cout << "BKWD ";
        for (int j = 0; j < nFoundHits; j++) {
          std::cout << chi2bkwd[nFoundHits - 1 - j + nFoundHits * i] << " ";
        }
        std::cout << "\n ";
#endif
        std::multimap<float, int> scorerAndIdx;  // worst first; hits with equal scores are all kept
        for (int j = 0; j < nFoundHits; j++) {
          //95% qunatiles for FWD and BWD didn't work
          //float TF = 23.7 * j / nFoundHits + 0.8;
          //float TB = 23.6 * (nFoundHits - 1 - j) / nFoundHits + 3.6;
          // isFinite, not x != x: -Ofast assumes finite math and folds x != x to false
          if (!isFinite(chi2fwd[j + nFoundHits * i]))
            chi2fwd[j + nFoundHits * i] = 1000000;
          if (!isFinite(chi2bkwd[nFoundHits - 1 - j + nFoundHits * i]))
            chi2bkwd[nFoundHits - 1 - j + nFoundHits * i] = 1000000;
          float scorer =
              (chi2fwd[j + nFoundHits * i]) +
              (chi2bkwd[nFoundHits - 1 - j + nFoundHits * i]);  //simpler alternative to metric based on quantiles
          scorerAndIdx.emplace(-scorer, j);
        }

        int remove_i = 0;
        bool blocked = false;  // an outlier that the minimum of three hits keeps on the track
        for (auto idscore : scorerAndIdx) {
          //if(idscore.first<0)
#ifdef DEBUG_FIT
          std::cout << "scorer " << idscore.first << " " << chi2fwd[idscore.second + nFoundHits * i] << " "
                    << chi2bkwd[nFoundHits - 1 - idscore.second + nFoundHits * i] << " \n";
#endif
          // The innermost and the outermost hit have no information on one side (the pass that starts there updates
          // the inflated start state with them), so they are tested with the pass that predicts them from all the
          // other hits, at the cut of the CKF final fit (KFFittingSmoother EstimateCut).
          const float chi2F = chi2fwd[idscore.second + nFoundHits * i];
          const float chi2B = chi2bkwd[nFoundHits - 1 - idscore.second + nFoundHits * i];
          const bool innermost = idscore.second == 0, outermost = idscore.second == nFoundHits - 1;
          if ((innermost && chi2B > kEndHitChi2Cut) || (outermost && chi2F > kEndHitChi2Cut) ||
              (m_tracks[inds[i + start_trk]].pT() > 1 && -idscore.first > 20 && chi2F > 8 && chi2B > 8) ||
              (m_tracks[inds[i + start_trk]].pT() <= 1 && -idscore.first > 15 && chi2F > 7 && chi2B > 7)) {
            if ((nFoundHits - remove_i) <= 3) {
              blocked = true;
              continue;  // 3 hits is the minimum...
            }
            remove_i++;
            n_removed[i] += 1;
            m_tracks[inds[i + start_trk]].removeHit(sortedIdxs[nFoundHits - 1 - idscore.second + nFoundHits * i]);
          }
        }
        // An outlier that cannot be removed without going below three hits, with no other hit removed (so no refit
        // will test it again): the fit has failed, as KFFittingSmoother rejects a track left with too few hits; the
        // negative chi2 makes the converter drop the candidate.
        if (blocked && remove_i == 0)
          m_tracks[inds[i + start_trk]].setChi2(-1.f);
      }

      for (int i = 0; i < end_trk - start_trk; i++) {
        if (n_removed[i] && (nFoundHits - n_removed[i]) > 2)
          (*remap)[nFoundHits - n_removed[i]].push_back(inds[i + start_trk]);  // passed to refit
      }
    }
  }

  void MkBuilder::check_tracks(std::vector<int> inds, int start_trk, int end_trk) {
    for (int icand = start_trk; icand < end_trk; icand += NN) {
      const int end = std::min(icand + NN, end_trk);

      std::cout << "BEGIN CHECKs" << std::endl;
      std::cout << " strt " << start_trk << " end " << end_trk << " end " << end_trk - start_trk << " NN " << NN
                << std::endl;

      for (int i = start_trk; i < end; ++i) {
        const Track &trk = m_tracks[inds[i]];

        std::cout << "trk pt " << trk.pT() << " trk eta " << trk.momEta() << " trk phi " << trk.momPhi() << std::endl;
        std::cout << "trk nTotalHits " << trk.nTotalHits() << " trk nFoundHits " << trk.nFoundHits() << std::endl;
        std::cout << "END CHECK" << std::endl;
      }
    }
  }

  void MkBuilder::fittracks() {
#ifdef DEBUG_FIT
    std::cout << "here are N tracks " << m_tracks.size() << std::endl;
#endif
    int N = 0;

    if (m_hsOut)
      m_hsOut->reset(m_tracks.size(), [this](int i) { return m_tracks[i].nTotalHits(); });

    std::map<int, std::vector<int>> mapFoundHits;
    std::map<int, std::vector<int>> remap;
    for (auto &t : m_tracks) {
#ifdef DEBUG_FIT
      std::cout << "______________ " << std::endl;
      std::cout << "track N " << N << " nhits " << t.nFoundHits() << std::endl;
      std::cout << "trk pt " << t.pT() << " trk eta " << t.momEta() << std::endl;
      std::cout << "trk nTotalHits " << t.nTotalHits() << " trk nFoundHits " << t.nFoundHits() << std::endl;
      std::cout << "trk last l " << t.getLastFoundHitLyr() << " trk last idx " << t.getLastFoundHitIdx() << std::endl;
      for (int i = 0; i < t.nTotalHits(); i++) {
        std::cout << "index " << t.getHitIdx(i) << " layer " << t.getHitLyr(i) << std::endl;
      }
#endif
      // Grouped by the number of hits the fit uses, the hits with index >= 0 (MkFitter::reFitIndices): every lane
      // of a group then has exactly the group's number of hits. nFoundHits() also counts hits removed by the cluster
      // charge cut (Hit::kHitCCCFilterIdx), which have no hit to fit.
      int foundh = 0;
      for (int ih = 0; ih < t.nTotalHits(); ++ih)
        if (t.getHitIdx(ih) >= 0)
          ++foundh;
      if (mapFoundHits.count(foundh)) {
        mapFoundHits[foundh].push_back(N);
      } else
        mapFoundHits[foundh] = {N};
      N++;
    }
#ifdef DEBUG_FIT
    int n = 0;
    for (auto &m : mapFoundHits) {
      std::cout << m.first << " the key " << std::endl;
      for (auto i : m.second) {
        std::cout << i << " index ";
        n++;
      }
      std::cout << "\n";
    }
    std::cout << "total MAP " << n << std::endl;
#endif
    auto mkfitter = g_exe_ctx.m_fitters.makeOrGet();
    for (auto &m : mapFoundHits) {
      int size = m.second.size();
      int ntimes = size / NN;
#ifdef DEBUG_FIT
      std::cout << "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++" << std::endl;
      std::cout << "ntimes " << ntimes << " size  " << size << " extra " << size - NN * ntimes << std::endl;
#endif
      for (int i = 0; i < ntimes; i++) {
#ifdef DEBUG_FIT
        check_tracks(m.second, NN * i, NN * (i + 1));
#endif
        fit_tracks(mkfitter.get(), m.first, m.second, NN * i, NN * (i + 1), &remap);
      }
#ifdef DEBUG_FIT
      if (size % NN)
        check_tracks(m.second, NN * ntimes, size);
#endif
      if (size % NN)
        fit_tracks(mkfitter.get(), m.first, m.second, NN * ntimes, size, &remap);
    }
#ifdef DEBUG_FIT
    n = 0;
    for (auto &m : remap) {
      std::cout << m.first << " REMAP the key " << std::endl;
      for (auto i : m.second) {
        std::cout << i << " index " << m_tracks[i].nTotalHits() << " ";
        n++;
      }
      std::cout << "\n";
      std::cout << "remap" << std::endl;
    }
    std::cout << "total REMAP " << n << std::endl;
#endif
    // Refit the tracks with removed hits and test them again, until a round removes nothing (as the CKF final fit
    // iterates); every round removes at least one hit and a track keeps at least 3, so this ends.
    while (!remap.empty()) {
      std::map<int, std::vector<int>> nextRemap;
      for (auto &m : remap) {
        int size = m.second.size();
        int ntimes = size / NN;
#ifdef DEBUG_FIT
        std::cout << "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++" << std::endl;
        std::cout << "ntimes " << ntimes << " size  " << size << " extra " << size - NN * ntimes << std::endl;
#endif
        for (int i = 0; i < ntimes; i++) {
#ifdef DEBUG_FIT
          check_tracks(m.second, NN * i, NN * (i + 1));
#endif
          fit_tracks(mkfitter.get(), m.first, m.second, NN * i, NN * (i + 1), &nextRemap);
        }
#ifdef DEBUG_FIT
        if (size % NN)
          check_tracks(m.second, NN * ntimes, size);
#endif
        if (size % NN)
          fit_tracks(mkfitter.get(), m.first, m.second, NN * ntimes, size, &nextRemap);
      }
      remap.swap(nextRemap);
    }
  }
}  // end namespace mkfit
