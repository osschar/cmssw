#ifndef RecoTracker_MkFitCore_interface_MkBuilder_h
#define RecoTracker_MkFitCore_interface_MkBuilder_h

#include "RecoTracker/MkFitCore/interface/IterationConfig.h"
#include "RecoTracker/MkFitCore/interface/HitStructures.h"
#include "RecoTracker/MkFitCore/interface/TrackStructures.h"
#include "RecoTracker/MkFitCore/interface/MkJob.h"
#include "RecoTracker/MkFitCore/interface/HitStateOnTrack.h"

#include <atomic>
#include <functional>
#include <map>
#include <vector>

namespace mkfit {

  class CandCloner;
  class LayerInfo;
  class MkFinder;
  class MkFitter;
  class TrackerInfo;

  class Event;
  class TraceStore;

  //==============================================================================
  // MkBuilder
  //==============================================================================

  class MkBuilder {
  public:
    using insert_seed_foo = void(const Track &, int, int, int);

    typedef std::vector<std::pair<int, int>> CandIdx_t;

    MkBuilder(bool silent = true) : m_silent(silent) {}
    ~MkBuilder() = default;

    // --------

    static std::unique_ptr<MkBuilder> make_builder(bool silent = true);
    static void populate();
    static void clear();

    int total_cands() const;
    std::pair<int, int> max_hits_layer(const EventOfHits &eoh) const;

    // --------

    // trace: the store the MKFIT_TRACE hooks write into. The standalone passes
    // none, and its Event, which is a TraceStore, is used.
    void begin_event(MkJob *job, Event *ev, const char *build_type, TraceStore *trace = nullptr);
    void end_event();
    void release_memory();

    void import_seeds(const TrackVec &in_seeds, const bool seeds_sorted, std::function<insert_seed_foo> insert_seed);

    // filter for rearranging cands that will / will not do backward search.
    // The masks, when given, are indexed by CombCandidate::seed_origin_index() and sized by the caller; only the seeds
    // still present are written. filter_mask: the index of the candidate that passed (0 the best, k > 0 promoted), or
    // -1 (removed). gate_mask, with the backward-search gate on: 1 the search's candidate kept, 0 the one from before
    // the search restored.
    int filter_comb_cands(filter_candidates_func filter,
                          bool attempt_all_cands,
                          std::vector<signed char> *filter_mask = nullptr,
                          std::vector<signed char> *gate_mask = nullptr);
    // After the backward search, before the export: repacks each seed's best candidate (EventOfCombCandidates).
    void repack_best_cands_post_bkw_search() { m_event_of_comb_cands.repackBestCandsPostBkwSearch(); }

    void find_min_max_hots_size();

    void select_best_comb_cands(bool clear_m_tracks = false, bool remove_missing_hits = false);
    void export_best_comb_cands(TrackVec &out_vec, bool remove_missing_hits = false);
    // Each seed's best candidate into slots[seed_origin_index()]; slots are sized by the caller, and the slots of seeds
    // no longer present are left as they are. Does not touch the trace.
    void export_best_comb_cands_to_slots(TrackVec &slots, bool remove_missing_hits = false) const;
    void export_tracks(TrackVec &out_vec);
    void import_tracks(const TrackVec &in_vec);

    void compactifyHitStorageForBestCand(bool remove_seed_hits, int backward_fit_min_hits) {
      m_event_of_comb_cands.compactifyHitStorageForBestCand(remove_seed_hits, backward_fit_min_hits);
    }

    void beginBkwSearch();
    void endBkwSearch() { m_event_of_comb_cands.endBkwSearch(); }

    // The best candidates (select_best_comb_cands()), for the standalone drivers.
    const TrackVec &ref_tracks() const { return m_tracks; }
    TrackVec &ref_tracks_nc() { return m_tracks; }

    const EventOfCombCandidates &ref_eocc() const { return m_event_of_comb_cands; }
    EventOfCombCandidates &ref_eocc_nc() { return m_event_of_comb_cands; }

    // --------

    void find_tracks_load_seeds(const TrackVec &in_seeds, const bool seeds_sorted);

    int find_tracks_unroll_candidates(std::vector<std::pair<int, int>> &seed_cand_vec,
                                      int start_seed,
                                      int end_seed,
                                      int layer,
                                      int prev_layer,
                                      bool pickup_only,
                                      SteeringParams::IterationType_e iteration_dir);

    void find_tracks_handle_missed_layers(MkFinder *mkfndr,
                                          const LayerInfo &layer_info,
                                          std::vector<std::vector<TrackCand>> &tmp_cands,
                                          const std::vector<std::pair<int, int>> &seed_cand_idx,
                                          const int region,
                                          const int start_seed,
                                          const int itrack,
                                          const int end);

    void find_tracks_in_layers(CandCloner &cloner,
                               MkFinder *mkfndr,
                               SteeringParams::IterationType_e iteration_dir,
                               const int start_seed,
                               const int end_seed,
                               const int region);

    // --------

    void seed_post_cleaning(TrackVec &tv);

    using FindTracks_foo = void (MkBuilder::*)(SteeringParams::IterationType_e);
    void findTracksStandardv2p2(SteeringParams::IterationType_e iteration_dir = SteeringParams::IT_FwdSearch);
    void findTracksCloneEngine(SteeringParams::IterationType_e iteration_dir = SteeringParams::IT_FwdSearch);

    void backwardFit();
    // With PropagationConfig::propagate_to_pca, takes the best candidate of each seed to the point of closest
    // approach; called after the backward search, when the candidates are final. Keeps their chi2 and score.
    void propagateToPCA();
    void fit_cands(MkFinder *mkfndr, int start_cand, int end_cand, int region);

    //refit

    void fittracks();
    void fit_tracks(MkFitter *mkfitter,
                    int nFoundTracks,
                    std::vector<int> inds,
                    int start_trk,
                    int end_trk,
                    std::map<int, std::vector<int>> *remap = nullptr);
    void check_tracks(std::vector<int> inds, int start_trk, int end_trk);

    // Per-hit states of the final fit (fittracks): when set, the states of every track of ref_tracks(), indexed by
    // track and HitOnTrack position.  nullptr (the default) stores nothing.
    void set_hit_states_output(FinalFitHitStates *hs) { m_hsOut = hs; }

  private:
    void skipBkwSearchRegion(int region);

    void fit_one_seed_set(TrackVec &simtracks, int itrack, int end, MkFitter *mkfttr, const bool is_brl[]);

    MkJob *m_job = nullptr;

    // MIMI -- Used by seed processing / validation.
    Event *m_event = nullptr;
    // The trace store of the MKFIT_TRACE hooks, null otherwise.
    TraceStore *m_trace = nullptr;

    // The input of the final fit (fittracks()): the best candidate of each seed (select_best_comb_cands()), or the
    // tracks given to import_tracks() (CMSSW).
    TrackVec m_tracks;

    // State for the clone engine and MkFinderV2p2
    EventOfCombCandidates m_event_of_comb_cands;
    // The candidates in m_event_of_comb_cands were made by findTracksStandardv2p2();
    // fit_cands() then uses MkFinder::bkFitFitTracksV2p2(). Reset in begin_event().
    bool m_cands_from_v2p2 = false;

    // Per-region seed information
    std::vector<int> m_seedEtaSeparators;
    std::vector<int> m_seedMinLastLayer;
    std::vector<int> m_seedMaxLastLayer;

    std::atomic<int> m_nan_n_silly_per_layer_count;

    bool m_silent;

    FinalFitHitStates *m_hsOut = nullptr;
  };

}  // end namespace mkfit

#endif
