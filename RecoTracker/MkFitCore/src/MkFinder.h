#ifndef RecoTracker_MkFitCore_src_MkFinder_h
#define RecoTracker_MkFitCore_src_MkFinder_h

#include "MkBase.h"
#include "RecoTracker/MkFitCore/interface/TrackerInfo.h"
#include "RecoTracker/MkFitCore/interface/Track.h"

#include "RecoTracker/MkFitCore/interface/HitStructures.h"
#include "RecoTracker/MkFitCore/interface/TrackStructures.h"

// Define to get printouts about track and hit chi2.
// See also MkBuilder::backwardFit().

//#define DEBUG_BACKWARD_FIT

namespace mkfit {

  class CandCloner;
  class CombCandidate;
  class LayerOfHits;
  class FindingFoos;
  class IterationParams;
  class IterationLayerConfig;
  class SteeringParams;

  class Event;
  class TraceStore;

  struct UpdateIndices {
    int seed_idx;
    int cand_idx;
    int hit_idx;
    int ovlp_idx;
    int prop_idx;  // MkFinder::m_prop_states entry of the hit, -1 if none

    UpdateIndices(int si, int ci, int hi, int oi, int pi = -1)
        : seed_idx(si), cand_idx(ci), hit_idx(hi), ovlp_idx(oi), prop_idx(pi) {}
  };

  class MkFinder : public MkBase {
    friend class MkBuilder;

  public:
    static constexpr int MPlexHitIdxMax = 16;

    using MPlexHitIdx = Matriplex::Matriplex<int, MPlexHitIdxMax, 1, NN>;
    using MPlexQHoT = Matriplex::Matriplex<HitOnTrack, 1, 1, NN>;

    //----------------------------------------------------------------------------

    MkFinder() {}

    void setup(const PropagationConfig &pc,
               const IterationConfig &ic,
               const IterationParams &ip,
               const IterationLayerConfig &ilc,
               const SteeringParams &sp,
               const std::vector<bool> *ihm,
               const Event *ev,
               int region,
               bool infwd);
    void setup_bkfit(const PropagationConfig &pc,
                     const IterationConfig &ic,
                     const SteeringParams &sp,
                     const Event *ev,
                     const TraceStore *trace);
    void reset();

    void begin_layer(const LayerOfHits &layer_of_hits);
    void end_layer();

    //----------------------------------------------------------------------------

    void inputTracksAndHitIdx(const std::vector<CombCandidate> &tracks,
                              const std::vector<std::pair<int, int>> &idxs,
                              int beg,
                              int end,
                              bool inputProp);

    void inputTracksAndHits(const std::vector<CombCandidate> &tracks,
                            const LayerOfHits &layer_of_hits,
                            const std::vector<UpdateIndices> &idxs,
                            int beg,
                            int end,
                            bool inputProp);
    void inputOverlapHits(const LayerOfHits &layer_of_hits, const std::vector<UpdateIndices> &idxs, int beg, int end);

    void packModuleNormDirPnt(
        const LayerOfHits &layer_of_hits, int hit_cnt, MPlexHV &norm, MPlexHV &dir, MPlexHV &pnt, int N_proc) const;

    //----------------------------------------------------------------------------

    void getHitSelDynamicWindows(
        const float invpt, const float theta, float &min_dq, float &max_dq, float &min_dphi, float &max_dphi);

    float getHitSelDynamicChi2Cut(const int itrk, const int ipar);

    void selectHitIndices(const LayerOfHits &layer_of_hits, const int N_proc, bool fill_binsearch_only = false);
    void selectHitIndicesV2(const LayerOfHits &layer_of_hits, const int N_proc);

    //----------------------------------------------------------------------------

    void findCandidatesCloneEngine(const LayerOfHits &layer_of_hits,
                                   CandCloner &cloner,
                                   const int offset,
                                   const int N_proc,
                                   const FindingFoos &fnd_foos);

    void updateWithLoadedHit(int N_proc, const LayerOfHits &layer_of_hits, const FindingFoos &fnd_foos);

    void chi2OfLoadedHit(int N_proc, const LayerOfHits &layer_of_hits, const FindingFoos &fnd_foos);

    void copyOutParErr(std::vector<CombCandidate> &seed_cand_vec, int N_proc, bool outputProp) const;

    // The backward-fit input (m_ErrCurv[slot] from bkFitInputTracks()) to CCS (m_Err[slot]) for the CCS-only steps;
    // and back, m_Err[slot] to m_ErrCurv[slot] for the copy-out.
    void trackErrsToCCS(int slot);
    void trackErrsFromCCS(int slot);

    // Propagation of the iC state to the layer for the hit selection, from the curvilinear errors: parameters from
    // the mini-propagators' closed-form helix in the field at the start point; of m_Err[iP] only the position
    // block is set.
    void propagateTracksToLayerCurv(const LayerInfo &layer_info, int N_proc, const PropagationFlags &pf);

    //----------------------------------------------------------------------------
    // Backward fit

    // scale_errors: inflate the input covariance by 100, i.e. 10x in sigma.
    // Correct when SEEDING the fit; WRONG when
    // RE-LOADING an already-fitted state, which MkBuilder::propagateToPCA()
    // does -- there it would inflate the fitted covariance a second time.
    void bkFitInputTracks(EventOfCombCandidates &eocss, int beg, int end, bool scale_errors = true);
    // setChi2Score false copies out parameters, errors and charge only.
    void bkFitOutputTracks(EventOfCombCandidates &eocss, int beg, int end, bool outputProp, bool setChi2Score = true);

    void bkFitFitTracks(const EventOfHits &eventofhits,
                        const SteeringParams &st_par,
                        const int N_proc,
                        bool chiDebug = false);

    void bkFitFitTracksProp2Plane(const EventOfHits &eventofhits,
                                  const SteeringParams &st_par,
                                  const int N_proc,
                                  bool chiDebug = false);

    // The backward fit of MkFinderV2p2 tracks, in MkFinderV2p2-BkFit.cc.
    void bkFitFitTracksV2p2(const EventOfHits &eventofhits,
                            const SteeringParams &st_par,
                            const int N_proc,
                            bool chiDebug = false);

    // The fitted iC state to the PCA z (into iP): bkFitPropTracksToPCA() with CCS errors (m_Err), to which
    // MkBuilder::propagateToPCA() converts without prop-to-plane; bkFitPropTracksToPCACurv() with the curvilinear
    // ones (m_ErrCurv), onto the plane z = PCA z.
    void bkFitPropTracksToPCA(const int N_proc);
    void bkFitPropTracksToPCACurv(const int N_proc);

    //----------------------------------------------------------------------------

  private:
    // The candidates hold curvilinear errors. Without m_cand_err_curv, the input functions convert them to CCS
    // (m_Err) after copy_in() (see MkBuilder::find_tracks_in_layers()).
    void copy_in(const TrackCand &trk, const int mslot, const int tslot) {
      m_ErrCurv[tslot].copyIn(mslot, trk.errors().Array());
      m_Par[tslot].copyIn(mslot, trk.parameters().Array());

      m_Chg(mslot, 0, 0) = trk.charge();
      m_Chi2(mslot, 0, 0) = trk.chi2();
      m_Label(mslot, 0, 0) = trk.label();

      m_NFoundHits(mslot, 0, 0) = trk.nFoundHits();
      m_NOverlapHits(mslot, 0, 0) = trk.nOverlapHits();

      m_NInsideMinusOneHits(mslot, 0, 0) = trk.nInsideMinusOneHits();
      m_NTailMinusOneHits(mslot, 0, 0) = trk.nTailMinusOneHits();

    }

    int num_all_minus_one_hits(const int mslot) const {
      return m_NInsideMinusOneHits(mslot, 0, 0) + m_NTailMinusOneHits(mslot, 0, 0);
    }

    int num_inside_minus_one_hits(const int mslot) const { return m_NInsideMinusOneHits(mslot, 0, 0); }

    void print_par_err(int corp, int mslot) const;
#if defined(DEBUG_BACKWARD_FIT)
    // The x, y, z errors in um of the propagated state (m_Par[iP], m_ErrCurv[iP], charge chg) of lane i on the plane
    // with normal plNrm, for the backward fits' BKF_OVERLAP printouts.
    void bkfit_dbg_pos_err_um(int i, const MPlexHV &plNrm, int chg, float err_um[3]) const;
#endif

    //----------------------------------------------------------------------------

    MPlexQF m_Chi2;
    MPlexQI m_Label;  // seed index in global seed vector (for MC truth match)

    MPlexQI m_NFoundHits;

    MPlexQI m_SeedIdx;        // seed index in local thread (for bookkeeping at thread level)
    MPlexQI m_CandIdx;        // candidate index for the given seed (for bookkeeping of clone engine)
    MPlexQI m_SeedOriginIdx;  // seed index in MkBuilder seed input vector

    // TrackCand members for copy_in()
    // One could really access the original TrackCand for all of those.
    // This then requires access back to that TrackCand memory.
    // So maybe one should just have flags for CopyIn methods (or several versions). Yay, etc.
    MPlexQI m_NOverlapHits;             // num of overlaps registered in HitOnTrack
    MPlexQI m_NInsideMinusOneHits;      // sub: before we copied all hit idcs and had a loop counting them only
    MPlexQI m_NTailMinusOneHits;        // sub: before we copied all hit idcs and had a loop counting them only
    // const TrackCand *m_TrkCand[NN]; // hmmh, could get all data through this guy ... but scattered
    // storing it in now for bkfit debug printouts
    TrackCand *m_TrkCand[NN];

    // Hit indices into LayerOfHits to explore.
    WSR_Result m_XWsrResult[NN];  // Could also merge it with m_XHitSize. Or use smaller arrays.
    MPlexQI m_XHitSize;
    MPlexHitIdx m_XHitArr;

    // Hit errors / parameters for hit matching, update.
    MPlexHS m_msErr{0.0f};
    MPlexHV m_msPar{0.0f};

    // Track errors in curvilinear coordinates (q/p, lambda, phi, x_perp, y_perp), as the tracks and candidates
    // hold them: the input of every step, and what the prop-to-plane chi2, update and backward fit work on. With
    // m_cand_err_curv (prop-to-plane) the layer loop of the clone engine works on them; without it, the loop works
    // in CCS (m_Err), converted at input and output.
    MPlex5S m_ErrCurv[2];
    bool m_cand_err_curv = false;

    // State propagated to the module plane of each hit accepted by the prop-to-plane chi2 step of the clone engine,
    // for the update step to start from (it would repeat the same propagation: same candidate, plane and flags).
    // Filled per layer; indexed by IdxChi2List::propIdx and UpdateIndices::prop_idx.
    struct PropState {
      float par[6];
      float err[15];
    };
    std::vector<PropState> m_prop_states;
    int m_XPropIdx[NN];

    // An idea: Do propagation to hit in FindTracksXYZZ functions.
    // Have some state / functions here that make this short to write.
    // This would simplify KalmanUtils (remove the propagate functions).
    // Track errors / parameters propagated to current hit.
    // MPlexLS    candErrAtCurrHit;
    // MPlexLV    candParAtCurrHit;

    const PropagationConfig *m_prop_config = nullptr;
    const IterationConfig *m_iteration_config = nullptr;
    const IterationParams *m_iteration_params = nullptr;
    const IterationLayerConfig *m_iteration_layer_config = nullptr;
    const SteeringParams *m_steering_params = nullptr;
    const std::vector<bool> *m_iteration_hit_mask = nullptr;
    const Event *m_event = nullptr;
    // The trace store of the backward fit's MKFIT_TRACE hooks, null otherwise.
    const TraceStore *m_trace = nullptr;
    int m_current_region = -1;
    bool m_in_fwd = true;

    // Backward fit
    int m_CurNode[NN];
    const HoTNode *m_HoTNodeArr[NN];
  };

}  // end namespace mkfit
#endif
