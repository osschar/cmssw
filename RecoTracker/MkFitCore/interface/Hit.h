#ifndef RecoTracker_MkFitCore_interface_Hit_h
#define RecoTracker_MkFitCore_interface_Hit_h

#include "RecoTracker/MkFitCore/interface/Config.h"
#include "RecoTracker/MkFitCore/interface/MatrixSTypes.h"
#include "RecoTracker/MkFitCore/interface/MathInlineFunctions.h"

#include <vector>
#include <string_view>

namespace mkfit {

  struct MCHitInfo {
    MCHitInfo() {}
    MCHitInfo(int track, int layer, int ithlayerhit, int mcHitID)
        : mcTrackID_(track), layer_(layer), ithLayerHit_(ithlayerhit), mcHitID_(mcHitID) {}

    int mcTrackID_;
    int layer_;
    int ithLayerHit_;
    int mcHitID_;

    int mcTrackID() const { return mcTrackID_; }
    int layer() const { return layer_; }
    int mcHitID() const { return mcHitID_; }
    static void reset();
  };
  typedef std::vector<MCHitInfo> MCHitInfoVec;

  struct MeasurementState {
  public:
    MeasurementState() {}
    MeasurementState(const SVector3& p, const SMatrixSym33& e) : pos_(p), err_(e) {}

    const SVector3& parameters() const { return pos_; }
    const SMatrixSym33& errors() const { return err_; }

    SVector3 pos_;
    SMatrixSym33 err_;
  };

  class Hit {
  public:
    Hit() : mcHitID_(-1) {}

    Hit(const SVector3& position, const SMatrixSym33& error, int mcHitID = -1)
        : state_(position, error), mcHitID_(mcHitID) {}

    const SVector3& position() const { return state_.parameters(); }
    const SVector3& parameters() const { return state_.parameters(); }
    const SMatrixSym33& error() const { return state_.err_; }

    const float* posArray() const { return state_.pos_.Array(); }
    const float* parArray() const { return state_.pos_.Array(); }
    const float* errArray() const { return state_.err_.Array(); }

    // Non-const versions needed for CopyOut of Matriplex.
    SVector3& parameters_nc() { return state_.pos_; }
    SMatrixSym33& error_nc() { return state_.err_; }

    float r() const { return hipo(state_.parameters().At(0), state_.parameters().At(1)); }
    float x() const { return state_.parameters().At(0); }
    float y() const { return state_.parameters().At(1); }
    float z() const { return state_.parameters().At(2); }
    float exx() const { return state_.errors().At(0, 0); }
    float exy() const { return state_.errors().At(0, 1); }
    float eyy() const { return state_.errors().At(1, 1); }
    float ezz() const { return state_.errors().At(2, 2); }
    float phi() const { return getPhi(state_.parameters().At(0), state_.parameters().At(1)); }
    float eta() const {
      return getEta(state_.parameters().At(0), state_.parameters().At(1), state_.parameters().At(2));
    }
    float ephi() const { return getPhiErr2(x(), y(), exx(), eyy(), state_.errors().At(0, 1)); }
    float eeta() const {
      return getEtaErr2(x(),
                        y(),
                        z(),
                        exx(),
                        eyy(),
                        ezz(),
                        state_.errors().At(0, 1),
                        state_.errors().At(0, 2),
                        state_.errors().At(1, 2));
    }

    const MeasurementState& measurementState() const { return state_; }

    int mcHitID() const { return mcHitID_; }
    int layer(const MCHitInfoVec& globalMCHitInfo) const { return globalMCHitInfo[mcHitID_].layer(); }
    int mcTrackID(const MCHitInfoVec& globalMCHitInfo) const { return globalMCHitInfo[mcHitID_].mcTrackID(); }

    // Indices for "fake" hit addition
    // Only if fake_hit_idx==-1, then count as missing hit for candidate score
    static constexpr int kHitMissIdx = -1;         //  hit is missed
    static constexpr int kHitStopIdx = -2;         //  track is stopped
    static constexpr int kHitEdgeIdx = -3;         //  track not in sensitive region of detector
    static constexpr int kHitMaxClusterIdx = -5;   //  hit cluster size > maxClusterSize
    static constexpr int kHitInGapIdx = -7;        //  track passing through inactive module
    static constexpr int kHitCCCFilterIdx = -9;    //  hit filtered via CCC (unused)
    static constexpr int kHitFitOutlierIdx = -16;  //  hit removed by the final fit as an outlier: the index is
                                                   //  kHitFitOutlierIdx - (hit index), so that the hit stays known

    static constexpr int fitOutlierIdx(int hitIdx) { return kHitFitOutlierIdx - hitIdx; }
    static constexpr bool isFitOutlierIdx(int idx) { return idx <= kHitFitOutlierIdx; }
    static constexpr int hitIdxOfFitOutlier(int idx) { return kHitFitOutlierIdx - idx; }

    static constexpr int kStripMinChargePerCM = 1620;
    static constexpr int kChargePerCMBits = 8;
    static constexpr int kDetIdInLayerBits = 14;
    static constexpr int kClusterSizeBits = 5;
    static constexpr int kMaxClusterSize = (1 << kClusterSizeBits) - 1;

    // A pixel hit keeps its cluster's charge per cm of sensor thickness in charge_slot, in units of
    // kPixelChargeUnit electrons per cm (a MIP crossing at normal incidence gives about 8), with
    // kPixelChargeMax meaning that value or more, and kPixelChargeUnknown when the producer gave none.
    static constexpr float kPixelChargeUnit = 1e5f;
    static constexpr int kPixelChargeMax = (1 << kChargePerCMBits) - 2;
    static constexpr int kPixelChargeUnknown = (1 << kChargePerCMBits) - 1;

    struct PackedData {
      unsigned int detid_in_layer : kDetIdInLayerBits;
      // The packed charge, whose meaning depends on the hit type. Strips (phase 1): set_/get_strip_charge_pcm();
      // pixels: setupAsPixel(); the phase-2 outer tracker has none.
      unsigned int charge_slot : kChargePerCMBits;
      unsigned int span_rows : kClusterSizeBits;
      unsigned int span_cols : kClusterSizeBits;

      PackedData() : detid_in_layer(0), charge_slot(0), span_rows(0), span_cols(0) {}

      void set_strip_charge_pcm(int cpcm) {
        if (cpcm < kStripMinChargePerCM)
          charge_slot = 0;
        else
          charge_slot = std::min((1 << kChargePerCMBits) - 1, ((cpcm - kStripMinChargePerCM) >> 3) + 1);
      }
      unsigned int get_strip_charge_pcm() const {
        if (charge_slot == 0)
          return 0;
        else
          return ((charge_slot - 1) << 3) + kStripMinChargePerCM;
      }
    };

    unsigned int detIDinLayer() const { return pdata_.detid_in_layer; }
    unsigned int spanRows() const { return pdata_.span_rows + 1; }
    unsigned int spanCols() const { return pdata_.span_cols + 1; }

    // strip hits (phase 1): the cluster charge per cm of sensor thickness in ADC counts, 0 below the minimum
    unsigned int stripChargePerCM() const { return pdata_.get_strip_charge_pcm(); }
    static unsigned int stripMinChargePerCM() { return kStripMinChargePerCM; }
    static unsigned int stripMaxChargePerCM() { return kStripMinChargePerCM + (((1 << kChargePerCMBits) - 2) << 3); }
    static unsigned int maxSpan() { return kMaxClusterSize; }

    // pixel hits: the cluster's charge per cm of sensor thickness in electrons, rounded to kPixelChargeUnit and
    // capped at kPixelChargeMax units; -1 when not known
    float pixelChargePerCM() const {
      return pdata_.charge_slot == kPixelChargeUnknown ? -1.f : pdata_.charge_slot * kPixelChargeUnit;
    }

    // The packed charge slot itself, kChargePerCMBits wide, which stripChargePerCM() and pixelChargePerCM() decode.
    unsigned int chargeSlot() const { return pdata_.charge_slot; }
    // Sets the packed charge slot as given, e.g. one chargeSlot() returned.
    void setChargeSlot(unsigned int slot) { pdata_.charge_slot = slot; }

    // charge_per_cm: the cluster's charge per cm of sensor thickness in electrons; < 0 when not known
    void setupAsPixel(unsigned int id, int rows, int cols, float charge_per_cm = -1.f) {
      pdata_.detid_in_layer = id;
      pdata_.charge_slot = charge_per_cm < 0.f
                               ? kPixelChargeUnknown
                               : int(std::min(float(kPixelChargeMax), charge_per_cm * (1.f / kPixelChargeUnit) + 0.5f));
      pdata_.span_rows = std::min(kMaxClusterSize, rows - 1);
      pdata_.span_cols = std::min(kMaxClusterSize, cols - 1);
    }

    void setupAsStrip(unsigned int id, int cpcm, int rows) {
      pdata_.detid_in_layer = id;
      pdata_.set_strip_charge_pcm(cpcm);
      pdata_.span_rows = std::min(kMaxClusterSize, rows - 1);
    }

  private:
    MeasurementState state_;
    int mcHitID_;
    PackedData pdata_;
  };

  typedef std::vector<Hit> HitVec;

  struct HitOnTrack {
    int index : 24;
    int layer : 8;

    HitOnTrack() : index(-1), layer(-1) {}
    HitOnTrack(int i, int l) : index(i), layer(l) {}

    bool operator<(const HitOnTrack o) const {
      if (layer != o.layer)
        return layer < o.layer;
      return index < o.index;
    }
  };

  typedef std::vector<HitOnTrack> HoTVec;

  void print(std::string_view label, const MeasurementState& s);

}  // end namespace mkfit
#endif
