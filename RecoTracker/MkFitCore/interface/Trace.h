#ifndef RecoTracker_MkFitCore_interface_Trace_h
#define RecoTracker_MkFitCore_interface_Trace_h

//==============================================================================
// The trace of MkFinderV2p2 (MKFIT_TRACE), as MkFitCore sees it: the store and
// the records from CmsJuice/Trace, and the trace sink.
//
// The records, the store the hooks write them into and apply_trace_truth() are
// in the header-only package CmsJuice/Trace, part of CmsJuice in
// trackreco/mkFit-external. A trace build needs it in its source tree: a scram
// area links it into src/CmsJuice (CmsJuice/README.md), and the standalone takes
// it from its mkFit-external checkout. This header is the only place MkFitCore
// names CmsJuice.
//
// MkFitCore includes this header only under MKFIT_TRACE.
//==============================================================================

#include "CmsJuice/Trace/interface/TraceStore.h"  // mkfit::TraceStore and the trace records

#include <functional>
#include <string_view>
#include <vector>

namespace mkfit {

  class Track;

  //==============================================================================
  // The trace sink -- how a store leaves the event. The CMSSW producer calls the
  // registered sink at the end of each event with its stream's store and what
  // it knows about the event; a writer outside MkFitCore registers it. MkFitCore
  // itself does no I/O. Defined in src/Trace.cc (MKFIT_TRACE builds only).
  //
  // Not thread safe: set the sink before the first event and clear it after the
  // last one. The sink itself is called from every stream and must lock.
  //==============================================================================

  struct TraceEventInfo {
    unsigned int run = 0;
    unsigned int lumi = 0;
    unsigned long long event = 0;
    std::string_view module;                         // label of the producing module
    int n_seeds_in = 0;                              // seeds in the producer's input, before seed cleaning
    const std::vector<Track> *seeds = nullptr;       // after cleaning: TrCandMeta::seed indexes these
    const std::vector<Track> *out_tracks = nullptr;  // mkFit's output, after the duplicate cleaner
  };

  using TraceSink = std::function<void(const TraceStore &, const TraceEventInfo &)>;

  void set_trace_sink(TraceSink sink);
  const TraceSink &trace_sink();

}  // namespace mkfit

#endif
