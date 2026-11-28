// g4s_tksteps.C(in, out_prefix): the tracker's sensitive steps of a G4Snitch file as CSV, for comparisons with CMS's
// own truth (PSimHits, SimTracks) per hit.
//   <out_prefix>-steps.csv : entry,anc,anc_g4id,g4_pid,pdg,detid,edep_MeV,xb,yb,zb,tb,xe,ye,ze
//     every step in s[anc].m_steps_sensitive with a tracker DetId (detid >> 28 == 1); anc is the index of the
//     particle the step is filed under (the stepping track itself, or its nearest tracked ancestor), g4_pid and pdg
//     the stepping track's own Geant4 id and PDG code
//   <out_prefix>-parts.csv : entry,index,g4_id,pdg,charge,parent,parent_g4id,birth_proc,birth_name,was_tracked,ekin_MeV
//     every particle the snitch keeps; birth_proc the Geant4 process sub-type of its creator (-1 for a primary or a
//     particle the snitch never tracked)
// Run with the area's environment:
//   root -l -b -q -e 'gSystem->Load("libRootG4Snitch.so")' 'g4s_tksteps.C+("G4Snitch.root", "out/T1_pi_pt1_s1")'
#include "SimG4Core/HelpfulWatchers/interface/G4SnitchReader.h"
#include <cstdio>
#include <string>
#include <vector>

void g4s_tksteps(const char* in, const char* out_prefix) {
  G4SnitchFile sf(in);
  auto pnames = sf.column<std::string>("P", "name");
  auto psub = sf.column<int>("P", "subtype");
  FILE* fs = fopen((std::string(out_prefix) + "-steps.csv").c_str(), "w");
  FILE* fp = fopen((std::string(out_prefix) + "-parts.csv").c_str(), "w");
  fprintf(fs, "entry,anc,anc_g4id,g4_pid,pdg,detid,edep_MeV,xb,yb,zb,tb,xe,ye,ze\n");
  fprintf(fp, "entry,index,g4_id,pdg,charge,parent,parent_g4id,birth_proc,birth_name,was_tracked,ekin_MeV\n");
  long nst = 0;
  for (long k = 0; k < sf.n_events(); ++k) {
    sf.load(k);
    const auto& P = *sf.p;
    const auto& S = *sf.s;
    for (size_t j = 0; j < P.size(); ++j) {
      const auto& q = P[j];
      int par = q.m_parent;
      int par_id = (par >= 0 && par < (int)P.size()) ? P[par].m_g4_id : -1;
      int bp = q.m_birth_proc;
      double e = q.m_p_birth.fT, m = q.m_mass;
      fprintf(fp, "%ld,%zu,%d,%d,%d,%d,%d,%d,%s,%d,%.6g\n", k, j, q.m_g4_id, q.m_pdg, q.m_charge, par, par_id,
              bp >= 0 ? psub[bp] : -1, bp >= 0 ? pnames[bp].c_str() : "-", (int)q.m_was_tracked, 1000. * (e - m));
    }
    for (size_t j = 0; j < S.size() && j < P.size(); ++j) {
      for (const auto& st : S[j].m_steps_sensitive) {
        if ((st.m_det_id >> 28) != 1)
          continue;
        fprintf(fs, "%ld,%zu,%d,%d,%d,%u,%.6g,%.6f,%.6f,%.6f,%.5f,%.6f,%.6f,%.6f\n", k, j, P[j].m_g4_id, st.m_g4_pid,
                st.m_pdg, st.m_det_id, st.m_edep.m_total, st.m_x_beg.fX, st.m_x_beg.fY, st.m_x_beg.fZ, st.m_x_beg.fT,
                st.m_x_end.fX, st.m_x_end.fY, st.m_x_end.fZ);
        ++nst;
      }
    }
  }
  fclose(fs);
  fclose(fp);
  printf("%s: %ld events, %ld tracker sensitive steps\n", in, sf.n_events(), nst);
}
