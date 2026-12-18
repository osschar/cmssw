// tgeo_tracker_vols.C(in, out): one line per logical volume under tracker:Tracker in a TGeo export (Fireworks'
// cmsSimGeom-*.root, TGeoManager "cmsGeo"): name, material, density, X0, capacity, number of daughters. Two exports
// compared with diff (2026-11-26: D123 of CMSSW_16_0_X_2025-09-29-2300 against D128 of pre5, 3025 volumes each,
// identical except Capacity() of TGeoCompositeShape, which ROOT estimates by sampling and which differs call to call).
//   root -l -b -q 'tgeo_tracker_vols.C+("cmsSimGeom-Run4D123.root", "d123.txt")'
#include "TFile.h"
#include "TGeoManager.h"
#include "TGeoVolume.h"
#include "TGeoNode.h"
#include <fstream>
#include <map>
#include <set>
#include <string>
void walk(TGeoVolume* v, std::set<TGeoVolume*>& seen) {
  if (!seen.insert(v).second) return;
  for (int i = 0; i < v->GetNdaughters(); ++i) walk(v->GetNode(i)->GetVolume(), seen);
}
void tgeo_tracker_vols(const char* in, const char* out) {
  TGeoManager::SetVerboseLevel(0);
  TFile f(in);
  auto* g = (TGeoManager*)f.Get("cmsGeo");
  TGeoVolume* trk = nullptr;
  for (auto* o : *g->GetListOfVolumes()) {
    std::string n = o->GetName();
    if (n == "tracker:Tracker") { trk = (TGeoVolume*)o; break; }
  }
  if (!trk) { printf("no tracker:Tracker in %s\n", in); return; }
  std::set<TGeoVolume*> seen;
  walk(trk, seen);
  std::map<std::string, std::string> rows;
  for (auto* v : seen) {
    auto* m = v->GetMaterial();
    char buf[512];
    snprintf(buf, sizeof buf, "%s %.6g %.6g %.6g %d", m ? m->GetName() : "-", m ? m->GetDensity() : 0.,
             m ? m->GetRadLen() : 0., v->Capacity(), v->GetNdaughters());
    rows[v->GetName()] = buf;
  }
  std::ofstream o(out);
  for (auto& [k, s] : rows) o << k << " " << s << "\n";
  printf("%s: %zu tracker volumes\n", in, rows.size());
}
