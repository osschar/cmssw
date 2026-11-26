#!/usr/bin/env python3
"""g4s_stack.py GEO_A.root GEO_B.root FILE...: mkFit's material on the two sensors of an Outer Tracker stack against
the Geant4 material of that stack, per stack crossing (single gun, one primary per event, the outgoing leg in the
tracker as in g4s_tkmat.py).

A stack crossing: the primary's hits (its own sensitive steps, merged per DetId until a step on another DetId) whose
volume paths share the same module volume (the path up to its first component containing "Module"), exactly two of
them, in two different mkFit layers (the stack's two sensors). Truth:
  module : Geant4 X0 of the primary's own steps inside that module volume (the sensors and the module's other parts)
  layer  : Geant4 X0 of its own steps inside the layer's volume (the path component after Phase2OTBarrel or
           Phase2OTForward), from entering it before the first hit to leaving it after the second: the module plus
           the rod or disc structure the track crosses there
Model, as mkFit applies material on arriving at a hit: the sensor's radl times p/|p.n| (n the module normal, p the
direction of the hit's first step), summed over the two sensors, with the radl of GEO_A and of GEO_B (mkFit geometry
dumps as ROOT files from dump_mkfit_geo.C, e.g. pre3 and pre5). Per physical layer: mean truth and mean model per
crossing, and their ratios."""
import sys, math, collections
import ROOT
from SimG4Core.HelpfulWatchers.g4s_read import SnitchFile
ROOT.gSystem.Load("libRootG4Snitch.so")


def load_geo(fn):
    f = ROOT.TFile.Open(fn)
    d = {}
    for e in f.Get("M"):
        d[int(e.detid)] = (int(e.layer), float(e.radl), (float(e.nx), float(e.ny), float(e.nz)))
    f.Close()
    return d


GA, GB = load_geo(sys.argv[1]), load_geo(sys.argv[2])


def phys_name(lay):
    if 4 <= lay <= 15:
        return f"OT L{(lay - 4) // 2 + 1}"
    if 28 <= lay <= 37 or 50 <= lay <= 59:
        return f"TEDD D{((lay - 28) % 22) // 2 + 1}"
    return None


acc = collections.defaultdict(lambda: collections.defaultdict(float))
cnt = collections.Counter()
for fn in sys.argv[3:]:
    sf = SnitchFile(fn); f = sf.f
    sdcls = [str(getattr(d, "class")) for d in sf.rows("D")]
    trk_sd = {i for i, c in enumerate(sdcls) if "TkAccumulating" in c}
    V = []
    for v in sf.rows("V"):
        comps = str(v.path).split("/")
        mod = None
        for i, c in enumerate(comps):
            if "Module" in c:
                mod = "/".join(comps[:i + 1])
                break
        lay = None
        for i, c in enumerate(comps):
            if c.split(":")[0] in ("Phase2OTBarrel", "Phase2OTForward") and i + 1 < len(comps):
                lay = "/".join(comps[:i + 2])
                break
        V.append((float(v.x0), int(v.sd) in trk_sd, mod, lay))
    for ev in sf:
        p, s = ev.p, ev.s
        k = p[0].m_daughters_begin
        q = p[k]
        if q.m_charge == 0:
            continue
        gid = q.m_g4_id
        tcut, rmx = 1e30, 0.0
        for pp in s[k].m_path:
            r = math.hypot(pp.m_x.fX, pp.m_x.fY)
            rmx = max(rmx, r)
            if r > 118.0 or abs(pp.m_x.fZ) > 282.0 or r < rmx - 1.0:
                tcut = pp.m_x.fT
                break
        own = sorted([st for st in list(s[k].m_steps_sensitive) + list(s[k].m_steps_inert)
                      if st.m_g4_pid == gid and st.m_x_beg.fT < tcut], key=lambda st: st.m_x_beg.fT)
        # hits: first step index of each run of one DetId in a tracker sensitive volume
        hits = []
        for i, st in enumerate(own):
            if st.m_det_id == 0 or not (0 <= st.m_volume < len(V)) or not V[st.m_volume][1]:
                continue
            if hits and own[hits[-1]].m_det_id == st.m_det_id and i == hits[-1] + 1:
                continue
            if hits and own[hits[-1]].m_det_id == st.m_det_id:
                continue
            hits.append(i)
        bymod = collections.defaultdict(list)
        for i in hits:
            m = V[own[i].m_volume][2]
            if m:
                bymod[m].append(i)
        for m, hi in bymod.items():
            if len(hi) != 2:
                continue
            d0, d1 = int(own[hi[0]].m_det_id), int(own[hi[1]].m_det_id)
            if d0 not in GA or d1 not in GA or d0 not in GB or d1 not in GB:
                continue
            l0, l1 = GA[d0][0], GA[d1][0]
            if l0 == l1:
                continue
            name = phys_name(min(l0, l1))
            if name is None:
                continue
            x_mod = 0.0
            for st in own:
                vv = V[st.m_volume] if 0 <= st.m_volume < len(V) else None
                if vv and vv[2] == m and vv[0] > 0:
                    dx = st.m_x_end.fX - st.m_x_beg.fX; dy = st.m_x_end.fY - st.m_x_beg.fY
                    dz = st.m_x_end.fZ - st.m_x_beg.fZ
                    x_mod += math.sqrt(dx * dx + dy * dy + dz * dz) / vv[0]
            lv = V[own[hi[0]].m_volume][3]
            a = hi[0]
            while a > 0 and 0 <= own[a - 1].m_volume < len(V) and V[own[a - 1].m_volume][3] == lv:
                a -= 1
            b = hi[1]
            while b + 1 < len(own) and 0 <= own[b + 1].m_volume < len(V) and V[own[b + 1].m_volume][3] == lv:
                b += 1
            x_lay = 0.0
            for st in own[a:b + 1]:
                vv = V[st.m_volume]
                if vv[0] > 0:
                    dx = st.m_x_end.fX - st.m_x_beg.fX; dy = st.m_x_end.fY - st.m_x_beg.fY
                    dz = st.m_x_end.fZ - st.m_x_beg.fZ
                    x_lay += math.sqrt(dx * dx + dy * dy + dz * dz) / vv[0]
            mA = mB = 0.0
            for i, dd in ((hi[0], d0), (hi[1], d1)):
                st = own[i]
                dx = st.m_x_end.fX - st.m_x_beg.fX; dy = st.m_x_end.fY - st.m_x_beg.fY
                dz = st.m_x_end.fZ - st.m_x_beg.fZ
                ln = math.sqrt(dx * dx + dy * dy + dz * dz)
                if ln <= 0:
                    continue
                for G, w in ((GA, "A"), (GB, "B")):
                    n = G[dd][2]
                    c = abs(dx * n[0] + dy * n[1] + dz * n[2]) / ln
                    val = G[dd][1] / max(c, 1e-3)
                    if w == "A":
                        mA += val
                    else:
                        mB += val
            a_ = acc[name]
            a_["mod"] += x_mod; a_["lay"] += x_lay; a_["A"] += mA; a_["B"] += mB
            cnt[name] += 1
    f.Close()

print(f"stack crossings: Geant4 X0 in the module and in the layer volume, and mkFit's P + S as applied, A = "
      f"{sys.argv[1]}, B = {sys.argv[2]}; means per crossing")
print(f"{'layer':>9} {'n':>6} {'G4 mod':>7} {'G4 lay':>7} {'A':>7} {'B':>7} {'A/mod':>6} {'B/mod':>6} {'A/lay':>6} "
      f"{'B/lay':>6}")
order = [f"OT L{i}" for i in range(1, 7)] + [f"TEDD D{i}" for i in range(1, 6)]
for name in order:
    if not cnt[name]:
        continue
    a = acc[name]; n = cnt[name]
    print(f"{name:>9} {n:6d} {a['mod'] / n:7.4f} {a['lay'] / n:7.4f} {a['A'] / n:7.4f} {a['B'] / n:7.4f} "
          f"{a['A'] / a['mod']:6.2f} {a['B'] / a['mod']:6.2f} {a['A'] / a['lay']:6.2f} {a['B'] / a['lay']:6.2f}")
