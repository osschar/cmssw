#!/usr/bin/env python3
"""g4s_tgeo_loc.py ETAMIN ETAMAX ENVELOPES DIFFUSE FILE...: where the TGeo diffuse table differs from Geant4, along true
tracks with ETAMIN <= |eta| < ETAMAX.

Same tracks and envelope classification as g4s_tgeo_cmp.py: each own Geant4 step between the first and the last
tracker hit is cut into pieces of at most G4S_PIECE cm (default 0.25 here; 0.02, g4s_tgeo_cmp.py's default, resolves
the table's 0.2 cm r cells), and each piece is classified by its mid point (r, z). Prints, per track:
  - by r (0.5 cm bins): Geant4 X0 outside the envelopes, the diffuse table over the same pieces, and Geant4 inside;
  - by Geant4 volume (leaf name, copy numbers dropped, as g4s_tkmat_vol.py) for the pieces outside the envelopes:
    Geant4 X0 and the table integrated over the same pieces;
  - the table's material on pieces whose Geant4 volume has X0 > 1000 cm (air-like), i.e. material the table places
    where Geant4 has none at that point of this track;
  - Geant4 outside the envelopes with the table's own rule (mb_diffuse_table): a whole step in one volume is inside
    or outside by its mid point, not cut into pieces. For tracks near radial a step through a thin volume is close
    to the table's radial chord through it."""
import sys, os, math, collections
import numpy as np
import ROOT
from SimG4Core.HelpfulWatchers.g4s_read import SnitchFile
ROOT.gSystem.Load("libRootG4Snitch.so")

emin, emax = float(sys.argv[1]), float(sys.argv[2])
envf, difff = sys.argv[3], sys.argv[4]
E = []
for line in open(envf):
    a = line.split()
    if a[0] == "E":
        E.append(tuple(float(x) for x in a[1:5]))
E = np.array(E)

fd = ROOT.TFile.Open(difff)
hx = fd.Get("diffuse_x0")
nz, nr = hx.GetNbinsX(), hx.GetNbinsY()
zmin, zmax = hx.GetXaxis().GetXmin(), hx.GetXaxis().GetXmax()
rmin, rmax = hx.GetYaxis().GetXmin(), hx.GetYaxis().GetXmax()
TX = np.array([[hx.GetBinContent(i + 1, j + 1) for j in range(nr)] for i in range(nz)])

RB = 0.5
PIECE = float(os.environ.get("G4S_PIECE", "0.25"))  # cm, maximum piece length
keyidx = {}
nrb = int(120 / RB)
h_out, h_tg, h_in = np.zeros(nrb), np.zeros(nrb), np.zeros(nrb)
vol_g4, vol_tg = collections.Counter(), collections.Counter()
h_out_s = np.zeros(nrb)
vol_s = collections.Counter()
air_tg = 0.0
ntrk = 0
for fn in sys.argv[5:]:
    sf = SnitchFile(fn); f = sf.f
    sdcls = [str(getattr(d, "class")) for d in sf.rows("D")]
    trk_sd = {i for i, c in enumerate(sdcls) if "TkAccumulating" in c}
    V = []
    for v in sf.rows("V"):
        comps = [c.split(":")[0] for c in str(v.path).split("/")]
        if "Tracker" in comps:
            sub = comps[comps.index("Tracker") + 1:]
            key = "/".join(sub[:1] + sub[-1:]) if sub else "Tracker"
        else:
            key = "/".join(comps[2:4]) + "/" + comps[-1]
        V.append((key, float(v.x0), int(v.sd) in trk_sd))
    for ev in sf:
        p, s = ev.p, ev.s
        k = p[0].m_daughters_begin
        q = p[k]
        pb = q.m_p_birth
        pt = math.hypot(pb.fX, pb.fY)
        if q.m_charge == 0 or not emin <= abs(math.asinh(pb.fZ / pt)) < emax:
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
        hit_i = [i for i, st in enumerate(own) if st.m_det_id != 0 and 0 <= st.m_volume < len(V) and V[st.m_volume][2]]
        if len(hit_i) < 2:
            continue
        ntrk += 1
        P, vk = [], []
        for st in own[hit_i[0]:hit_i[-1] + 1]:
            a = (st.m_x_beg.fX, st.m_x_beg.fY, st.m_x_beg.fZ)
            b = (st.m_x_end.fX, st.m_x_end.fY, st.m_x_end.fZ)
            d = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
            ln = math.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2)
            key, x0, _ = V[st.m_volume]
            if ln <= 0 or x0 <= 0:
                continue
            n = max(1, int(math.ceil(ln / PIECE)))
            for j in range(n):
                u = (j + 0.5) / n
                P.append((a[0] + u * d[0], a[1] + u * d[1], a[2] + u * d[2], ln / n, 1.0 / x0,
                          math.hypot(a[0] + 0.5 * d[0], a[1] + 0.5 * d[1]), a[2] + 0.5 * d[2]))
                vk.append(keyidx.setdefault(key, len(keyidx)))
        P = np.array(P)
        r = np.hypot(P[:, 0], P[:, 1])
        z = P[:, 2]
        dl, ix0 = P[:, 3], P[:, 4]
        inside = np.zeros(len(P), dtype=bool)
        inside_s = np.zeros(len(P), dtype=bool)
        sr, sz = P[:, 5], P[:, 6]
        for e in E:
            inside |= (r >= e[0]) & (r <= e[1]) & (z >= e[2]) & (z <= e[3])
            inside_s |= (sr >= e[0]) & (sr <= e[1]) & (sz >= e[2]) & (sz <= e[3])
        iz = np.clip(((z - zmin) / (zmax - zmin) * nz).astype(int), 0, nz - 1)
        ir = np.clip(((r - rmin) / (rmax - rmin) * nr).astype(int), 0, nr - 1)
        g4x, tgx = dl * ix0, dl * TX[iz, ir]
        rb = np.clip((r / RB).astype(int), 0, nrb - 1)
        np.add.at(h_out, rb[~inside], g4x[~inside])
        np.add.at(h_in, rb[inside], g4x[inside])
        np.add.at(h_tg, rb, tgx)
        np.add.at(h_out_s, rb[~inside_s], g4x[~inside_s])
        for i in np.nonzero(inside != inside_s)[0]:
            vol_s[int(vk[i])] += g4x[i] * (1 if inside[i] else -1)
        vk = np.array(vk)
        ko = vk[~inside]
        sg = np.bincount(ko, weights=g4x[~inside], minlength=len(keyidx))
        st = np.bincount(ko, weights=tgx[~inside], minlength=len(keyidx))
        for kk in np.nonzero(sg + st)[0]:
            vol_g4[kk] += sg[kk]
            vol_tg[kk] += st[kk]
        air_tg += tgx[(ix0 < 1e-3) & ~inside].sum()
    f.Close()

names = {v: k for k, v in keyidx.items()}
print(f"{ntrk} tracks, {emin} <= |eta| < {emax}; X0 per track between the first and the last hit; pieces <= {PIECE} cm")
print(f"totals: G4 outside {h_out.sum() / ntrk:.4f}, table {h_tg.sum() / ntrk:.4f}, ratio {h_tg.sum() / h_out.sum():.3f}; "
      f"G4 inside {h_in.sum() / ntrk:.4f}; table on air-like pieces (X0 > 1000 cm) {air_tg / ntrk:.4f}")
print(f"Geant4 outside with the table's rule (whole step by its mid point): {h_out_s.sum() / ntrk:.4f}, "
      f"table / that {h_tg.sum() / h_out_s.sum():.3f}")
print("volumes whose material changes side between the two rules (+: outside only with the step rule), per track:")
for key in sorted(vol_s, key=lambda k: -abs(vol_s[k]))[:12]:
    print(f"  {vol_s[key] / ntrk:+8.4f}  {names[key]}")
print(f"\nby r ({RB} cm bins), rows where G4 outside or the table exceeds 0.0005 per track")
print(f"{'r':>6} {'G4 out':>8} {'table':>8} {'tab-G4':>8} {'G4 in':>8}")
for i in range(nrb):
    o, t, n = h_out[i] / ntrk, h_tg[i] / ntrk, h_in[i] / ntrk
    if o > 5e-4 or t > 5e-4:
        print(f"{i * RB:6.1f} {o:8.4f} {t:8.4f} {t - o:+8.4f} {n:8.4f}")
print("\nby Geant4 volume, pieces outside the envelopes, volumes above 0.0005 per track (G4 or table)")
print(f"{'G4':>8} {'table':>8} {'tab-G4':>8}  volume")
for key in sorted(vol_g4, key=lambda k: -vol_g4[k]):
    o, t = vol_g4[key] / ntrk, vol_tg[key] / ntrk
    if o > 5e-4 or t > 5e-4:
        print(f"{o:8.4f} {t:8.4f} {t - o:+8.4f}  {names[key]}")
