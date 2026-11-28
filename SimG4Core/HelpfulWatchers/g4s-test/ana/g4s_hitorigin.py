#!/usr/bin/env python3
"""g4s_hitorigin.py LISTDIR STEPSDIR OUTPREFIX: the per-hit "own / secondary" classes of MkFitTraceHitOrigin
(MkFitFWFF/Trace, branch fwff-tracing) against the Geant4 steps of G4Snitch. Writes OUTPREFIX-hits.csv (one row per
hit) and OUTPREFIX-summary.txt.

LISTDIR: pions-{hits,simhits,simtracks}.csv of MkFitTraceHitOrigin (fwff-tracing, b1488ff3d6f; columns in
mkfit-results/fwff-tracing/2026-11-24/pions-snitch/README.md). STEPSDIR: <tag with / as _>-{steps,parts}.csv from
g4s_tksteps.C. Event (tag, event) = snitch file of the tag, entry event-1.

Per mkFit hit, the snitch's tracker steps on the hit's DetId are taken into the hit's local frame
(lx = ux.(x-o), ly = uy.(x-o)), each step's segment is clipped to the cluster's box [lx0, lx1] x [ly0, ly1] widened
by a margin (MARGIN_OT, MARGIN_PIX cm, for the Lorentz drift and diffusion), and the step's deposit is taken in
proportion to the clipped length. A deposit is "own" when its stepping track (m_g4_pid) is a CMS SimTrack of the
event (simtracks.csv), "secondary" otherwise; the snitch's class is the larger (own wins a tie), as in the list.
"""
import sys, os, csv, math, collections
import numpy as np

listdir, stepsdir, outp = sys.argv[1], sys.argv[2], sys.argv[3]
MARGIN_OT = float(os.environ.get("MARGIN_OT", "0.010"))
MARGIN_PIX = float(os.environ.get("MARGIN_PIX", "0.002"))


def rows(fn):
    with open(fn) as f:
        yield from csv.DictReader(f)


# CMS SimTracks per event
simtracks = collections.defaultdict(dict)
st_kin = {}   # (tag, event, trackid) -> (kinetic energy GeV, vertex inside CMS's tracker volume r < 120, |z| < 300 cm)
for r in rows(f"{listdir}/pions-simtracks.csv"):
    simtracks[(r["tag"], int(r["event"]))][int(r["trackid"])] = (int(r["pdg"]), int(r["vert_proc"]),
                                                                 int(r["parent_trackid"]))
    e, px, py, pz = (float(r[c]) for c in ("e", "px", "py", "pz"))
    mass = math.sqrt(max(e * e - px * px - py * py - pz * pz, 0.0))
    inside = math.hypot(float(r["vx"]), float(r["vy"])) < 120 and abs(float(r["vz"])) < 300
    st_kin[(r["tag"], int(r["event"]), int(r["trackid"]))] = (e - mass, inside)
# sim hits per hit, and per sim hit (deduplicated)
simhits_of_hit = collections.defaultdict(list)
simhit_rows = {}
for r in rows(f"{listdir}/pions-simhits.csv"):
    key = (r["tag"], int(r["event"]), int(r["layer"]), int(r["idx"]))
    simhits_of_hit[key].append(r)
    simhit_rows[(r["tag"], int(r["event"]), r["coll"], int(r["simhit"]))] = r
hits = list(rows(f"{listdir}/pions-hits.csv"))
tags = sorted({h["tag"] for h in hits})

# snitch steps and particles, per (tag, entry)
steps = {}   # (tag, entry) -> dict detid -> np.array rows [g4_pid, pdg, anc_g4id, edep, xb, yb, zb, xe, ye, ze, tb]
parts = {}   # (tag, entry) -> dict g4_id -> (pdg, parent_g4id, birth_proc, birth_name, was_tracked, ekin)
for tag in tags:
    base = f"{stepsdir}/{tag.replace('/', '_')}"
    tmp = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows(base + "-steps.csv"):
        tmp[int(r["entry"])][int(r["detid"])].append(
            (int(r["g4_pid"]), int(r["pdg"]), int(r["anc_g4id"]), float(r["edep_MeV"]), float(r["xb"]), float(r["yb"]),
             float(r["zb"]), float(r["xe"]), float(r["ye"]), float(r["ze"]), float(r["tb"])))
    for e, d in tmp.items():
        steps[(tag, e)] = {det: np.array(v) for det, v in d.items()}
    for r in rows(base + "-parts.csv"):
        if int(r["g4_id"]) <= 0:
            continue
        parts.setdefault((tag, int(r["entry"])), {})[int(r["g4_id"])] = (
            int(r["pdg"]), int(r["parent_g4id"]), int(r["birth_proc"]), r["birth_name"], int(r["was_tracked"]),
            float(r["ekin_MeV"]))


def clip_frac(a, b, x0, x1, y0, y1):
    """fraction of segment a->b (2D) inside the box (Liang-Barsky); a point counts 1 if inside"""
    dx, dy = b[0] - a[0], b[1] - a[1]
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, a[0] - x0), (dx, x1 - a[0]), (-dy, a[1] - y0), (dy, y1 - a[1])):
        if p == 0:
            if q < 0:
                return 0.0
        else:
            t = q / p
            if p < 0:
                t0 = max(t0, t)
            else:
                t1 = min(t1, t)
            if t0 > t1:
                return 0.0
    return t1 - t0


def chain(pt, g, maxlen=6):
    """PDG codes from g up the snitch's parent links (tracked particles only)"""
    out = []
    while g in pt and len(out) < maxlen and pt[g][0] != 0:
        out.append(pt[g][0])
        g = pt[g][1]
    return out


NAMES = {11: "e-", -11: "e+", 22: "gamma", 211: "pi+", -211: "pi-", 2212: "p", 2112: "n", 13: "mu-", -13: "mu+",
         321: "K+", -321: "K-", 1000010020: "d"}


def nm(pdg):
    return NAMES.get(pdg, str(pdg))


out_rows = []
cnt = collections.Counter()
own_frac_pairs = []          # (their f_own / (f_own + f_sec), snitch own fraction) for mixed hits
sec_dom = collections.Counter()      # snitch's dominant secondary depositor, for their secondary-dominated hits
sec_dom_agree = collections.Counter()
sec_chain = collections.Counter()
sec_trk = collections.Counter()
blind = collections.Counter()
sec_own = collections.Counter()
sec_own_pdg = collections.Counter()
cover = []                   # in-box deposit / all deposit on the DetId
for h in hits:
    tag, ev = h["tag"], int(h["event"])
    key = (tag, ev - 1)
    det = int(h["detid"])
    st_map = simtracks.get((tag, ev), {})
    pt = parts.get(key, {})
    S = steps.get(key, {}).get(det)
    their = int(h["cls"])
    pix = int(h["is_pixel"]) == 1
    m = MARGIN_PIX if pix else MARGIN_OT
    x0, x1 = float(h["lx0"]) - m, float(h["lx1"]) + m
    y0, y1 = float(h["ly0"]) - m, float(h["ly1"]) + m
    o = np.array([float(h["mod_gx"]), float(h["mod_gy"]), float(h["mod_gz"])])
    ux = np.array([float(h["ux_x"]), float(h["ux_y"]), float(h["ux_z"])])
    uy = np.array([float(h["uy_x"]), float(h["uy_y"]), float(h["uy_z"])])
    dep = collections.defaultdict(float)
    tot_det = 0.0
    if S is not None:
        tot_det = S[:, 3].sum()
        B = S[:, 4:7] - o
        E = S[:, 7:10] - o
        bl = np.stack([B @ ux, B @ uy], axis=1)
        el = np.stack([E @ ux, E @ uy], axis=1)
        for i in range(len(S)):
            f = clip_frac(bl[i], el[i], x0, x1, y0, y1)
            if f > 0:
                dep[(int(S[i, 0]), int(S[i, 1]), int(S[i, 2]))] += f * S[i, 3]
    tot = sum(dep.values())
    if tot_det > 0:
        cover.append(tot / tot_det)
    own = sum(v for k, v in dep.items() if k[0] in st_map)
    sec = tot - own
    if tot <= 0:
        sn = 0
    else:
        sn = 1 if own >= sec else 2
    mixed = int(h["mixed"])
    cnt[(their, sn, mixed)] += 1
    if tot > 0 and mixed:
        fo, fs = float(h["f_own"]), float(h["f_sec"])
        if fo + fs > 0:
            own_frac_pairs.append((fo / (fo + fs), own / tot))
    # the dominant secondary depositor in the snitch
    secs = sorted(((v, k) for k, v in dep.items() if k[0] not in st_map), reverse=True)
    d_sec = secs[0][1] if secs else None
    if their == 2 and d_sec is not None:
        g, pdg, anc = d_sec
        tracked = g in pt
        if tracked:
            q = pt[g]
            sec_trk["tracked by the snitch"] += 1
            sec_dom[(nm(pdg), q[3])] += 1
            sec_chain[" <- ".join(nm(x) for x in chain(pt, g))] += 1
            parent = q[1]
        else:
            sec_trk["untracked, filed under " + nm(pt[anc][0]) if anc in pt else "untracked"] += 1
            sec_dom[(nm(pdg), "untracked (creator unknown)")] += 1
            sec_chain[nm(pdg) + " <~ " + " <- ".join(nm(x) for x in chain(pt, anc))] += 1
            parent = anc
        sec_dom_agree["pdg equal" if pdg == int(h["sec_pdg"]) else "pdg differs"] += 1
        sec_dom_agree["their trackid = snitch parent/ancestor" if parent == int(h["sec_trackid"])
                      else "their trackid != snitch parent/ancestor"] += 1
    owns = sorted(((v, k) for k, v in dep.items() if k[0] in st_map), reverse=True)
    d_own = owns[0][1] if owns else None
    if their == 2 and sn == 1 and d_own is not None:
        g = d_own[0]
        tr = int(h["dom_trackid"])
        cmspar = st_map[g][2]
        if g == tr:
            rel = "is their trackid"
        elif cmspar == tr:
            rel = "is a SimTrack whose CMS parent is their trackid"
        else:
            rel = "is a SimTrack, other relation"
        dclass = {0: "own", 1: "secondary", 2: "orphan"}.get(int(h["dom_class"]), h["dom_class"])
        sec_own[(f"their dominant sim hit {dclass}", rel, "mixed" if mixed else "not mixed")] += 1
        sec_own_pdg[(nm(st_map[g][0]), nm(st_map.get(tr, (0,))[0]) if tr in st_map else f"no SimTrack {tr}",
                     st_map[g][1])] += 1
    # their own-dominated hits that the snitch calls secondary-dominated: what deposited
    if their == 1 and sn == 2 and d_sec is not None:
        g, pdg, anc = d_sec
        dtr = int(h["dom_trackid"])
        dpdg = st_map.get(dtr, (0,))[0]
        rel = "under their own track" if anc == dtr or (g in pt and pt[g][1] == dtr) else "under another track"
        crt = pt[g][3] if g in pt else "untracked"
        blind[(f"their dominant SimTrack {nm(dpdg)}", f"snitch's dominant {nm(pdg)} ({crt})", rel,
               "mixed" if mixed else "not mixed")] += 1
    out_rows.append((tag, ev, h["layer"], h["idx"], det, their, mixed, h["f_own"], h["f_sec"], f"{tot:.6g}",
                     f"{own:.6g}", f"{sec:.6g}", sn, len(dep), d_sec[0] if d_sec else -1, d_sec[1] if d_sec else 0,
                     int(d_sec[0] in pt) if d_sec else -1, pt[d_sec[0]][3] if d_sec and d_sec[0] in pt else "-"))

with open(outp + "-hits.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(["tag", "event", "layer", "idx", "detid", "cls", "mixed", "f_own", "f_sec", "g4_box_MeV", "g4_own_MeV",
                "g4_sec_MeV", "g4_cls", "g4_n_tracks", "g4_dom_sec_id", "g4_dom_sec_pdg", "g4_dom_sec_tracked",
                "g4_dom_sec_creator"])
    w.writerows(out_rows)

# per sim hit, against eloss_keV: for an own sim hit the deposit of the steps with its Geant4 id on the DetId; for a
# secondary or orphan sim hit the other Geant4 track of its type whose deposit on the DetId is closest, and how that
# track relates to the sim hit's trackid
ratio_own, ratio_sec = [], []
sec_match = collections.Counter()
for (tag, ev, coll, idx), r in simhit_rows.items():
    S = steps.get((tag, ev - 1), {}).get(int(r["detid"]))
    if S is None:
        continue
    tid = int(r["trackid"])
    el = float(r["eloss_keV"]) / 1000.
    if el <= 0:
        continue
    if int(r["class"]) == 0:
        ratio_own.append(S[S[:, 0] == tid, 3].sum() / el)
    elif int(r["class"]) in (1, 2):
        st_map = simtracks.get((tag, ev), {})
        pt = parts.get((tag, ev - 1), {})
        sums = collections.defaultdict(float)
        for row in S:
            if int(row[0]) != tid and int(row[1]) == int(r["pdg"]):
                sums[(int(row[0]), int(row[2]))] += row[3]
        best = min(sums.items(), key=lambda kv: abs(kv[1] / el - 1), default=None)
        cl = "secondary" if int(r["class"]) == 1 else "orphan"
        if best is None:
            sec_match[f"{cl}: no other Geant4 track of its type on the DetId"] += 1
            continue
        (g, anc), v = best
        ratio_sec.append(v / el)
        if abs(v / el - 1) >= 0.01:
            sec_match[f"{cl}: no match within 1 %"] += 1
            continue
        if g in st_map:
            ek, ins = st_kin[(tag, ev, g)]
            eb = "Ekin < 0.05" if ek < 0.05 else ("0.05 <= Ekin < 0.2" if ek < 0.2 else "Ekin >= 0.2")
            sec_match[f"{cl}: depositor is a SimTrack, CMS parent " +
                      ("= its trackid" if st_map[g][2] == tid else "!= its trackid") +
                      f"; vertex {'inside' if ins else 'outside'} the tracker volume; {eb} GeV"] += 1
        else:
            par = pt[g][1] if g in pt else anc
            how = "snitch-tracked, parent" if g in pt else "untracked, nearest snitch-tracked ancestor"
            sec_match[f"{cl}: depositor not a SimTrack, {how} " +
                      ("= its trackid" if par == tid else "!= its trackid")] += 1

CLS = {1: "own", 2: "secondary", 3: "unknown", 0: "no G4 deposit in box"}
with open(outp + "-summary.txt", "w") as f:
    def P(*a):
        print(*a, file=f)
    P(f"hits {len(hits)}; margins: outer tracker {MARGIN_OT} cm, pixel {MARGIN_PIX} cm")
    cv = np.array(cover)
    P(f"G4 deposit inside the cluster box / all G4 deposit on the DetId: median {np.median(cv):.3f}, "
      f"mean {cv.mean():.3f} (several clusters per DetId lower it)")
    P("\n1. their class (dominant charge) against the snitch's (dominant deposit), by their mixed flag")
    P(f"{'theirs':>10} {'mixed':>5} {'G4 own':>8} {'G4 sec':>8} {'no G4':>6} {'agree':>7}")
    for th in (1, 2):
        for mx in (0, 1):
            a, b, c = cnt[(th, 1, mx)], cnt[(th, 2, mx)], cnt[(th, 0, mx)]
            n = a + b + c
            if n:
                ag = (a if th == 1 else b) / n
                P(f"{CLS[th]:>10} {mx:5d} {a:8d} {b:8d} {c:6d} {100 * ag:6.2f}%")
    P("\n2. mixed hits: own share of the signal, theirs (charge) against the snitch's (deposit in the box)")
    if own_frac_pairs:
        A = np.array(own_frac_pairs)
        d = A[:, 1] - A[:, 0]
        P(f"  n {len(A)}, mean difference (G4 - theirs) {d.mean():+.3f}, median |difference| {np.median(abs(d)):.3f}, "
          f"90 % |difference| {np.quantile(abs(d), 0.9):.3f}, correlation {np.corrcoef(A[:, 0], A[:, 1])[0, 1]:.3f}")
    P("\n3. their secondary-dominated hits: the snitch's largest secondary depositor (not a CMS SimTrack)")
    for k, v in sec_trk.most_common():
        P(f"  {v:6d}  {k}")
    for k, v in sec_dom_agree.most_common():
        P(f"  {v:6d}  {k}")
    P("  by particle and creating process (the snitch knows the creator only for tracked particles):")
    for k, v in sec_dom.most_common(25):
        P(f"  {v:6d}  {k[0]:>6}  {k[1]}")
    P("  parent chain (<- tracked parent; <~ filed under the nearest tracked ancestor):")
    for k, v in sec_chain.most_common(25):
        P(f"  {v:6d}  {k}")
    P("\n3b. their secondary-dominated hits that the snitch finds own-dominated: the dominant SimTrack depositor")
    for k, v in sec_own.most_common(20):
        P(f"  {v:6d}  {' / '.join(k)}")
    P("  by (depositor's type, their trackid's type, the depositor's CMS creating process):")
    for k, v in sec_own_pdg.most_common(20):
        P(f"  {v:6d}  {k[0]:>6} {k[1]:>14}  proc {k[2]}")
    P("\n4. their own-dominated hits that the snitch finds secondary-dominated")
    for k, v in blind.most_common(25):
        P(f"  {v:6d}  {' / '.join(k)}")
    P("\n5. per sim hit: the snitch's deposit on the DetId against eloss_keV")
    for name, rr in (("own sim hits: steps of the same Geant4 id", ratio_own),
                     ("secondary and orphan sim hits: the other Geant4 track of its type whose deposit on the DetId is closest",
                      ratio_sec)):
        if rr:
            R = np.array(rr)
            P(f"  {name}: n {len(R)}, median ratio {np.median(R):.4f}, within 1 %: {np.mean(abs(R - 1) < 0.01):.3f}, "
              f"within 10 %: {np.mean(abs(R - 1) < 0.1):.3f}")
    for k, v in sec_match.most_common():
        P(f"  {v:6d}  {k}")
print(open(outp + "-summary.txt").read())
