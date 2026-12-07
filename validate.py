#!/usr/bin/env python3
"""Checks for files written by endf2g4.

  validate.py prod  ENDF_FILE  ISOTOPE_DIR_OR_ROOT
      Production cross section  sum_MT sigma*y  and energy flow
      sum_MT sigma*y*<E'>  of every outgoing particle, recomputed from the
      ENDF file and from the Geant4 files (all channels of the isotope).

  validate.py ref   G4_FILE_NEW  G4_FILE_REFERENCE
      Compare two lumped F02 files (e.g. endf2g4 --mode lump against
      G4TENDL1.4): cross section, yields and mean energies per product.

The ENDF side is evaluated directly from the ENDF tables (no code shared with
the converter's merging), the Geant4 side with g4read, which mirrors the
Geant4 C++ readers.
"""
from __future__ import annotations

import sys
from bisect import bisect_right
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import endf      # noqa: E402
import g4read    # noqa: E402
from endf2g4 import ELEMENTS, PROJECTILES, COMPFS, NOT_REACTIONS  # noqa: E402


def vec(v):
    """g4read vector -> endf.Tab1 (same interpolation semantics)."""
    xs = [x for x, _ in v["xy"]]
    ys = [y for _, y in v["xy"]]
    nbt = [a for a, _ in v["interp"]]
    intp = [b for _, b in v["interp"]]
    return endf.Tab1(xs, ys, nbt, intp)


def pts_tab(pts):
    return endf.Tab1([x for x, _ in pts], [y for _, y in pts], [len(pts)], [2])


def table_moments(rows, nd, lep):
    """(integral, integral of E') of one LAW 1 table (rows: [E', b0, ...])."""
    s0 = s1 = 0.0
    for r in rows[:nd]:
        s0 += r[1]
        s1 += r[0] * r[1]
    c = rows[nd:]
    for k in range(len(c) - 1):
        a, b = c[k][0], c[k + 1][0]
        if lep == 1:
            f = c[k][1]
            s0 += f * (b - a)
            s1 += f * 0.5 * (b * b - a * a)
        else:
            fa, fb = c[k][1], c[k + 1][1]
            s0 += 0.5 * (fa + fb) * (b - a)
            # integral of E*f(E) for linear f
            s1 += (b - a) * (fa * (2 * a + b) + fb * (a + 2 * b)) / 6.0
    return s0, s1


def mean_energy_law1(es, means, e):
    """Mean energy at e, linear in E_in between tables (clamped at the ends)."""
    if e <= es[0]:
        return means[0]
    if e >= es[-1]:
        return means[-1]
    i = bisect_right(es, e) - 1
    if es[i] == e:
        return means[i]
    t = (e - es[i]) / (es[i + 1] - es[i])
    return (1 - t) * means[i] + t * means[i + 1]


# --------------------------------------------------------------------------- #
# ENDF side
# --------------------------------------------------------------------------- #
def endf_contributions(ev, mts):
    """list of (mt, sigma Tab1, zap, yield Tab1, (es, means) or None)."""
    out = []
    for mt in mts:
        m = ev.mf6.get(mt)
        if m is None:
            continue
        for p in m.products:
            em = None
            if p.law == 1:
                es, means = [], []
                for ent in p.data["ents"]:
                    rows = [list(r) for r in ent["rows"]]
                    for r in rows[:ent["nd"]]:      # primary photons
                        if r[0] < 0:
                            r[0] = -r[0] + m.awr / (m.awr + ev.awi) * ent["e"]
                    s0, s1 = table_moments(rows, ent["nd"], p.data["lep"])
                    es.append(ent["e"])
                    means.append(s1 / s0 if s0 > 0 else 0.0)
                em = (es, means)
            out.append((mt, ev.xs[mt], int(round(p.zap)), p.yld, em))
    return out


# --------------------------------------------------------------------------- #
# Geant4 side
# --------------------------------------------------------------------------- #
def g4_contributions(inel: Path, fname: str):
    """list of (channel, sigma Tab1, zap, yield Tab1, (es, means) or None)."""
    out = []
    for f in range(1, 37):
        path = inel / f"F{f:02d}" / (fname + ".z")
        if not path.exists():
            continue
        if f in COMPFS:
            fs = g4read.read_compfs(path)
            xs = {r["sfType"]: pts_tab(r["xs"]) for r in fs["records"] if r["type"] == 3}
            recs = [(f"F{f:02d}/MT{r['sfType']}", xs[r["sfType"]], r)
                    for r in fs["records"] if r["type"] == 6]
        else:
            fs = g4read.read_fs(path)
            sig = [pts_tab(r["xs"]) for r in fs["records"] if r["type"] == 3][0]
            recs = [(f"F{f:02d}", sig, r) for r in fs["records"] if r["type"] == 6]
        for name, sig, r in recs:
            for p in r["products"]:
                em = None
                if p["law"] == 1:
                    d = p["dist"]
                    es, means = [], []
                    for ent in d["ents"]:
                        s0, s1 = table_moments(ent["rows"], ent["nd"], d["lep"])
                        es.append(ent["e"])
                        means.append(s1 / s0 if s0 > 0 else 0.0)
                    em = (es, means)
                out.append((name, sig, int(round(p["zap"])), vec(p["yield"]), em))
    return out


def production(contribs, zap, e):
    s = flow = 0.0
    flow_ok = True
    for _, sig, z, y, em in contribs:
        if z != zap:
            continue
        v = sig(e) * y(e)
        s += v
        if em is None:
            flow_ok = False
        elif v:
            flow += v * mean_energy_law1(em[0], em[1], e)
    return s, (flow if flow_ok else None)


def cmd_prod(endf_file, root):
    ev = endf.read_evaluation(endf_file)
    fname = f"{ev.Z}_{ev.A}{'m%d' % ev.liso if ev.liso else ''}_{ELEMENTS[ev.Z - 1]}"
    root = Path(root)
    inel = root / PROJECTILES[ev.nsub] / "Inelastic"
    if not inel.exists():
        inel = root
    g4 = g4_contributions(inel, fname)
    written = set()
    levels = {m for f, (s, lv) in COMPFS.items() for m in lv if m in ev.xs}
    summaries = {s for f, (s, lv) in COMPFS.items() if any(m in ev.xs for m in lv)}
    mts = [mt for mt in ev.xs if (mt not in NOT_REACTIONS or mt in levels)
           and mt not in summaries and mt < 850]
    en = endf_contributions(ev, mts)
    zaps = sorted({c[2] for c in en} | {c[2] for c in g4}, key=lambda z: (z == 0, z))
    tot = ev.xs.get(3)
    grid = sorted({x for x in (tot.x if tot else ev.xs[mts[0]].x) if x > 0})
    egrid = [e for e in grid if tot is None or tot(e) > 1e-6 * max(tot.y)]
    egrid = egrid[:: max(1, len(egrid) // 12)]
    print(f"{fname}: production cross sections [b] and mean energies [MeV] "
          f"(ENDF / Geant4 files)")
    worst = 0.0
    for z in zaps:
        rows = []
        for e in egrid:
            a, fa = production(en, z, e)
            b, fb = production(g4, z, e)
            if a == 0 and b == 0:
                continue
            rel = abs(a - b) / max(abs(a), 1e-30)
            if a > 1e-4 * (tot(e) if tot else 1):
                worst = max(worst, rel)
            ma = fa / a / 1e6 if (fa is not None and a) else float("nan")
            mb = fb / b / 1e6 if (fb is not None and b) else float("nan")
            rows.append(f"    E={e / 1e6:7.2f} MeV  sigma*y {a:11.4e} {b:11.4e} "
                        f"({rel:8.1e})   <E'> {ma:8.4f} {mb:8.4f}")
        if rows:
            print(f"  ZAP {z}")
            print("\n".join(rows))
    print(f"worst relative deviation of production cross sections (> 1e-4 of total): "
          f"{worst:.2e}")
    return worst


def cmd_ref(new, ref):
    a = g4read.read_fs(new)
    b = g4read.read_fs(ref)
    xa = [r for r in a["records"] if r["type"] == 3][0]["xs"]
    xb = [r for r in b["records"] if r["type"] == 3][0]["xs"]
    ta, tb = pts_tab(xa), pts_tab(xb)
    dx = max(abs(ta(x) - y) / y for x, y in xb if y > 1e-6)
    print(f"cross section: {len(xa)} / {len(xb)} points, max rel. deviation {dx:.2e}")
    pa = {(int(round(p["zap"])), p["lip"]): p for r in a["records"] if r["type"] == 6
          for p in r["products"]}
    pb = {(int(round(p["zap"])), p["lip"]): p for r in b["records"] if r["type"] == 6
          for p in r["products"]}
    print(f"products: {len(pa)} / {len(pb)}, only new: {sorted(set(pa) - set(pb))}, "
          f"only ref: {sorted(set(pb) - set(pa))}")
    print(f"{'ZAP':>6} {'LIP':>3} {'max yield':>10} {'yield dev':>10} "
          f"{'<E> dev':>9}  (at ref. grid points with yield > 1% of max)")
    for k in sorted(set(pa) & set(pb), key=lambda k: (k[0] == 0, k)):
        ya, yb = vec(pa[k]["yield"]), vec(pb[k]["yield"])
        ymax = max(y for _, y in pb[k]["yield"]["xy"])
        pts = [(x, y) for x, y in pb[k]["yield"]["xy"] if y > 0.01 * ymax]
        dy = max((abs(ya(x) - y) / y for x, y in pts), default=0.0)
        ma = [(e["e"], table_moments(e["rows"], e["nd"], pa[k]["dist"]["lep"]))
              for e in pa[k]["dist"]["ents"]]
        mb = [(e["e"], table_moments(e["rows"], e["nd"], pb[k]["dist"]["lep"]))
              for e in pb[k]["dist"]["ents"]]
        ea = ([e for e, _ in ma], [s1 / s0 if s0 else 0 for _, (s0, s1) in ma])
        dm = 0.0
        for e, (s0, s1) in mb:
            if s0 <= 0 or yb(e) < 0.01 * ymax:
                continue
            m_ref = s1 / s0
            m_new = mean_energy_law1(ea[0], ea[1], e)
            if m_ref > 0:
                dm = max(dm, abs(m_new - m_ref) / m_ref)
        print(f"{k[0]:6d} {k[1]:3d} {ymax:10.4g} {dy:10.2e} {dm:9.2e}")


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "prod":
        cmd_prod(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 4 and sys.argv[1] == "ref":
        cmd_ref(sys.argv[2], sys.argv[3])
    else:
        print(__doc__)
        sys.exit(2)
