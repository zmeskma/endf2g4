#!/usr/bin/env python3
"""Find unphysical (placeholder) emission spectra in ENDF-6 charged-particle evaluations.

An energy-angle table (MF6, LAW 1) at incident energy E is flagged as
unphysical when its mean outgoing energy is below 1 % of the energy available
in the reaction, E_cm + QI, while E_cm + QI > 1 MeV. Such tables are placeholders
(e.g. the flat 0-1.35 keV spectra found in many TENDL-2019 alpha files).

For every evaluation the script reports which fraction of the production of
the chosen particle (default: neutrons; sum over MTs of sigma*y) between 1 and
20 MeV comes from flagged tables. Geant4 interpolates between the tables that bracket E, so a flagged
table also spoils the energies up to the next table.

usage:
  python3 survey_spectra.py [--particle n|p|d|t|h|a|g] [--only-in G4_PROJECTILE_DIR]
                            [-n NPROC] LIB_DIR [LIB_DIR ...]

  --particle  outgoing particle to check (default n). For photons (g) a table is
              flagged when its mean energy is below 10 keV (an empty placeholder).

  --only-in   restrict the survey to isotopes present in a G4TENDL projectile
              directory, e.g. .../G4TENDL1.4/Alpha
"""
from __future__ import annotations

import argparse
import functools
import os
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import endf      # noqa: E402
import validate  # noqa: E402

EGRID = [1e6 + 0.5e6 * k for k in range(39)]   # 1 .. 20 MeV
EXTS = (".tendl", ".endf", ".dat", ".txt", ".gz")
PARTICLES = {"n": 1, "p": 1001, "d": 1002, "t": 1003, "h": 2003, "a": 2004, "g": 0}


def flagged(ent, lep, e, awr, awi, q, photon=False):
    avail = e * awr / (awr + awi) + q
    if avail < 1e6:
        return False
    s0, s1 = validate.table_moments(ent["rows"], ent["nd"], lep)
    mean = s1 / s0 if s0 > 0 else 0.0
    if photon:
        # heavy nuclei legitimately emit many ~0.1 MeV photons, so the relative
        # test does not work; no nuclear photon spectrum has a mean below 10 keV
        return mean < 1e4
    return mean < 0.01 * avail


def analyse(fn, zap=1):
    try:
        ev = endf.read_evaluation(fn)
    except Exception as exc:  # noqa: BLE001
        return fn, None, None, str(exc)
    comps = []
    for mt, m in ev.mf6.items():
        if mt not in ev.xs or mt in (2, 3):
            continue
        q = ev.xs[mt].c2 if mt != 5 else 0.0   # QI: Q of the lowest final state
        for p in m.products:
            if int(round(p.zap)) != zap or p.law != 1:
                continue
            ents = p.data["ents"]
            flags = [flagged(x, p.data["lep"], x["e"], ev.awr, ev.awi, q, zap == 0)
                     for x in ents]
            comps.append((mt, ev.xs[mt], p.yld, [x["e"] for x in ents], flags))
    res = []
    for e in EGRID:
        tot = bad = 0.0
        for _mt, sig, y, es, flags in comps:
            v = sig(e) * y(e)
            if v <= 0:
                continue
            tot += v
            if len(es) == 1:
                w = float(flags[0])
            else:
                i = max(0, min(len(es) - 2, sum(1 for x in es if x <= e) - 1))
                t = min(1.0, max(0.0, (e - es[i]) / (es[i + 1] - es[i])))
                w = (1 - t) * flags[i] + t * flags[i + 1]
            bad += v * w
        res.append((e, tot, bad))
    mts = sorted({c[0] for c in comps if any(c[4])})
    return fn, (ev.Z, ev.A, ev.liso), res, mts


def wanted_isotopes(g4dir):
    names = os.listdir(os.path.join(g4dir, "Inelastic", "CrossSection"))
    out = set()
    for n in names:
        z, a, *_ = n.split("_")
        m = 0
        if "m" in a:
            a, m = a.split("m")
        out.add((int(z), int(a), int(m)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("libs", nargs="+", help="directories with ENDF-6 files")
    ap.add_argument("--particle", choices=sorted(PARTICLES), default="n",
                    help="outgoing particle (default n)")
    ap.add_argument("--only-in", help="G4TENDL projectile directory (e.g. G4TENDL1.4/Alpha)")
    ap.add_argument("-n", type=int, default=os.cpu_count() or 4, help="parallel processes")
    ap.add_argument("--top", type=int, default=30, help="rows to list per library")
    args = ap.parse_args()
    keep = wanted_isotopes(args.only_in) if args.only_in else None
    for lib in args.libs:
        files = sorted(str(p) for p in Path(lib).iterdir() if p.suffix in EXTS)
        with Pool(args.n) as pool:
            out = pool.map(functools.partial(analyse, zap=PARTICLES[args.particle]), files)
        rows, errors = [], []
        for fn, iso, res, mts in out:
            if res is None:
                errors.append((fn, mts))
                continue
            if keep is not None and iso not in keep:
                continue
            frac = [(e, b / t) for e, t, b in res if t > 0]
            worst = max((f for _, f in frac), default=0.0)
            above = [e for e, f in frac if f > 0.1]
            tot = sum(t for _, t, _ in res)
            avg = sum(b for _, _, b in res) / tot if tot else 0.0
            rows.append((avg, worst, os.path.basename(fn), above, mts))
        rows.sort(reverse=True)
        naff = sum(1 for r in rows if r[1] > 0.1)
        print(f"===== {lib}: {len(rows)} evaluations, particle {args.particle}")
        print(f"  with > 10 % of the production from flagged spectra at some "
              f"E in 1-20 MeV: {naff}")
        for thr in (0.01, 0.05, 0.2):
            k = sum(1 for r in rows if r[0] > thr)
            print(f"  with > {thr:.0%} of the whole 1-20 MeV production from flagged spectra: {k}")
        print(f"  {'file':26s} {'avg':>6s} {'max':>6s}  {'E [MeV] where > 10 %':22s} MTs")
        for avg, worst, fn, above, mts in rows[:args.top]:
            if worst <= 0.1:
                break
            rng = f"{above[0] / 1e6:.1f}-{above[-1] / 1e6:.1f}" if above else "-"
            print(f"  {fn:26s} {avg:6.2f} {worst:6.2f}  {rng:22s} {mts}")
        print("  (avg: fraction of the 1-20 MeV production; max: worst single energy)")
        for fn, msg in errors:
            print(f"  could not read {fn}: {msg}")


if __name__ == "__main__":
    main()
