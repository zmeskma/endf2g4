#!/usr/bin/env python3
"""endf2g4 - convert ENDF-6 incident charged-particle evaluations (TENDL, JENDL,
ENDF/B, ...) into the G4ParticleHP data format used by G4TENDL1.4.

Output layout (identical to G4TENDL1.4, one tree per projectile):

    OUT/<Proton|Deuteron|Triton|He3|Alpha>/Inelastic/CrossSection/Z_A[mM]_Name.z
    OUT/<...>/Inelastic/Fxx/Z_A[mM]_Name.z

Two ways of building the final-state (Fxx) files are offered:

  --mode split (default)
      Every reaction MT goes to its own Geant4 channel directory (F01 = MT 4 /
      50-91, F23..F27 = MT 103..107 / 600-849, F04 = MT 16, ... , F02 = MT 5).
      MF3/MF6 data are transcribed as they are.  MTs that have no Geant4
      channel (e.g. MT 102) are merged ("lumped") into F02 together with MT 5.
      This is how G4TENDL1.4 stores its ENDF/B-VIII.0 and JENDL/DEU-2020 files,
      and it is the only way to use evaluations with discrete levels (LAW 2).
      The TENDL-2019 part of G4TENDL1.4 is the MT 5 of the TENDL-2019 "s0"
      files (lib/endfs0/*-s0.tendl) transcribed this way.

  --mode lump
      All reactions are merged into a single MT=5-like channel (F02) with one
      LAW 1 product per (ZAP, LIP), sigma = sum of the merged MTs.  Reactions
      that cannot be merged (LAW != 1) fall back to their own channel.

See README.md for the details, the conventions and the caveats.
"""
from __future__ import annotations

import argparse
import glob
import os
import sys
import zlib
from bisect import bisect_right
from collections import Counter, OrderedDict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import endf  # noqa: E402

# --------------------------------------------------------------------------- #
# Geant4 conventions
# --------------------------------------------------------------------------- #
# G4ParticleHPNames::theString (Geant4 11.4) - the spelling is Geant4's own.
ELEMENTS = [
    "Hydrogen", "Helium", "Lithium", "Berylium", "Boron", "Carbon",
    "Nitrogen", "Oxygen", "Fluorine", "Neon", "Sodium", "Magnesium",
    "Aluminum", "Silicon", "Phosphorous", "Sulfur", "Chlorine", "Argon",
    "Potassium", "Calcium", "Scandium", "Titanium", "Vanadium", "Chromium",
    "Manganese", "Iron", "Cobalt", "Nickel", "Copper", "Zinc",
    "Gallium", "Germanium", "Arsenic", "Selenium", "Bromine", "Krypton",
    "Rubidium", "Strontium", "Yttrium", "Zirconium", "Niobium", "Molybdenum",
    "Technetium", "Ruthenium", "Rhodium", "Palladium", "Silver", "Cadmium",
    "Indium", "Tin", "Antimony", "Tellurium", "Iodine", "Xenon",
    "Cesium", "Barium", "Lanthanum", "Cerium", "Praseodymium", "Neodymium",
    "Promethium", "Samarium", "Europium", "Gadolinium", "Terbium", "Dysprosium",
    "Holmium", "Erbium", "Thulium", "Ytterbium", "Lutetium", "Hafnium",
    "Tantalum", "Tungsten", "Rhenium", "Osmium", "Iridium", "Platinium",
    "Gold", "Mercury", "Thallium", "Lead", "Bismuth", "Polonium",
    "Astatine", "Radon", "Francium", "Radium", "Actinium", "Thorium",
    "Protactinium", "Uranium", "Neptunium", "Plutonium", "Americium", "Curium",
    "Berkelium", "Californium", "Einsteinium", "Fermium"]

# ENDF NSUB of the incident particle -> G4TENDL sub-directory
PROJECTILES = {10010: "Proton", 10020: "Deuteron", 10030: "Triton",
               20030: "He3", 20040: "Alpha"}

# Channels read by G4ParticleHPInelasticCompFS (G4ParticleHP{N,P,D,T,He3,A}InelasticFS):
# F index -> (summary MT, MTs of the discrete levels + continuum)
COMPFS = {1: (4, range(50, 92)), 23: (103, range(600, 650)), 24: (104, range(650, 700)),
          25: (105, range(700, 750)), 26: (106, range(750, 800)), 27: (107, range(800, 850))}
# Channels read by G4ParticleHPInelasticBaseFS: MT -> F index
# (G4ParticleHPInelastic::BuildPhysicsTable, particleHP format guide 1.3)
BASEFS = {11: 3, 16: 4, 17: 5, 22: 6, 23: 7, 24: 8, 25: 9, 28: 10, 29: 11, 30: 12,
          32: 13, 33: 14, 34: 15, 35: 16, 36: 17, 37: 18, 41: 19, 42: 20, 44: 21, 45: 22,
          108: 28, 109: 29, 111: 30, 112: 31, 113: 32, 114: 33, 115: 34, 116: 35, 117: 36}
LUMP_F = 2  # F02: G4ParticleHPNXInelasticFS, MT 5 "anything"

# Particle emitted in the level channels of the CompFS directories
COMPFS_EJECTILE = {1: "n", 23: "p", 24: "d", 25: "t", 26: "h", 27: "a"}
# ENDF MT of the reaction emitting the two particles b and c (sorted labels).  With
# the level MTs it gives the particle separation energy of the residual of (x,b):
#   S_c = Q(ground-state level of (x,b)) - Q(x,b+c)
PAIR_MT = {("n", "n"): 16, ("n", "p"): 28, ("d", "n"): 32, ("n", "t"): 33, ("h", "n"): 34,
           ("a", "n"): 22, ("p", "p"): 111, ("d", "p"): 115, ("p", "t"): 116,
           ("a", "p"): 112, ("a", "d"): 117, ("a", "a"): 108}

MT_TO_F = {5: LUMP_F}
MT_TO_F.update(BASEFS)
for _f, (_s, _lv) in COMPFS.items():
    MT_TO_F[_s] = _f
    for _m in _lv:
        MT_TO_F[_m] = _f

# MTs that are sums of other MTs or not reactions: never written as a reaction
NOT_REACTIONS = {1, 2, 3, 10, 27, 101, 151} | set(range(201, 208)) | set(range(208, 600))


def channel_dir(f):
    return f"F{f:02d}"


# --------------------------------------------------------------------------- #
# Formatting
# --------------------------------------------------------------------------- #
def fmt(x) -> str:
    if isinstance(x, int):
        return str(x)
    if x == 0.0:
        return "0"
    return f"{x:.9g}"


class Writer:
    """Accumulates whitespace separated tokens; Geant4 reads the files with >>."""

    def __init__(self):
        self.out = []

    def line(self, *vals):
        self.out.append(" ".join(fmt(v) for v in vals))

    def pairs(self, pts, per_line=3):
        for k in range(0, len(pts), per_line):
            self.out.append(" ".join(f"{fmt(x)} {fmt(y)}" for x, y in pts[k:k + per_line]))

    def interp(self, nbt, intp):
        self.line(len(nbt))
        self.line(*[v for pair in zip(nbt, intp) for v in pair])

    def vector(self, pts, nbt=None, intp=None):
        """G4ParticleHPVector::Init(stream): NP, NR, (NBT INT)..., x y ..."""
        if nbt is None:
            nbt, intp = [len(pts)], [2]
        self.line(len(pts))
        self.interp(nbt, intp)
        self.pairs(pts)

    def text(self):
        return "\n".join(self.out) + "\n"


def write_z(path: Path, text: str, dry=False):
    if dry:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(zlib.compress(text.encode("ascii"), 9))


# --------------------------------------------------------------------------- #
# Tabulated-function helpers
# --------------------------------------------------------------------------- #
def tab_points(t: endf.Tab1):
    return list(zip(t.x, t.y))


def union_grid(tabs, lo=None, hi=None):
    """Sorted union of the x-values of several Tab1 and the set of jump points."""
    xs, jumps = set(), set()
    for t in tabs:
        xs.update(t.x)
        for a, b in zip(t.x, t.x[1:]):
            if a == b:
                jumps.add(a)
    xs = sorted(x for x in xs if (lo is None or x >= lo) and (hi is None or x <= hi))
    return xs, jumps


def sample(func, xs, jumps):
    """Tabulate func(e, side) on xs, with left and right values at jump points."""
    pts = []
    for x in xs:
        if x in jumps:
            pts.append((x, func(x, "left")))
            pts.append((x, func(x, "right")))
        else:
            pts.append((x, func(x, "right")))
    return pts


def sum_tabs(tabs):
    xs, jumps = union_grid(tabs)
    return sample(lambda e, s: sum(t(e, s) for t in tabs), xs, jumps)


def trim_zeros(pts):
    """Drop leading/trailing zero points, keeping one zero at each end."""
    i, j = 0, len(pts)
    while i + 1 < j and pts[i + 1][1] == 0.0:
        i += 1
    while j - 1 > i + 1 and pts[j - 2][1] == 0.0:
        j -= 1
    return pts[i:j]


def g4_xs_points(pts):
    """Cross-section points as written by G4TENDL: start with a zero value."""
    pts = [(x, max(y, 0.0)) for x, y in pts]
    pts = trim_zeros(pts)
    if pts and pts[0][1] > 1e-30:
        pts.insert(0, (0.5 * pts[0][0], 0.0))
    return pts


# --------------------------------------------------------------------------- #
# LAW 1 tables: internal representation used for merging
# --------------------------------------------------------------------------- #
def primary_photon(ep, e_in, awr, awi):
    """ENDF: a negative discrete E' denotes a primary photon,
    E_gamma = |E'| + AWR/(AWR+AWI) * E_in."""
    return -ep + awr / (awr + awi) * e_in if ep < 0 else ep


def to_abs(params, lang):
    """LANG=1: Legendre b_l (already absolute).  LANG=2: (f, r) -> (f, f*r)."""
    if lang == 2:
        return [params[0], params[0] * params[1]] if len(params) > 1 else [params[0], 0.0]
    return list(params)


def from_abs(params, lang):
    if lang == 2:
        f = params[0]
        r = params[1] / f if (f > 0.0 and len(params) > 1) else 0.0
        return [f, r]
    return list(params)


def add_scaled(acc, p, c):
    if len(acc) < len(p):
        acc.extend([0.0] * (len(p) - len(acc)))
    for i, v in enumerate(p):
        acc[i] += c * v


class Table:
    """One LAW 1 outgoing distribution: discrete lines + histogram continuum.

    lines : {E' : [absolute angular parameters]}
    edges : continuum bin edges, vals[k] holds the parameters on [edges[k], edges[k+1])
    """
    __slots__ = ("lines", "edges", "vals")

    def __init__(self, lines=None, edges=None, vals=None):
        self.lines = lines if lines is not None else {}
        self.edges = edges if edges is not None else []
        self.vals = vals if vals is not None else []

    def integral(self):
        s = sum(p[0] for p in self.lines.values())
        e = self.edges
        for k, v in enumerate(self.vals):
            s += v[0] * (e[k + 1] - e[k])
        return s

    def scaled(self, c):
        return Table({k: [c * v for v in p] for k, p in self.lines.items()},
                     list(self.edges), [[c * v for v in p] for p in self.vals])

    @staticmethod
    def from_endf(ent, lang, lep, e_in, awr, awi):
        nd = ent["nd"]
        rows = ent["rows"]
        lines = {}
        for r in rows[:nd]:
            ep = primary_photon(r[0], e_in, awr, awi)
            acc = lines.setdefault(ep, [])
            add_scaled(acc, to_abs(r[1:], lang), 1.0)
        cont = rows[nd:]
        edges, vals = [], []
        if len(cont) >= 2:
            edges = [r[0] for r in cont]
            if lep == 1:
                vals = [to_abs(cont[k][1:], lang) for k in range(len(cont) - 1)]
            else:  # lin-lin -> histogram with the exact bin integral
                vals = []
                for k in range(len(cont) - 1):
                    a, b = to_abs(cont[k][1:], lang), to_abs(cont[k + 1][1:], lang)
                    vals.append([0.5 * (x + y) for x, y in zip(a, b)])
        return Table(lines, edges, vals)


def combine(terms):
    """Linear combination sum(c * T) of Tables on the union of their bin edges."""
    terms = [(c, t) for c, t in terms if c != 0.0]
    if len(terms) == 1 and terms[0][0] == 1.0:
        return terms[0][1]
    lines = {}
    for c, t in terms:
        for ep, p in t.lines.items():
            add_scaled(lines.setdefault(ep, []), p, c)
    edges = sorted({x for _, t in terms for x in t.edges})
    vals = [[] for _ in range(max(len(edges) - 1, 0))]
    for c, t in terms:
        te = t.edges
        if len(te) < 2:
            continue
        k = 0
        for j in range(len(edges) - 1):
            u = edges[j]
            if u < te[0] or u >= te[-1]:
                continue
            while te[k + 1] <= u:
                k += 1
            add_scaled(vals[j], t.vals[k], c)
    vals = [v if v else [0.0] for v in vals]
    return Table(lines, edges, vals)


class Component:
    """One MF6 LAW 1 product of one reaction MT, seen as a function of E_in."""

    def __init__(self, ev, mt, prod, log):
        self.mt = mt
        self.sig = ev.xs[mt]
        self.prod = prod
        d = prod.data
        self.lang, self.lep = d["lang"], d["lep"]
        self.es = [ent["e"] for ent in d["ents"]]
        self.nbt, self.intp = d["nbt"], d["int"]
        if any(i not in (1, 2) for i in self.intp):
            log.warn(f"MT{mt} ZAP={prod.zap:g}: E_in interpolation {sorted(set(self.intp))} "
                     f"treated as lin-lin")
        awr = ev.mf6[mt].awr
        self.tables = [Table.from_endf(ent, self.lang, self.lep, ent["e"], awr, ev.awi)
                       for ent in d["ents"]]
        self._cache = {}

    def weight(self, e, side="right"):
        return self.sig(e, side) * self.prod.yld(e, side)

    def table_at(self, e):
        """Normalised distribution at incident energy e (None if empty)."""
        if e in self._cache:
            return self._cache[e]
        es = self.es
        if e <= es[0]:
            t = self.tables[0]
        elif e >= es[-1]:
            t = self.tables[-1]
        else:
            i = bisect_right(es, e) - 1
            if es[i] == e:
                t = self.tables[i]
            else:
                law = endf.law_of_interval(self.nbt, self.intp, i)
                if law == 1:
                    t = self.tables[i]
                else:
                    w = (e - es[i]) / (es[i + 1] - es[i])
                    t = combine([(1.0 - w, self.tables[i]), (w, self.tables[i + 1])])
        norm = t.integral()
        t = t.scaled(1.0 / norm) if norm > 0.0 else None
        self._cache[e] = t
        return t


class LumpError(Exception):
    pass


def product_key(p):
    return (int(round(p.zap)), p.lip)


def key_order(k):
    zap, lip = k
    return (zap == 0, zap, lip)


# --------------------------------------------------------------------------- #
# Writing of product records
# --------------------------------------------------------------------------- #
def write_law1_table(w: Writer, e_in, table: Table, lang):
    """One G4ParticleHPContAngularPar block: E NEP ND NPAR, then the rows."""
    lines = sorted(table.lines.items(), key=lambda kv: -kv[0])  # Geant4: high E' first
    npar = max([len(p) for _, p in lines] + [len(p) for p in table.vals] + [1])
    if lang == 2:
        npar = 2
    rows = []
    for ep, p in lines:
        rows.append([ep] + (from_abs(p, lang) + [0.0] * npar)[:npar])
    if table.edges:
        for k, p in enumerate(table.vals):
            rows.append([table.edges[k]] + (from_abs(p, lang) + [0.0] * npar)[:npar])
        rows.append([table.edges[-1]] + [0.0] * npar)
    w.line(e_in, len(rows), len(lines), npar)
    for r in rows:
        w.line(*r)


def write_product_lumped(w: Writer, key, awp, lang, ytab, tables, za_target):
    zap, lip = key
    w.line(float(zap), awp, lip, 1)
    w.line(0.0, 0.0)                       # QM, QI: 0 as in G4TENDL1.4
    w.vector(ytab)
    w.line(int(round(za_target)), lang, 1, len(tables))
    w.interp([len(tables)], [2])
    for e_in, t in tables:
        write_law1_table(w, e_in, t, lang)


def write_product_endf(w: Writer, p, qm, qi, ev, awr, log, mt):
    """Transcribe one ENDF MF6 product (G4ParticleHPProduct::Init)."""
    w.line(p.zap, p.awp, p.lip, p.law)
    w.line(qm, qi)
    w.vector(tab_points(p.yld), p.yld.nbt, p.yld.intp)
    d = p.data
    if p.law == 1:
        w.line(int(round(ev.za)), d["lang"], d["lep"], len(d["ents"]))
        w.interp(d["nbt"], d["int"])
        for ent in d["ents"]:
            nd = ent["nd"]
            disc = [[primary_photon(r[0], ent["e"], awr, ev.awi)] + list(r[1:])
                    for r in ent["rows"][:nd]]
            disc.sort(key=lambda r: -r[0])
            rows = disc + [list(r) for r in ent["rows"][nd:]]
            w.line(ent["e"], len(rows), nd, ent["na"] + 1)
            for r in rows:
                w.line(*r)
    elif p.law == 2:
        w.line(len(d["ents"]))
        w.interp(d["nbt"], d["int"])
        for ent in d["ents"]:
            w.line(ent["e"], ent["lang"], ent["nl"])
            if ent["vals"]:
                w.line(*ent["vals"])
    elif p.law == 6:
        w.line(d["apsx"], d["npsx"])
    elif p.law == 7:
        w.line(len(d["ents"]))
        w.interp(d["nbt"], d["int"])
        for ent in d["ents"]:
            w.line(ent["e"], len(ent["mus"]))
            w.interp(ent["nbt"], ent["int"])
            for mu, t in ent["mus"]:
                w.line(mu)
                w.vector(tab_points(t), t.nbt, t.intp)
    elif p.law in (0, 3, 4):
        pass
    else:  # pragma: no cover - filtered by the caller
        raise ValueError(f"LAW {p.law} cannot be written")


def writable_products(m: endf.MF6, log, mt):
    out = []
    for p in m.products:
        if p.law == 5:
            log.warn(f"MT{mt} ZAP={p.zap:g}: LAW 5 (charged-particle elastic) is not supported "
                     f"by Geant4, product skipped")
            continue
        if p.law == 1 and p.data["lang"] not in (1, 2) and not 10 < p.data["lang"] < 16:
            log.warn(f"MT{mt} ZAP={p.zap:g}: LANG={p.data['lang']} unsupported, product skipped")
            continue
        out.append(p)
    return out


def write_level_gamma(w: Writer, ev, qm, qi, e_first, e_last, e_x):
    """Synthetic LAW 1 photon product: one line of energy e_x with yield 1
    (de-excitation of the residual level straight to the ground state)."""
    w.line(0.0, 0.0, 0, 1)
    w.line(qm, qi)
    w.vector([(e_first, 1.0), (e_last, 1.0)])
    w.line(int(round(ev.za)), 1, 1, 2)
    w.interp([2], [2])
    for e in (e_first, e_last):
        w.line(e, 1, 1, 1)
        w.line(e_x, 1.0)


# --------------------------------------------------------------------------- #
# Logging
# --------------------------------------------------------------------------- #
class Log:
    def __init__(self, stream, verbose=True):
        self.stream = stream
        self.verbose = verbose
        self.nwarn = 0

    def info(self, msg):
        if self.verbose:
            print(msg, file=self.stream)

    def warn(self, msg):
        self.nwarn += 1
        print("  WARNING: " + msg, file=self.stream)


# --------------------------------------------------------------------------- #
# Converter
# --------------------------------------------------------------------------- #
class Converter:
    def __init__(self, ev: endf.Evaluation, mode="split", level_gammas=True, log=None):
        self.ev = ev
        self.mode = mode
        self.level_gammas = level_gammas
        self.log = log or Log(sys.stdout)
        self.files = OrderedDict()       # relative path -> text
        self.written_mts = set()
        self.dropped_mts = set()
        self.channel_xs = {}             # F index -> channel cross section points

        if ev.nsub not in PROJECTILES:
            raise ValueError(f"NSUB={ev.nsub}: not an incident p, d, t, He3 or alpha sub-library")
        self.particle = PROJECTILES[ev.nsub]
        Z, A, M = ev.Z, ev.A, ev.liso
        if not 1 <= Z <= 100:
            raise ValueError(f"Z={Z}: Geant4 has no element name for it")
        self.fname = f"{Z}_{A}{'m%d' % M if M > 0 else ''}_{ELEMENTS[Z - 1]}"

    # ---------------------------------------------------------------- MT sets
    def reaction_mts(self):
        ev = self.ev
        level_mts = set()
        summaries_with_levels = set()
        for f, (summ, lv) in COMPFS.items():
            present = [m for m in lv if m in ev.xs]
            if present:
                level_mts.update(present)
                summaries_with_levels.add(summ)
        out = []
        for mt in sorted(ev.xs):
            if mt in summaries_with_levels:
                continue
            if mt in NOT_REACTIONS and mt not in level_mts and not 152 <= mt <= 200:
                continue
            if mt >= 850:
                self.log.warn(f"MT{mt} ignored (no Geant4 channel)")
                continue
            if ev.xs[mt].is_zero():
                continue
            out.append(mt)
        for mt in (18, 19, 20, 21, 38):
            if mt in out:
                self.log.warn(f"MT{mt} (fission) has no Geant4 inelastic channel, dropped")
                out.remove(mt)
                self.dropped_mts.add(mt)
        return out

    def lumpable(self, mt):
        m = self.ev.mf6.get(mt)
        if m is None:
            return False, "no MF6"
        for p in m.products:
            if p.law != 1:
                return False, f"LAW {p.law}"
            if p.data["lang"] not in (1, 2):
                return False, f"LANG {p.data['lang']}"
        return True, ""

    # ------------------------------------------------------------ lumping
    def lump(self, mts, sig_ch_pts):
        """Merge the MF6 products of `mts` into one list of LAW 1 products."""
        ev = self.ev
        comps = OrderedDict()
        for mt in mts:
            for p in ev.mf6[mt].products:
                comps.setdefault(product_key(p), []).append((mt, p))
        sig_ch = endf.Tab1([x for x, _ in sig_ch_pts], [y for _, y in sig_ch_pts],
                           [len(sig_ch_pts)], [2])
        products = []
        for key in sorted(comps, key=key_order):
            langs = {p.data["lang"] for _, p in comps[key]}
            if len(langs) > 1:
                raise LumpError(f"ZAP={key[0]} LIP={key[1]} has LANG {sorted(langs)} in "
                                f"different MTs")
            lang = langs.pop()
            cl = [Component(ev, mt, p, self.log) for mt, p in comps[key]]

            # --- yield: sum(sigma_MT * y_MT) / sigma_channel
            srcs = [c.sig for c in cl] + [c.prod.yld for c in cl] + [sig_ch]
            lo = min(c.sig.x[0] for c in cl)
            xs, jumps = union_grid(srcs, lo=lo)

            def yfun(e, side, cl=cl):
                s = sig_ch(e, side)
                return sum(c.weight(e, side) for c in cl) / s if s > 0.0 else 0.0

            ytab = trim_zeros(sample(yfun, xs, jumps))
            if all(y == 0.0 for _, y in ytab):
                continue

            # --- distributions on the union of the component incident energies
            tables = []
            for e in sorted({e for c in cl for e in c.es}):
                terms, wsum = [], 0.0
                for c in cl:
                    wgt = c.weight(e)
                    if wgt <= 0.0:
                        continue
                    t = c.table_at(e)
                    if t is None:
                        continue
                    terms.append((wgt, t))
                    wsum += wgt
                if wsum <= 0.0:
                    continue
                tables.append((e, combine([(wgt / wsum, t) for wgt, t in terms])))
            if not tables:
                self.log.warn(f"lumped ZAP={key[0]} LIP={key[1]}: no distribution, dropped")
                continue
            products.append((key, cl[0].prod.awp, lang, ytab, tables))
        return products

    # ------------------------------------------------------------ channels
    def build(self):
        ev, log = self.ev, self.log
        reactions = self.reaction_mts()
        no_mf6 = [mt for mt in reactions if mt not in ev.mf6]
        groups = {}                         # F -> list of MTs
        lump_set = []
        if self.mode == "lump":
            ok = [mt for mt in reactions if self.lumpable(mt)[0]]
            lcts = Counter(ev.mf6[mt].lct for mt in ok)
            if lcts:
                lct = lcts.most_common(1)[0][0]
                lump_set = [mt for mt in ok if ev.mf6[mt].lct == lct]
            rest = [mt for mt in reactions if mt not in lump_set]
        else:
            lump_set = [mt for mt in reactions if mt not in MT_TO_F or mt == 5]
            rest = [mt for mt in reactions if mt not in lump_set]

        for mt in rest:
            if mt in MT_TO_F:
                groups.setdefault(MT_TO_F[mt], []).append(mt)
            else:
                why = self.lumpable(mt)[1]
                log.warn(f"MT{mt}: no Geant4 channel and cannot be lumped ({why}), dropped")
                self.dropped_mts.add(mt)

        # ---- F02: MT 5 alone is transcribed (split mode), otherwise lumped
        if self.mode == "split" and lump_set == [5]:
            groups[LUMP_F] = [5]
        elif lump_set:
            good = [mt for mt in lump_set if self.lumpable(mt)[0]]
            if 5 in lump_set and 5 not in good:
                # MT 5 itself cannot be merged (e.g. LAW 7): write it alone
                groups[LUMP_F] = [5]
                good = []
            lcts = {self.ev.mf6[mt].lct for mt in good}
            if len(lcts) > 1:
                keep = 5 if 5 in good else good[0]
                log.warn(f"MTs {good} have different LCT {sorted(lcts)}; only MT{keep} kept "
                         f"in F02")
                good = [keep]
            for mt in lump_set:
                if mt not in good and mt not in groups.get(LUMP_F, []):
                    log.warn(f"MT{mt}: no Geant4 channel and cannot be lumped into F02 "
                             f"({self.lumpable(mt)[1] or 'LCT'}), dropped")
                    self.dropped_mts.add(mt)
            if good:
                try:
                    self.write_lumped(good, all_reactions=(set(good) == set(reactions)))
                except LumpError as exc:
                    if self.mode == "lump":
                        log.warn(f"lumping impossible ({exc}); falling back to split mode")
                        self.__init__(self.ev, "split", self.level_gammas, self.log)
                        return self.build()
                    log.warn(f"lumping of {good} impossible ({exc}); MTs dropped")
                    self.dropped_mts.update(good)

        for f in sorted(groups):
            mts = groups[f]
            if f in COMPFS:
                self.write_compfs(f, mts)
            else:
                assert len(mts) == 1, (f, mts)
                self.write_basefs(f, mts[0])

        if no_mf6:
            log.info(f"  MTs without MF6 (Geant4 uses its built-in fall-back final state): "
                     f"{no_mf6}")
        self.write_total(reactions)
        return self.files

    def write_lumped(self, mts, all_reactions):
        ev = self.ev
        # The yields are normalised to this cross section, so it must be the sum of
        # the lumped MTs. (MT3 can be inconsistent with the partials, e.g. MT3 = 0
        # below the Coulomb barrier while a partial carries 1e-15 b of noise; using
        # it would give absurd yields.)
        sig = sum_tabs([ev.xs[m] for m in mts])
        msg = f"  F02 lumped channel: sigma = sum of MTs {mts}"
        if all_reactions and 3 in ev.xs:
            msg += f" ({self.mt3_deviation(sig)})"
        self.log.info(msg)
        sig = g4_xs_points(sig)
        products = self.lump(mts, sig)
        lct = ev.mf6[mts[0]].lct
        w = Writer()
        w.line(1)
        w.line(3)
        w.line(0, 0)                  # Q value, dummy (as in G4TENDL1.4)
        w.line(len(sig))
        w.pairs(sig)
        w.line(1)
        w.line(6)
        w.line(ev.awr, lct, len(products))
        for key, awp, lang, ytab, tables in products:
            write_product_lumped(w, key, awp, lang, ytab, tables, ev.za)
        self.files[f"{channel_dir(LUMP_F)}/{self.fname}"] = w.text()
        self.written_mts.update(mts)
        self.lumped_mts = list(mts)
        self.channel_xs[LUMP_F] = sig
        self.log.info(f"  F02 <- lumped MTs {mts}: {len(products)} products, LCT={lct}")

    def write_basefs(self, f, mt):
        ev = self.ev
        t = ev.xs[mt]
        w = Writer()
        w.line(1)
        w.line(3)
        w.line(t.c2, 0)               # Q value (QI), dummy
        pts = tab_points(t)
        w.line(len(pts))
        w.pairs(pts)
        m = ev.mf6.get(mt)
        nprod = 0
        if m is not None:
            prods = writable_products(m, self.log, mt)
            nprod = len(prods)
            w.line(1)
            w.line(6)
            w.line(m.awr, m.lct, len(prods))
            for p in prods:
                write_product_endf(w, p, t.c1, t.c2, ev, m.awr, self.log, mt)
        self.files[f"{channel_dir(f)}/{self.fname}"] = w.text()
        self.written_mts.add(mt)
        self.channel_xs[f] = pts
        self.log.info(f"  {channel_dir(f)} <- MT{mt}" + (f" ({nprod} products)" if m else
                                                           " (cross section only)"))

    def write_compfs(self, f, mts):
        ev, log = self.ev, self.log
        summ, lv = COMPFS[f]
        levels = sorted(m for m in mts if m in lv)
        w = Writer()
        # summary cross section (sfType = summary MT -> slot 50): the sum of the
        # levels written here (as in G4TENDL1.4), so the channel is self-consistent
        if levels:
            spts = sum_tabs([ev.xs[m] for m in levels])
        else:
            spts = tab_points(ev.xs[summ])
        w.line(1)
        w.line(3)
        w.line(summ, 0)
        w.line(0, 0)                  # QI, LR of the summary (as in G4TENDL1.4)
        w.line(len(spts))
        w.pairs(spts)
        for mt in levels:
            t = ev.xs[mt]
            pts = tab_points(t)
            w.line(1)
            w.line(3)
            w.line(mt, 0)
            w.line(t.c2, t.l2)
            w.line(len(pts))
            w.pairs(pts)
        ngam, nunbound = 0, []
        ground_qi = ev.xs[lv[0]].c2 if lv[0] in ev.xs else None
        s_min = self.separation_energy(f, ground_qi)
        for mt in (levels if levels else [summ]):
            m = ev.mf6.get(mt)
            if m is None:
                continue
            t = ev.xs[mt]
            prods = writable_products(m, log, mt)
            add_gamma = None
            if (self.level_gammas and levels and mt != lv[0] and mt != lv[-1] and t.l2 == 0
                    and not any(int(round(p.zap)) == 0 for p in prods)):
                qref = ground_qi if ground_qi is not None else t.c1
                e_x = qref - t.c2
                if e_x > 0.0 and (s_min is None or e_x < s_min):
                    add_gamma = e_x
                elif e_x > 0.0:
                    nunbound.append(f"MT{mt} ({e_x / 1e6:.4g} MeV)")
            w.line(1)
            w.line(6)
            w.line(mt, 0)
            w.line(m.awr, m.lct, len(prods) + (1 if add_gamma else 0))
            for p in prods:
                write_product_endf(w, p, t.c1, t.c2, ev, m.awr, log, mt)
            if add_gamma:
                write_level_gamma(w, ev, t.c1, t.c2, t.x[0], t.x[-1], add_gamma)
                ngam += 1
        self.files[f"{channel_dir(f)}/{self.fname}"] = w.text()
        self.written_mts.update(levels if levels else [summ])
        self.channel_xs[f] = spts
        msg = f"  {channel_dir(f)} <- MT{summ}" + (f" + levels {levels[0]}..{levels[-1]} "
                                                    f"({len(levels)})" if levels else "")
        nprod = sum(len(ev.mf6[m].products) for m in (levels or [summ]) if m in ev.mf6)
        msg += f", {nprod} MF6 products" if nprod else " (cross sections only)"
        if ngam:
            msg += f", {ngam} level gamma lines added"
        log.info(msg)
        if nunbound:
            log.info(f"    no gamma added for levels above the particle separation energy "
                     f"S={s_min / 1e6:.4g} MeV: {', '.join(nunbound)}")

    def separation_energy(self, f, ground_q):
        """Lowest particle separation energy of the residual of the level channel f,
        from the Q values of the ENDF file (None if it cannot be determined)."""
        if ground_q is None:
            return None
        b = COMPFS_EJECTILE[f]
        vals = []
        for c in ("n", "p", "d", "t", "h", "a"):
            mt = PAIR_MT.get(tuple(sorted((b, c))))
            if mt is not None and mt in self.ev.xs:
                vals.append(ground_q - self.ev.xs[mt].c1)
        return min(vals) if vals else None

    def mt3_deviation(self, pts):
        """Largest relative deviation of MT3 from the points pts (where MT3 > 1 ub)."""
        t3 = self.ev.xs[3]
        dev = max((abs(t3(x) - y) / t3(x) for x, y in pts if t3(x) > 1e-6), default=0.0)
        return f"MT3 deviates by up to {dev:.1e} where MT3 > 1 ub"

    def write_total(self, reactions):
        # Always the sum of the written channels, so that the total cross section and
        # Geant4's channel selection are consistent. MT3 is only used as a check.
        ev = self.ev
        parts = [endf.Tab1([x for x, _ in p], [y for _, y in p], [len(p)], [2])
                 for p in self.channel_xs.values()]
        pts = sum_tabs(parts)
        src = "sum of the written channels"
        if 3 in ev.xs and not self.dropped_mts and set(reactions) <= self.written_mts:
            src += f"; {self.mt3_deviation(pts)}"
        pts = g4_xs_points(pts)
        w = Writer()
        w.line(0)
        w.line(0)
        w.line(len(pts))
        w.pairs(pts)
        self.files[f"CrossSection/{self.fname}"] = w.text()
        self.log.info(f"  CrossSection <- {src} ({len(pts)} points)")


# --------------------------------------------------------------------------- #
# Driver
# --------------------------------------------------------------------------- #
def expand_inputs(items):
    out = []
    for it in items:
        p = Path(it)
        if p.is_dir():
            out += sorted(str(q) for q in p.iterdir() if q.is_file())
        elif any(ch in it for ch in "*?["):
            out += sorted(glob.glob(it))
        else:
            out.append(it)
    return out


def remove_stale(inel: Path, fname: str, keep: set, dry: bool, log: Log):
    """Remove channel files of this isotope that the new conversion does not write
    (otherwise Geant4 would use e.g. an old F02 together with the new channels)."""
    removed = []
    for f in range(1, 37):
        rel = f"{channel_dir(f)}/{fname}"
        if rel in keep:
            continue
        for cand in (inel / (rel + ".z"), inel / rel):
            if cand.exists():
                removed.append(str(cand.relative_to(inel)))
                if not dry:
                    cand.unlink()
    if removed:
        log.info(f"  removed old channel files: {', '.join(removed)}")


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Convert ENDF-6 charged-particle files into G4TENDL (G4ParticleHP) format.")
    ap.add_argument("inputs", nargs="+", help="ENDF files, directories or glob patterns")
    ap.add_argument("-o", "--out", required=True,
                    help="output root (the directory that contains Proton/, Alpha/, ...)")
    ap.add_argument("--mode", choices=("split", "lump"), default="split",
                    help="split: one Geant4 channel per MT (default); lump: everything "
                         "merged into one channel F02")
    ap.add_argument("--no-level-gammas", action="store_true",
                    help="do not add level de-excitation photons to discrete-level MTs "
                         "that have no photon product")
    ap.add_argument("--keep-old", action="store_true",
                    help="do not delete existing channel files of the converted isotopes")
    ap.add_argument("--dry-run", action="store_true", help="convert but write nothing")
    ap.add_argument("--verify", action="store_true",
                    help="re-read every written file with the Geant4-mirroring reader")
    ap.add_argument("--uncompressed", action="store_true",
                    help="also write the plain-text files next to the .z files")
    ap.add_argument("-q", "--quiet", action="store_true")
    args = ap.parse_args(argv)

    log = Log(sys.stdout, verbose=not args.quiet)
    out_root = Path(args.out)
    files = expand_inputs(args.inputs)
    nok = nfail = 0
    for fn in files:
        log.info(f"{fn}")
        try:
            ev = endf.read_evaluation(fn)
            conv = Converter(ev, mode=args.mode, level_gammas=not args.no_level_gammas, log=log)
            texts = conv.build()
        except Exception as exc:  # noqa: BLE001 - report and go on with the next file
            nfail += 1
            print(f"  ERROR: {type(exc).__name__}: {exc}", file=sys.stdout)
            continue
        inel = out_root / conv.particle / "Inelastic"
        if not args.keep_old:
            remove_stale(inel, conv.fname, set(texts), args.dry_run, log)
        for rel, text in texts.items():
            path = inel / (rel + ".z")
            write_z(path, text, args.dry_run)
            if args.uncompressed and not args.dry_run:
                (inel / rel).write_text(text)
        if args.verify and not args.dry_run:
            import g4read
            for rel in texts:
                path = inel / (rel + ".z")
                if rel.startswith("CrossSection"):
                    g4read.read_xs(path)
                elif int(rel[1:3]) in COMPFS:
                    g4read.read_compfs(path)
                else:
                    g4read.read_fs(path)
            log.info("  verify: all files parsed by the Geant4-mirroring reader")
        log.info(f"  -> {conv.particle}/Inelastic/{{{', '.join(sorted(texts))}}}.z")
        nok += 1
    print(f"done: {nok} converted, {nfail} failed, {log.nwarn} warnings")
    return 0 if nfail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
