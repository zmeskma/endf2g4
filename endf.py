"""Minimal ENDF-6 reader for the parts needed by endf2g4: MF1/MT451, MF3, MF6.

Everything is returned as plain Python objects (lists of floats, dicts) so that
the conversion code stays readable.  Only the first material of a tape is read.
"""
from __future__ import annotations

import gzip
import math
import re
from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass, field

_FLOAT_RE = re.compile(r"([0-9.])([+-])(\d)")


def fnum(s: str) -> float:
    """Parse an ENDF 11-character real (1.234567+5, -1.2-12, 1.0E+05, blanks)."""
    s = s.strip()
    if not s:
        return 0.0
    try:
        return float(s)
    except ValueError:
        return float(_FLOAT_RE.sub(r"\1e\2\3", s.replace(" ", ""), count=1))


def inum(s: str) -> int:
    s = s.strip()
    return int(s) if s else 0


# --------------------------------------------------------------------------- #
# Interpolation
# --------------------------------------------------------------------------- #
def interp_pair(x1, y1, x2, y2, x, law):
    """ENDF interpolation law between two points (1 histogram ... 5 log-log)."""
    if x2 == x1:
        return y2
    if law == 1:
        return y1
    if law == 3 and x1 > 0 and x > 0:                      # y lin, x log
        return y1 + (y2 - y1) * math.log(x / x1) / math.log(x2 / x1)
    if law == 4 and y1 > 0 and y2 > 0:                     # y log, x lin
        return y1 * math.exp(math.log(y2 / y1) * (x - x1) / (x2 - x1))
    if law == 5 and y1 > 0 and y2 > 0 and x1 > 0 and x > 0:  # log-log
        return y1 * math.exp(math.log(y2 / y1) * math.log(x / x1) / math.log(x2 / x1))
    return y1 + (y2 - y1) * (x - x1) / (x2 - x1)           # 2 (and fall-backs)


def law_of_interval(nbt, intp, i):
    """Interpolation law of interval [x[i], x[i+1]] (0-based i), ENDF NBT/INT."""
    for nb, it in zip(nbt, intp):
        if i + 1 < nb:
            return it
    return intp[-1] if intp else 2


@dataclass
class Tab1:
    """ENDF TAB1 record y(x) with interpolation regions (NBT, INT)."""
    x: list
    y: list
    nbt: list
    intp: list
    c1: float = 0.0
    c2: float = 0.0
    l1: int = 0
    l2: int = 0

    def __len__(self):
        return len(self.x)

    def __call__(self, e: float, side: str = "right") -> float:
        """Value at e; zero outside the tabulated range.

        At a discontinuity (repeated x) side='right' gives the upper value and
        side='left' the lower one."""
        xs, ys = self.x, self.y
        n = len(xs)
        if n == 0 or e < xs[0] or e > xs[-1]:
            return 0.0
        if side == "left":
            i = bisect_left(xs, e)
            if i < n and xs[i] == e:
                return ys[i]
            i -= 1
        else:
            i = bisect_right(xs, e) - 1
            if xs[i] == e:
                return ys[i]
        if i >= n - 1:
            return ys[-1]
        law = law_of_interval(self.nbt, self.intp, i)
        return interp_pair(xs[i], ys[i], xs[i + 1], ys[i + 1], e, law)

    def is_zero(self) -> bool:
        return all(v == 0.0 for v in self.y)


# --------------------------------------------------------------------------- #
# Sequential record reader for one (MF, MT) section
# --------------------------------------------------------------------------- #
class Section:
    def __init__(self, lines):
        self.lines = lines
        self.pos = 0

    def _line(self):
        line = self.lines[self.pos]
        self.pos += 1
        return line

    def cont(self):
        line = self._line()
        return (fnum(line[0:11]), fnum(line[11:22]), inum(line[22:33]), inum(line[33:44]),
                inum(line[44:55]), inum(line[55:66]))

    def _reals(self, n):
        out = []
        while len(out) < n:
            line = self._line()
            for k in range(6):
                if len(out) == n:
                    break
                out.append(fnum(line[11 * k:11 * k + 11]))
        return out

    def _ints(self, n):
        out = []
        while len(out) < n:
            line = self._line()
            for k in range(6):
                if len(out) == n:
                    break
                out.append(inum(line[11 * k:11 * k + 11]))
        return out

    def list_(self):
        c1, c2, l1, l2, npl, n2 = self.cont()
        return (c1, c2, l1, l2, npl, n2), self._reals(npl)

    def _interp(self, nr):
        v = self._ints(2 * nr)
        return v[0::2], v[1::2]

    def tab1(self) -> Tab1:
        c1, c2, l1, l2, nr, np_ = self.cont()
        nbt, intp = self._interp(nr)
        v = self._reals(2 * np_)
        return Tab1(v[0::2], v[1::2], nbt, intp, c1, c2, l1, l2)

    def tab2(self):
        c1, c2, l1, l2, nr, nz = self.cont()
        nbt, intp = self._interp(nr)
        return (c1, c2, l1, l2, nr, nz), nbt, intp


# --------------------------------------------------------------------------- #
# Data containers
# --------------------------------------------------------------------------- #
@dataclass
class Product:
    zap: float
    awp: float
    lip: int
    law: int
    yld: Tab1
    data: dict = field(default_factory=dict)  # law specific, see read_mf6


@dataclass
class MF6:
    mt: int
    za: float
    awr: float
    jp: int
    lct: int
    products: list


@dataclass
class Evaluation:
    filename: str
    za: float = 0.0
    awr: float = 0.0
    lis: int = 0       # excitation state of the target
    liso: int = 0      # isomeric state number of the target
    nsub: int = 0
    awi: float = 1.0
    emax: float = 0.0
    lib_header: str = ""
    mfs: set = field(default_factory=set)
    sections: dict = field(default_factory=dict)  # (mf, mt) -> list of lines
    xs: dict = field(default_factory=dict)        # mt -> Tab1 (c1=QM, c2=QI, l2=LR)
    mf6: dict = field(default_factory=dict)       # mt -> MF6

    @property
    def Z(self):
        return int(round(self.za)) // 1000

    @property
    def A(self):
        return int(round(self.za)) % 1000


# --------------------------------------------------------------------------- #
# File reading
# --------------------------------------------------------------------------- #
def _open(fn):
    if str(fn).endswith(".gz"):
        return gzip.open(fn, "rt", errors="replace")
    return open(fn, "r", errors="replace")


def split_sections(fn):
    """Return (tape header, dict (MF,MT) -> data lines) for the first material."""
    secs = defaultdict(list)
    header = ""
    with _open(fn) as fh:
        first = True
        mat_seen = None
        for line in fh:
            line = line.rstrip("\n\r")
            if len(line) < 80:
                line = line.ljust(80)
            if first:
                first = False
                if inum(line[70:72]) == 0 and inum(line[72:75]) == 0:  # TPID record
                    header = line[:66].strip()
                    continue
            mat = inum(line[66:70])
            mf = inum(line[70:72])
            mt = inum(line[72:75])
            if mat == -1:
                break
            if mat_seen is None and mat > 0:
                mat_seen = mat
            if mat_seen is not None and mat > 0 and mat != mat_seen:
                break
            if mf == 0 or mt == 0:
                continue
            secs[(mf, mt)].append(line)
    return header, secs


def read_evaluation(fn) -> Evaluation:
    header, secs = split_sections(fn)
    ev = Evaluation(filename=str(fn), lib_header=header, sections=secs)
    ev.mfs = {mf for mf, _ in secs}
    if (1, 451) in secs:
        s = Section(secs[(1, 451)])
        za, awr, lrp, lfi, nlib, nmod = s.cont()
        elis, sta, lis, liso, _, nfor = s.cont()
        awi, emax, lrel, _, nsub, nver = s.cont()
        ev.za, ev.awr, ev.lis, ev.liso = za, awr, lis, liso
        ev.nsub, ev.awi, ev.emax = nsub, awi, emax
    for (mf, mt), lines in sorted(secs.items()):
        if mf == 3:
            s = Section(lines)
            za, awr, *_ = s.cont()
            if not ev.za:
                ev.za, ev.awr = za, awr
            ev.xs[mt] = s.tab1()
        elif mf == 6:
            ev.mf6[mt] = read_mf6(mt, lines)
    return ev


def read_mf6(mt, lines) -> MF6:
    s = Section(lines)
    za, awr, jp, lct, nk, _ = s.cont()
    prods = []
    for _ in range(nk):
        y = s.tab1()
        p = Product(zap=y.c1, awp=y.c2, lip=y.l1, law=y.l2, yld=y)
        law = p.law
        if law == 1:
            (c1, c2, lang, lep, nr, ne), nbt, intp = s.tab2()
            ents = []
            for _ in range(ne):
                (_c1, e, nd, na, nw, nep), vals = s.list_()
                stride = na + 2
                rows = [vals[k * stride:(k + 1) * stride] for k in range(nep)]
                ents.append({"e": e, "nd": nd, "na": na, "rows": rows})
            p.data = {"lang": lang, "lep": lep, "nbt": nbt, "int": intp, "ents": ents}
        elif law == 2:
            (c1, c2, l1, l2, nr, ne), nbt, intp = s.tab2()
            ents = []
            for _ in range(ne):
                (_c1, e, lang, _l2, nw, nl), vals = s.list_()
                ents.append({"e": e, "lang": lang, "nl": nl, "vals": vals})
            p.data = {"nbt": nbt, "int": intp, "ents": ents}
        elif law == 5:
            (spi, _c2, lidp, _l2, nr, ne), nbt, intp = s.tab2()
            ents = []
            for _ in range(ne):
                (_c1, e, ltp, _l2, nw, nl), vals = s.list_()
                ents.append({"e": e, "ltp": ltp, "nl": nl, "vals": vals})
            p.data = {"spi": spi, "lidp": lidp, "nbt": nbt, "int": intp, "ents": ents}
        elif law == 6:
            (apsx, _c2, _l1, _l2, _n1, npsx) = s.cont()
            p.data = {"apsx": apsx, "npsx": npsx}
        elif law == 7:
            (c1, c2, l1, l2, nr, ne), nbt, intp = s.tab2()
            ents = []
            for _ in range(ne):
                (_c1, e, _l1, _l2, nrm, nmu), nbt2, int2 = s.tab2()
                mus = []
                for _ in range(nmu):
                    t = s.tab1()
                    mus.append((t.c2, t))
                ents.append({"e": e, "nbt": nbt2, "int": int2, "mus": mus})
            p.data = {"nbt": nbt, "int": intp, "ents": ents}
        elif law in (0, 3, 4):
            pass
        else:
            raise ValueError(f"MF6 MT{mt}: unsupported LAW={law}")
        prods.append(p)
    return MF6(mt=mt, za=za, awr=awr, jp=jp, lct=lct, products=prods)
