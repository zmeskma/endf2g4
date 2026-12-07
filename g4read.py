"""Reader for G4ParticleHP (G4TENDL / G4NDL style) data files.

The parsing mirrors, token by token, the C++ readers of Geant4 11.4:
  G4ParticleHPInelasticBaseFS::Init          (record loop: infoType dataType [Q MT])
  G4ParticleHPVector::Init / G4InterpolationManager::Init
  G4ParticleHPEnAngCorrelation::Init / G4ParticleHPProduct::Init
  G4ParticleHPContEnergyAngular / G4ParticleHPContAngularPar   (LAW 1)
  G4ParticleHPDiscreteTwoBody                                   (LAW 2)
  G4ParticleHPNBodyPhaseSpace                                   (LAW 6)
  G4ParticleHPLabAngularEnergy                                  (LAW 7)
It is used to check that files written by endf2g4 are readable by Geant4 and
to compare them with the original G4TENDL1.4 files.
"""
from __future__ import annotations

import zlib
from pathlib import Path


def load_text(path) -> str:
    raw = Path(path).read_bytes()
    if str(path).endswith(".z"):
        raw = zlib.decompress(raw)
    return raw.decode("ascii", errors="replace")


class Tokens:
    def __init__(self, text: str):
        self.t = text.split()
        self.i = 0

    def more(self):
        return self.i < len(self.t)

    def f(self) -> float:
        v = self.t[self.i]
        self.i += 1
        return float(v)

    def n(self) -> int:
        # C++ "stream >> int" on a token like "3" ; G4 files never put a real here
        v = self.t[self.i]
        self.i += 1
        return int(float(v)) if ("." in v or "e" in v.lower()) else int(v)


def read_interp(tk: Tokens):
    nr = tk.n()
    out = []
    for _ in range(nr):
        out.append((tk.n(), tk.n()))
    return out


def read_vector(tk: Tokens):
    """G4ParticleHPVector::Init(stream): NP, interpolation, NP pairs."""
    np_ = tk.n()
    itp = read_interp(tk)
    xy = [(tk.f(), tk.f()) for _ in range(np_)]
    return {"interp": itp, "xy": xy}


def read_law1(tk: Tokens):
    tcode, lang, lep, ne = tk.f(), tk.n(), tk.n(), tk.n()
    itp = read_interp(tk)
    ents = []
    for _ in range(ne):
        e, nep, nd, npar = tk.f(), tk.n(), tk.n(), tk.n()
        rows = [[tk.f() for _ in range(npar + 1)] for _ in range(nep)]
        ents.append({"e": e, "nd": nd, "npar": npar, "rows": rows})
    return {"tcode": tcode, "lang": lang, "lep": lep, "interp": itp, "ents": ents}


def read_law2(tk: Tokens):
    ne = tk.n()
    itp = read_interp(tk)
    ents = []
    for _ in range(ne):
        e, rep, nc = tk.f(), tk.n(), tk.n()
        npts = nc * 2 if rep > 0 else nc
        ents.append({"e": e, "lang": rep, "nl": nc, "vals": [tk.f() for _ in range(npts)]})
    return {"interp": itp, "ents": ents}


def read_law7(tk: Tokens):
    ne = tk.n()
    itp = read_interp(tk)
    ents = []
    for _ in range(ne):
        e, nmu = tk.f(), tk.n()
        itp2 = read_interp(tk)
        mus = []
        for _ in range(nmu):
            mu = tk.f()
            mus.append((mu, read_vector(tk)))
        ents.append({"e": e, "interp": itp2, "mus": mus})
    return {"interp": itp, "ents": ents}


def read_product(tk: Tokens):
    p = {"zap": tk.f(), "awp": tk.f(), "lip": tk.n(), "law": tk.n(), "qm": tk.f(), "qi": tk.f()}
    p["yield"] = read_vector(tk)
    law = p["law"]
    if law == 1:
        p["dist"] = read_law1(tk)
    elif law == 2:
        p["dist"] = read_law2(tk)
    elif law == 6:
        p["dist"] = {"apsx": tk.f(), "npsx": tk.n()}
    elif law == 7:
        p["dist"] = read_law7(tk)
    elif law in (0, 3, 4):
        p["dist"] = None
    else:
        raise ValueError(f"LAW {law} unknown to G4ParticleHPProduct")
    return p


def read_fs(path_or_text, is_text=False):
    """Read an Inelastic/Fxx file as G4ParticleHPInelasticBaseFS::Init does."""
    tk = Tokens(path_or_text if is_text else load_text(path_or_text))
    out = {"records": []}
    first = True
    while tk.more():
        info = tk.n()
        dtype = tk.n()
        rec = {"info": info, "type": dtype}
        if first:
            rec["Q"], rec["MT"] = tk.f(), tk.n()
            first = False
        if dtype == 3:
            total = tk.n()
            rec["xs"] = [(tk.f(), tk.f()) for _ in range(total)]
        elif dtype == 6:
            rec["awr"], rec["lct"], nk = tk.f(), tk.n(), tk.n()
            rec["products"] = [read_product(tk) for _ in range(nk)]
        else:
            raise ValueError(f"dataType {dtype} not handled by this reader")
        out["records"].append(rec)
    return out


def read_compfs(path_or_text, is_text=False):
    """Read an Inelastic/Fxx file as G4ParticleHPInelasticCompFS::Init does
    (channels F01, F23..F27): every record is 'infoType dataType sfType dummy'."""
    tk = Tokens(path_or_text if is_text else load_text(path_or_text))
    out = {"records": []}
    while tk.more():
        rec = {"info": tk.n(), "type": tk.n(), "sfType": tk.n(), "dummy": tk.n()}
        dtype = rec["type"]
        if dtype == 3:
            rec["QI"], rec["LR"] = tk.f(), tk.n()
            total = tk.n()
            rec["xs"] = [(tk.f(), tk.f()) for _ in range(total)]
        elif dtype == 6:
            rec["awr"], rec["lct"], nk = tk.f(), tk.n(), tk.n()
            rec["products"] = [read_product(tk) for _ in range(nk)]
        else:
            raise ValueError(f"dataType {dtype} not handled by this reader")
        out["records"].append(rec)
    return out


def read_xs(path):
    """Read a CrossSection/*.z file (G4ParticleHPIsoData style: 2 dummies, NP, pairs)."""
    tk = Tokens(load_text(path))
    d1, d2, n = tk.n(), tk.n(), tk.n()
    return [(tk.f(), tk.f()) for _ in range(n)]


if __name__ == "__main__":
    import sys
    fs = read_fs(sys.argv[1])
    for r in fs["records"]:
        if r["type"] == 3:
            print(f"type 3: Q={r.get('Q')} MT={r.get('MT')} {len(r['xs'])} points "
                  f"{r['xs'][0]} .. {r['xs'][-1]}")
        elif r["type"] == 6:
            print(f"type 6: AWR={r['awr']} LCT={r['lct']} NK={len(r['products'])}")
            for k, p in enumerate(r["products"]):
                y = p["yield"]["xy"]
                print(f"  {k:3d} ZAP={p['zap']:9.1f} AWP={p['awp']:9.4f} LIP={p['lip']} "
                      f"LAW={p['law']} QM={p['qm']:.6g} QI={p['qi']:.6g} "
                      f"NY={len(y)} yE={y[0][0]:.4g}..{y[-1][0]:.4g} "
                      f"ymax={max(v for _, v in y):.4g}")
