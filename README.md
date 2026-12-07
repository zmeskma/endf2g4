# endf2g4: convert ENDF-6 charged-particle data for Geant4 ParticleHP

`endf2g4` converts ENDF-6 evaluations for incident **protons, deuterons, tritons, ³He
and α particles** (TENDL, JENDL, ENDF/B, ...) into the data format that Geant4's
ParticleHP models read from **G4TENDL1.4**.

You can use it to:

* replace an isotope in G4TENDL1.4 with another evaluation, for example JENDL-5
  α + ⁹Be for (α,n) neutron sources such as AmBe;
* add isotopes that G4TENDL1.4 does not have;
* rebuild a whole projectile sub-library from a newer TENDL release.

The format was derived from the Geant4 11.4 reader classes
(`G4ParticleHPInelasticBaseFS`, `G4ParticleHPInelasticCompFS`, `G4ParticleHPProduct`,
the LAW 1/2/6/7 distribution classes, `G4ParticleHPVector`) and from the ParticleHP
data-format notes. The converter's output was then checked against the G4TENDL1.4
files themselves (see [Validation](#validation)).

## Contents

| File | Purpose |
|---|---|
| `endf2g4.py` | the converter (command-line tool) |
| `endf.py` | minimal ENDF-6 reader (MF1/451, MF3, MF6 laws 0–7) |
| `g4read.py` | reader for G4ParticleHP files that follows the Geant4 C++ token by token (used by `--verify`) |
| `validate.py` | physics checks: ENDF file vs. written files, and new vs. reference G4TENDL files |
| `survey_spectra.py` | finds unphysical (placeholder) neutron spectra in a directory of ENDF-6 files |

## Requirements

* Python ≥ 3.8. Only the standard library is used, so there is nothing to install.
* Geant4 (developed and tested with **11.4**) with the G4TENDL1.4 data set, to use the output.
* ENDF-6 files for the projectile and target you need, for example:
  * TENDL: <https://tendl.web.psi.ch/>
  * JENDL-5 (α, p, d sub-libraries): <https://wwwndc.jaea.go.jp/jendl/j5/j5.html>
  * ENDF/B-VIII: <https://www.nndc.bnl.gov/endf/>

## Installation

```bash
git clone https://github.com/zmeskma/endf2g4.git
cd endf2g4
python3 endf2g4.py -h
```

## Quick start

The example below replaces α + ⁹Be in a private copy of G4TENDL1.4 with the
JENDL-5 evaluation.

1. Load the Geant4 environment and make a copy of the data set. The installed one
   is left unchanged.

   ```bash
   source /path/to/geant4-install/bin/geant4.sh
   cp -r "$G4PARTICLEHPDATA" ~/G4TENDL1.4-custom
   ```

2. Convert the evaluation into the copy:

   ```bash
   python3 endf2g4.py a_004-Be-009.dat -o ~/G4TENDL1.4-custom --verify 2>&1 | tee endf2g4.log
   ```

   The log lists which ENDF reactions went to which Geant4 channel:

   ```
   a_004-Be-009.dat
     F01 <- MT4 + levels 50..91 (4), 4 MF6 products, 1 level gamma lines added
       no gamma added for levels above the particle separation energy S=7.367 MeV: MT52 (7.654 MeV)
     F02 <- MT5 (9 products)
     F06 <- MT22 (2 products)
     CrossSection <- sum of the written channels (695 points)
     verify: all files parsed by the Geant4-mirroring reader
   done: 1 converted, 0 failed, 0 warnings
   ```

3. Point Geant4 to the copy. Do this **after** sourcing `geant4.sh`, because
   `geant4.sh` resets the variable. You can redirect the whole data set:

   ```bash
   export G4PARTICLEHPDATA=~/G4TENDL1.4-custom
   ```

   or one projectile only. The per-particle variables take precedence:

   ```bash
   export G4ALPHAHPDATA=~/G4TENDL1.4-custom/Alpha
   ```

   The other per-particle variables are `G4PROTONHPDATA`, `G4DEUTERONHPDATA`,
   `G4TRITONHPDATA` and `G4HE3HPDATA`.

4. Use a physics list that runs ParticleHP for that projectile, for example
   `QGSP_BIC_AllHP`, or `G4IonPhysicsPHP` / `G4HadronInelasticPhysicsPHP` in a
   modular list.

Converting a whole library directory (thousands of files) takes about an hour. On a
remote machine, run it inside `screen` (`screen -S endf2g4`; detach with Ctrl-A D;
reattach with `screen -r endf2g4`):

```bash
python3 endf2g4.py /path/to/TENDL-a -o ~/G4TENDL1.4-custom -q 2>&1 | tee tendl-a.log
```

## Command-line reference

```
python3 endf2g4.py INPUT [INPUT ...] -o OUT_ROOT [--mode split|lump]
                   [--no-level-gammas] [--keep-old] [--dry-run] [--verify]
                   [--uncompressed] [-q]
```

| Option | Meaning |
|---|---|
| `INPUT` | ENDF files (plain or `.gz`), directories, or glob patterns. The projectile is read from NSUB in MF1/MT451, so one call can mix projectiles. |
| `-o OUT_ROOT` | directory that contains `Proton/`, `Alpha/`, ... (the G4TENDL1.4 top level) |
| `--mode split` | one Geant4 channel per ENDF reaction (default; see [Modes](#modes)) |
| `--mode lump` | all reactions merged into channel F02, as in the TENDL part of G4TENDL1.4 |
| `--no-level-gammas` | do not add de-excitation photons to discrete-level reactions (see [Caveats](#caveats)) |
| `--keep-old` | keep existing `Fxx` files of a converted isotope that are not rewritten. By default they are deleted, so channels from two evaluations are never mixed. |
| `--verify` | re-read every written file with the Geant4-mirroring reader |
| `--dry-run` | convert but write nothing |
| `--uncompressed` | also write plain-text copies of the zlib-compressed `.z` files |
| `-q` | less output |

### Output layout

The layout is the same as in G4TENDL1.4:

```
OUT_ROOT/Alpha/Inelastic/CrossSection/4_9_Berylium.z
OUT_ROOT/Alpha/Inelastic/F01/4_9_Berylium.z
OUT_ROOT/Alpha/Inelastic/F02/4_9_Berylium.z
...
```

File names use Geant4's own element spellings (`Berylium`, `Aluminum`, `Cesium`, ...)
and the form `Z_Am<M>_Name` for isomeric targets. Geant4 looks for an isotope's `Fxx`
files only when its `CrossSection` file exists.

### Checking the output

```bash
# Production cross section sigma*y and mean energy of every outgoing particle,
# from the ENDF file and from all written channel files of the isotope
python3 validate.py prod a_004-Be-009.dat ~/G4TENDL1.4-custom

# Compare a lumped F02 file with a reference file (e.g. the original G4TENDL1.4)
python3 validate.py ref NEW/Alpha/Inelastic/F02/13_27_Aluminum.z \
                        /path/to/G4TENDL1.4/Alpha/Inelastic/F02/13_27_Aluminum.z

# List the records and products of one file
python3 g4read.py ~/G4TENDL1.4-custom/Alpha/Inelastic/F02/4_9_Berylium.z

# Check a library for placeholder neutron spectra before converting it
# (optionally only the isotopes present in G4TENDL1.4)
python3 survey_spectra.py --only-in /path/to/G4TENDL1.4/Alpha /path/to/TENDL-a
```

## Modes

### `--mode split` (default)

Every ENDF reaction (MT) is written to its own Geant4 channel:

| Geant4 dir | Geant4 class | ENDF MT |
|---|---|---|
| F01 | CompFS | MT 4 + discrete levels 50–91 |
| F02 | BaseFS (NX) | MT 5, plus MTs that have no Geant4 channel (e.g. 102) |
| F03–F22, F28–F36 | BaseFS | 11, 16, 17, 22, 23, 24, 25, 28, 29, 30, 32, 33, 34, 35, 36, 37, 41, 42, 44, 45, 108, 109, 111–117 |
| F23–F27 | CompFS | MT 103–107 + levels 600–849 |

MF3 and MF6 are copied as they are, including LAW 2 (discrete two-body), LAW 6 and
LAW 7. This is how G4TENDL1.4 stores its ENDF/B-VIII.0 and JENDL/DEU isotopes, and it
is the only mode that keeps discrete levels. If several MTs end up in F02 (for example
MT 5 and 102 in TENDL), they are merged as in lump mode.

### `--mode lump`

All reactions are merged into one MT 5-like channel (F02):

* one LAW 1 product per (ZAP, LIP), with QM = QI = 0;
* σ = MT 3, and yield = Σσ·y / σ;
* energy–angle tables that are σ·y-weighted mixtures of the individual reactions.

This reproduces the structure of the TENDL-2019 part of G4TENDL1.4. It does not
reproduce the placeholder spectra that G4TENDL1.4 replaced (see
[caveat 4](#caveats)). Reactions that cannot be merged (not LAW 1) stay in their own
channels.

**Prefer split mode.** Geant4 11.4 rounds product multiplicities to the nearest
integer (see [Caveats](#caveats)). In a merged channel many products have mean yields
below 0.5, so Geant4 never emits them. In split mode each channel is sampled with its
own cross section and its products have yields close to 1, so production rates come
out right.

## Conventions

* Energies are in eV and cross sections in barn, as in ENDF. Numbers are written with 9 significant digits.
* The `CrossSection` file holds MT 3 if every reaction was written, otherwise the sum
  of the written channels. When the first point is non-zero, a zero point is
  prepended at E₀/2, as G4TENDL does.
* CompFS summary record: its cross section is the sum of the levels, with QI = 0 and LR = 0.
* LAW 1 tables:
  * Discrete lines come first, sorted by descending energy, then the continuum.
  * Primary photons (negative E′) become Eγ = |E′| + AWR/(AWR+AWI)·E.
  * LEP = 2 continua are converted to histograms of bin averages.
* Not converted:
  * elastic scattering (MT 2): G4TENDL has no charged-particle elastic data;
  * fission (dropped with a warning);
  * summary MTs whose levels are present, and MT ≥ 850;
  * MF6 LAW 5.

## Validation

* **α + ²⁷Al (TENDL-2019), lump mode, against G4TENDL1.4:**
  * the `CrossSection` file is identical;
  * all 109 products are present;
  * residual-nucleus yields agree to 1e-10 and all yields to about 1e-3.

  The remaining differences are in the mean energies of light particles. They occur
  where G4TENDL1.4 replaced unphysical TENDL-2019 spectra (see caveat 4).
* **p + ⁷Li (ENDF/B-VIII.0), split mode with `--no-level-gammas`, against G4TENDL1.4:**
  * F01 is identical apart from 10 tokens that differ in the last digit;
  * F24 and F27 are identical apart from one extra leading cross-section point;
  * the largest relative deviation in the `CrossSection` file is 4.3e-7.
* **`validate.py prod`:** production cross sections σ·y of every particle match the
  ENDF file to about 1e-9 in lump mode and 1e-16 in split mode. Tested on α + ²⁷Al,
  α + ⁹Be (TENDL-2023) and α + ⁹Be (JENDL-5). The only exception is the added level
  gammas, which add photon production on purpose.
* All written files are read without error by `g4read`, which follows the Geant4 11.4 readers.

## Caveats

1. **Multiplicity rounding in Geant4 11.4.** `G4ParticleHPProduct::GetMultiplicity`
   uses `G4lrint(mean yield)`. Poisson sampling is off by default, and
   `G4PHP_MULTIPLICITY_METHOD` can only switch it off, not on. As a result, a product
   with mean yield < 0.5 is never emitted, and one with yield 1.4 is always emitted
   exactly once. This also affects the original G4TENDL1.4, and it is the reason
   split mode is the default.
2. **Added level gammas.** Geant4's CompFS adds no de-excitation photons to
   discrete-level channels, and ENDF MF6 often has no photon product for a level
   (JENDL-5 α + ⁹Be, for example). In that case the converter adds one photon at
   E_x = QI(ground) − QI(level) with yield 1. It is a single line straight to the
   ground state, with no cascade or branching. No photon is added:
   * when the level already has a photon product;
   * for the continuum level (LR ≠ 0);
   * when E_x is above the lowest particle separation energy of the residual, taken
     from the file's Q values. For example, the 7.654 MeV Hoyle state of ¹²C breaks
     up into 3α and gets no photon.

   Switch this off with `--no-level-gammas`.
3. **Energy balance.** If the sampled products do not add up to the available energy,
   Geant4 (`adjust_final_state`) emits the difference as two back-to-back photons of
   E/2 each. Channels without photon data therefore produce unphysical photons;
   caveat 2 avoids most of these. `G4ParticleHPIsotropic` gives LAW 0 residual nuclei
   an isotropic E + Q kinetic energy. That is not a physical recoil, but the energy
   is deposited locally.
4. **Placeholder neutron spectra in TENDL-2019 α, and how G4TENDL1.4 differs.**
   Many TENDL-2019 α files (official release, Revision 1, December 2019) contain MF6
   neutron tables that are only a flat 0–1.35 keV placeholder. These appear at some
   incident energies, typically from threshold up to the next real table. The
   neutrons then come out with about 1 keV, which the reaction kinematics do not
   allow. Most spectra in the library are fine, but `survey_spectra.py` finds:

   | Library (α, isotopes of G4TENDL1.4) | Evaluations with > 10 % of the neutron production from placeholder spectra at some energy in 1–20 MeV |
   |---|---|
   | TENDL-2019 | 215 of 557; worst are light targets, e.g. ¹⁶O, ⁹Be (1–13.5 MeV), ⁷Li, ¹²C, ¹³C, ²⁰Ne, ¹⁵N, ¹¹B, ¹⁰B |
   | TENDL-2023 | 19 of 557, in narrow windows that carry a negligible share of the 1–20 MeV neutron production |
   | JENDL-5 | 0 of 18 |

   **G4TENDL1.4 is not a plain translation of TENDL-2019.** Its cross sections, yields
   and residual-nucleus data are identical to TENDL-2019, but at the energies where
   TENDL-2019 has placeholders it has physical light-particle spectra. For example, at
   E_α = 3 MeV on ⁹Be the mean neutron energy is 3.39 MeV in G4TENDL1.4 and 0.008 MeV
   in TENDL-2019. The same holds for ⁷Li, ¹³C, ¹⁶O, ²⁷Al, ²⁸Si and ⁵⁸Ni, which were
   checked. The G4TENDL1.4 documentation does not mention or describe this
   correction. `endf2g4` copies the ENDF data as they are, so **converting TENDL-2019
   α files gives the placeholder spectra.** Use TENDL-2023 or JENDL-5 instead, or
   keep G4TENDL1.4 for those isotopes.
5. **Evaluation choice for (α,n) on ⁹Be (AmBe sources):**
   * **G4TENDL1.4** (default in Geant4): sensible neutron spectra, but practically
     no γ production below E_α ≈ 15 MeV, so no 4.44 MeV ¹²C line.
   * **TENDL-2019 α**: placeholder neutron spectra up to 13.5 MeV (caveat 4). Do not use.
   * **TENDL-2023 α**: reasonable neutron spectra, similar to but not identical with
     G4TENDL1.4. Cross sections differ by up to 3 %. Almost no γ production at
     3–6 MeV, so the 4.44 MeV line is missing.
   * **JENDL-5 α**: discrete ¹²C levels (MT 50–52, LAW 2) plus a continuum. With
     the added 4.439 MeV line it gives both the neutron spectrum and the correlated
     4.44 MeV photon. **Recommended for AmBe.**
6. The PHP physics constructors use ParticleHP for charged particles only up to
   200 MeV (`maxPHP` in `G4IonPhysicsPHP`), with Binary Cascade above. Data above
   200 MeV are written but not used.

## License

The code is released under the [MIT License](LICENSE). Nuclear data files (ENDF
evaluations, G4TENDL) are not part of this repository and keep their own licences.
