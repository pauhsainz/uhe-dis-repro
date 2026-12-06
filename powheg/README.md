# POWHEG-BOX inputs of the thesis

Two example input cards, the analysis (event selection and histograms), the PYTHIA steering and the
build change behind every POWHEG number in the thesis: charged current ν_e p at 50, 100, 200, 300
and 500 PeV, with PDF4LHC21_40 (LHAPDF id 93100), CT18NNLO (14000) and NNPDF4.0 (331100). The
production used 30 cards (five energies, three PDF sets, a nominal and a PDF reweighting run each);
here are two of them, and the table below says which lines to change for the others.
`tests/test_powheg_cards.py` rebuilds all 30 from these two and compares them with the production
copies.

The generator itself is not here: POWHEG-BOX-RES (SVN r4081, https://powhegbox.mib.infn.it) with the
neutrino DIS process `DIS_v` (Git `dbb88b94`; described in arXiv:2407.03894), showered by PYTHIA
8.312. Our copy of `DIS_v` had local changes to its Makefile, included here as a patch, and to its
PYTHIA interface (`py8/main-PYTHIA8.f`, `py8/pythia83F77.cc`), which are not included; the PYTHIA
settings described below are those of our copy.

## Files

| File | What it is |
|---|---|
| `cards/nominal_500PeV_PDF4LHC21.input` | nominal run, 500 PeV, PDF4LHC21_40: the central prediction and the seven scale weights |
| `cards/pdf_reweighting_500PeV_PDF4LHC21.input` | the same run with one weight per PDF error member instead of the scale weights |
| `pwhg_analysis_forwardhadron.f` | the analysis of the thesis samples: the cuts and the histograms compared with YADISM. It was trimmed from a forward-hadron analysis, which in turn started from the analyses that come with `DIS_v`; its header lists what was removed |
| `main31.cmnd` | PYTHIA's example steering file for POWHEG events, read by the shower step (only the `POWHEG:` lines matter here) |
| `DIS_v_Makefile.diff` | our changes to the Makefile of `DIS_v`: it builds this analysis and all three programs. Set `POWHEGPATH` (and the user name in the `whoami` line, which selects `-lstdc++` on Linux) for your machine |

Both are the production cards, with `parallelstage` added and `xgriditeration` set to 1, so that
a run starts at the first of the stages in which POWHEG runs many seeds (the POWHEG-BOX documentation
describes them).

To build: copy the analysis file into the `DIS_v` folder; from the folder that contains `DIS_v`, run
`git apply DIS_v_Makefile.diff` (or `patch -p1 < DIS_v_Makefile.diff`); set `POWHEGPATH` in
`DIS_v/Makefile`; then run `make` in `DIS_v`.

## Which lines to change for what

Start from the nominal example, or from the reweighting example for a PDF uncertainty, and change
only the lines of the row you need.

| You want | Lines | How |
|---|---|---|
| another energy | `ebeam1`, `ebeam2`, `Qmax` | √s / 2 for each beam and `Qmax` = s, with s = 2 m_p E_ν + m_p², m_p = 0.938 GeV, as in the YADISM calculator (code below). `Qmax` takes the value of the upper cut on Q², not on Q, despite its name |
| another PDF set | `lhans1`, `lhans2` | the LHAPDF id of the set (93100, 14000, 331100 in the thesis) |
| the scale uncertainty | none | the nominal example already carries the seven scale weights (`renscfact`, `facscfact` = ½, 1, 2) |
| the PDF uncertainty | the `<weight>` list | a second run from the reweighting example, with one line per error member, `lhapdf` = id + 1 … id + n (n = 40, 58, 100 for the three sets; code below). `rwl_group_events 110` and `lhapdf6maxsets 50` stay as they are |
| more or fewer events | `numevts`, the seeds | 625 000 events per seed, 32 seeds; with `manyseeds 1`, seed j is line j of `pwgseeds.dat` |
| the stages of a run with many seeds | `parallelstage`, `xgriditeration` | stage 1 with `xgriditeration` 1, 2, ..., then stages 2, 3 and 4; each step for all seeds before the next, because it reads the files that every seed wrote in the step before |
| another neutrino | `ih1` | the beam's PDG code: 12 = ν_e (the only one run for the thesis); check the DIS_v documentation for the others |
| a neutron target | `ih2` | 2 = neutron, 1 = proton |
| neutral current | `channel_type`, `vtype` | 4 = neutral current, 3 = charged current; `vtype` selects photon, Z or both. Not used in the thesis, and the YADISM side would need changes too |
| other shower settings | `py8shower`, `py8QED`, `py8had`, `py8MPI` (and `py8tune`) | the last lines of the card; see "PYTHIA settings" below |
| other analysis cuts | `#analysis_W2min`, `#analysis_Wcut 0`, `#Q2min`, `#Q2max` | read by the analysis; the YADISM calculation must use the same cuts |

The energy lines and the weight list, computed exactly as the production cards were:

```python
import math
from uhedis.settings import Settings, parse_energy

s = Settings(e_nu_gev=parse_energy("200PeV")).s_gev2
print(f"ebeam1 {math.sqrt(s) / 2:.10f}d0\nebeam2 {math.sqrt(s) / 2:.10f}d0\nQmax {s:.12f}d0")

pdf_id, n_members = 14000, 58          # CT18NNLO
print("<weight id='1' >default</weight>")
for k in range(1, n_members + 1):
    print(f"<weight id='pdf{k:03d}' > renscfact=1.0 facscfact=1.0 lhapdf={pdf_id + k} </weight>")
```

## Integration settings and seeds

The integration lines (`ncall1`, `itmx1`, the three foldings, `ncall2`, `itmx2`, `nubound`) are
choices about sampling and computing time, not physics; the example card of the process
(`DIS_v/testrun/powheg.input`) uses other values. Each run had 32 seeds of 625 000 events, and the
nominal and reweighting runs of one energy used the same seeds, so their events can be compared one
by one.

## PYTHIA settings

The shower step reads four keys at the end of each card and sets PYTHIA accordingly in
`DIS_v/py8/pythia83F77.cc`:

| Card | PYTHIA |
|---|---|
| `py8shower 1` | dipole shower with `SpaceShower:dipoleRecoil = on`, so the scattered lepton keeps its momentum |
| `py8QED 0` | all QED shower switches off (`SpaceShower:QEDshowerByQ/L`, `TimeShower:QEDshowerByQ/L/Gamma/Other`) |
| `py8had 2` | hadronization on, `HadronLevel:Decay = off` (inclusive samples; π⁰ and π± are also kept stable) |
| `py8MPI 1` | multiparton interactions left at PYTHIA's default (on) |
| (no `py8tune`) | PYTHIA's default tune, Monash |

`main31.cmnd` sets `POWHEG:veto = 1`, `vetoCount = 5`, `pThard = 0` and `pTdef = 1`. With these
hooks the interface sets `SpaceShower:pTmaxMatch = 2` and `TimeShower:pTmaxMatch = 2`: the showers
start at the kinematic limit, and the POWHEG hardness (from `SCALUP` for this prescription) acts as
a veto scale. Keep the interface and the hooks together when reproducing a sample.

## Histograms

The analysis books the total (`sigtot`) and 14 distributions. The thesis compares four of them with
the YADISM calculator (`uhedis/histogram.py`): `Q2`, `bjx`, `inel` and `inel_log`. The others
(`Q`, `xl`, `El`, `Eh`, `theta`, `theta_log`, `ptl`, `etal`, `nuflux`, and `sigtotfull`, the total
before the cuts) are not used by any number in the thesis. At run time the analysis writes its bin
parameters to `pwhg_analysis_binning.dat`; `uhedis.kinematics.histogram_edges` reproduces those
edges at every energy of the scan (`test_bin_edges_at_every_scan_energy`).

The analysis applies the same cuts as the YADISM calculation, on the lepton kinematics:
Q² ≥ 4 GeV², W² ≥ 4 GeV², Q² ≤ s, 0 < x, y ≤ 1.

## Not here

The final-state samples of the thesis (Chapter 5: the same events showered again with
decays on, and a patched analysis) and the validation runs on oxygen at 0.1 PeV (Section
`sec:validation`) have their own cards and patches, which are not part of this repository.
