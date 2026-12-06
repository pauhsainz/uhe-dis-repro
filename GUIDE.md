# Guide: running the code, reproducing the thesis, making your own calculations

For people who want to use this repository. AI agents should also read `AGENTS.md`.

Contents: 1. Setup · 2. How the calculation works · 3. Reproducing the thesis numbers ·
4. Your own YADISM calculations · 5. Your own POWHEG runs · 6. Comparing POWHEG with YADISM ·
7. Pitfalls

## 1. Setup

```
conda env create -f environment.yml
conda activate uhe-dis-repro
pip install -e .
lhapdf install PDF4LHC21_40 CT18NNLO NNPDF40_nnlo_as_01180
```

If the PDF sets are already installed elsewhere, point LHAPDF at them instead:
`export LHAPDF_DATA_PATH=/path/to/share/LHAPDF`. Then check the installation:

```
pytest          # about two minutes; two of the tests run YADISM on a coarse grid
```

A test that needs a PDF set you have not installed is skipped, and the reason is printed at the end.
YADISM and EKO print many log lines while they run, including a `CRITICAL` message that NaNs were set
to zero; it appears in every run and is expected.

**Run one calculation at a time.** A full-resolution run takes about 40 minutes and most of a
laptop's memory.

## 2. How the calculation works

```
Settings  ->  YADISM: F2, FL, xF3 on an (x, Q2) grid  ->  d2sigma/dx dQ2  ->  dsigma/dQ2, dsigma/dx, dsigma/dy
          ->  integrals over the bins of the POWHEG analysis  ->  xs_Q2.csv, xs_bjx.csv, xs_inel.csv, xs_inel_log.csv
several runs (scale points, PDF members)  ->  scale envelope and PDF band
```

| Step | Module | Thesis |
|---|---|---|
| all inputs of one calculation, with the thesis baseline as default | `uhedis/settings.py` | Table `tab:matched` |
| the (x, Q²) grid and the YADISM call; what happens below the PDF table | `uhedis/structure_functions.py` | Section `sec:yadism` |
| d²σ/dx dQ², the one-dimensional distributions, bin integrals | `uhedis/cross_section.py` | Eq. `eq:cc-xsec` |
| cuts and histogram bin edges | `uhedis/kinematics.py` | Section `sec:kinematics` |
| scale envelope and PDF band | `uhedis/uncertainties.py` | Sections `sec:scale`, `sec:pdf` |
| one run from the command line, written to disk | `uhedis/yadism_run.py` | — |

`examples/q2_marginal.py` walks through the middle steps in sixty lines, on structure functions
stored in `tests/fixtures/`. Read it first if you want to understand the code.

A histogram always holds the **cross section integrated over each bin** (pb in memory, cm² in the
CSV files), never a density. The total cross section is the sum of the Q² histogram.

## 3. Reproducing the thesis numbers

All for charged-current ν_e p at NLO, PDF4LHC21_40, with LHAPDF's continuation below the PDF table
(the defaults). Each command writes one directory under `--out-root`:
`CC/nu-p/<energy>/NLO_running/<LHAPDF id>/member_<NNNN>[/scale_<tag>]/`.

### The central cross section

```
python -m uhedis.yadism_run --energy 500PeV --out-root outputs/matched      # about 40 minutes
```

prints `sigma_total = 7090.61838609351 pb` (thesis Section `sec:agree`: 7090.6 pb). At 300 PeV
the same command gives 5961.847012812967 pb.

### The scale envelope and the PDF band

Six more scale points and forty more PDF members, one after the other (about 30 hours at full
resolution):

```
for tag in H1 HH 12 22 1H 21; do
  python -m uhedis.yadism_run --energy 500PeV --out-root outputs/matched --scale $tag
done
for member in $(seq 1 40); do
  python -m uhedis.yadism_run --energy 500PeV --out-root outputs/matched --member $member
done
python -m uhedis.uncertainties outputs/matched/CC/nu-p/500PeV/NLO_running/93100 --pdf-set PDF4LHC21_40
```

The last command prints the envelope, −8.79 / +5.54 %, and the PDF band, ±5.07 % (300 PeV:
−8.29 / +5.23 % and ±4.46 %). For a faster look, add `--n-x 60 --n-q2 60` to every command: the
absolute cross section is then about 1% high, but the bands agree with the full grid to within
0.04 percentage points.

### Other numbers of the thesis

| Thesis number | Change to the commands above |
|---|---|
| the energy scan, 50–300 PeV | `--energy 50PeV` (100PeV, 200PeV, 300PeV) |
| CT18NNLO and NNPDF4.0 | `--pdf-set CT18NNLO` (members 0–58) or `--pdf-set NNPDF40_nnlo_as_01180` (0–100) |
| the log-log continuation below the PDF table (Appendix `app:numerical-checks`) | `--below-pdf-grid loglog --out-root outputs/loglog`: 7064.39 pb at 500 PeV, 0.37% below the default |
| the charm fraction R_c (Section `sec:charm`) | `--sf-flavor charm --out-root outputs/charm`; R_c is its total divided by the inclusive total (0.467 at 500 PeV) |
| the missing top (Section `sec:top`) | `--top massive_ffns5 --out-root outputs/top`, divided by the default total: +9.1% at 500 PeV |

Use a separate `--out-root` for each treatment, flavour or top option: one directory tree never
mixes them, and the program refuses to overwrite a run made with other settings.

The POWHEG numbers (P/Y, the POWHEG bands, seeds, final-state observables) come from the generator
samples; the cards that produced them are in `powheg/` (section 5). The code that reads their
outputs is not in this repository yet.

## 4. Your own YADISM calculations

### From the command line

`python -m uhedis.yadism_run --help` lists every option:

| Option | Values | Note |
|---|---|---|
| `--energy` | e.g. `1EeV`, `50TeV`, `2e7` (GeV) | neutrino energy in the proton rest frame; Q²_max = s follows |
| `--pdf-set`, `--member` | any installed LHAPDF set; member 0 is the central one | a band needs every member |
| `--scale` | `11` (central), `H1`, `HH`, `12`, `22`, `1H`, `21` | factor on μ_R, then on μ_F; `H` = ½ |
| `--projectile` | `neutrino`, `antineutrino` | |
| `--target` | `proton`, `neutron` | an isoscalar nucleon is the average of the two (same bins) |
| `--order` | `0`, `1`, `2` | LO, NLO, NNLO coefficient functions |
| `--below-pdf-grid` | `lhapdf_continuation`, `loglog` | matters only for sets whose table ends above the kinematic x_min |
| `--n-x`, `--n-q2` | grid nodes; 200 × 200 is the thesis grid | 24 × 20 takes a minute; 60 × 60 is about 1% high |
| `--sf-flavor` | `total`, `charm`, `light`, `bottom`, `top` | a flavour is a tagged subset of the total: never add flavours up |
| `--top` | `none`, `massive_ffns5`, `control_ffns5` | |

The lepton flavour does not enter: at NLO in QCD the lepton is massless, so ν_μ and ν_τ give the
same result as ν_e.

### From Python, for anything the command line does not offer

The cuts, for example, are fields of `Settings` without a command-line option:

```python
from uhedis.settings import Settings
from uhedis.yadism_run import run

settings = Settings(e_nu_gev=1e9, q2_min_gev2=10.0, w2_min_gev2=4.0, n_x=60, n_q2=60)
run(settings, "outputs/my_cuts")        # writes the histograms, the structure functions and metadata.json
```

For a number without files, use
`binned_cross_sections(compute_structure_functions(settings), settings).sigma_total_pb`
(from `uhedis.cross_section` and `uhedis.structure_functions`). `uhedis.histogram.read_run(directory)`
reads a finished run back.

### Changing the physics

| You want | Where |
|---|---|
| other masses, CKM, α_s, scheme | `uhedis/theory_card.yaml` (its header lists the fields the code overwrites) |
| a new named combination of settings | `VARIANTS` in `uhedis/settings.py` |
| a new histogram | its edges in `kinematics.histogram_edges`, a `dsigma_d...` function and an entry in `cross_section.binned_cross_sections_from_d2sigma`, its name in `histogram.OBSERVABLES`. To compare with POWHEG, the analysis must book the same edges |
| neutral-current DIS or charged leptons | not supported: the observable card asks YADISM for `CC` and `d2sigma_dx_dq2` is the charged-current formula with the W propagator. Both would have to change |

After any change, run `pytest`; the thesis-reproduction tests must still pass unless you changed
the physics on purpose.

## 5. Your own POWHEG runs

The generator is POWHEG-BOX-RES (SVN r4081, https://powhegbox.mib.infn.it) with the neutrino DIS
process `DIS_v` (arXiv:2407.03894), showered by PYTHIA 8.312; install those first, then add the
thesis analysis as described in `powheg/README.md`.
Start from one of the two example cards in `powheg/cards/` (500 PeV, PDF4LHC21_40; the nominal run
and the PDF reweighting run). `powheg/README.md` says which lines to change for another energy, PDF
set, uncertainty, neutrino, target or shower setting, with the code that writes the energy lines and
the weight list; those rules rebuild every card the thesis used.

Run the stages of a run with many seeds in order (`parallelstage` 1 to 4), each for all seeds. As
the Monte Carlo error of a total, the thesis quotes the standard error of the mean over the seeds
(Appendix `app:powheg`).

## 6. Comparing POWHEG with YADISM

The analysis books its histograms with the same edges as `uhedis.kinematics.histogram_edges` and
writes them to `pwhg_analysis_binning.dat` at run time. Compare bin by bin only when
`uhedis.histogram.same_binning` is true; never rebin. P/Y is then the ratio of bin integrals, and the
integrated P/Y the ratio of the sums of the Q² histograms. The scale envelope and the PDF band are
kept apart: they are never added.

## 7. Pitfalls

- **Below the PDF table.** PDF4LHC21's table ends at x = 1.0156 × 10⁻⁶, above the smallest x of
  these energies. The default (`lhapdf_continuation`) is what POWHEG does; `loglog` extends
  d²σ itself linearly in ln x and gives 0.19% (300 PeV) to 0.37% (500 PeV) less.
- **Coarse grids** are about 1% high in the absolute cross section; use them only for ratios to a
  central computed on the same grid.
- **Memory and time:** one full-resolution run at a time; a run that is interrupted is simply
  started again (finished runs are skipped).
