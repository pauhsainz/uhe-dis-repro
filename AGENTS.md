# Guide for AI agents

How to work on this repository without breaking what it reproduces. Humans: `GUIDE.md`.

## Read first, in this order

1. `THESIS_MAP.md`: which thesis statement each function implements, and what is not here yet.
2. `CONVENTIONS.md`: naming, units, files.
3. The code, in physics order: `uhedis/settings.py`, `kinematics.py`, `structure_functions.py`,
   `cross_section.py`, `uncertainties.py`; then `yadism_run.py`, `histogram.py`, `metadata.py`.

`$HUB` means the thesis data folder, `THESIS_HUB`, default `../thesis-hub`. It is not public;
the tests that need it skip without it.

## What this repository is for

To share how the thesis numbers were obtained: the YADISM calculation (`uhedis/`), the POWHEG
cards and analysis (`powheg/`). The analysis code behind the other quoted numbers is not included (`THESIS_MAP.md`, section 3).
Figure scripts are out of scope; they stay in the thesis data folder.

## Rules that protect the results

- **Every change keeps the thesis numbers.** `pytest` (default) and `pytest -m thesis_data` must pass;
  results that reproduce the original code are compared at `rtol=1e-10`. If a number changes on
  purpose, say why in the commit message and add the new check to `VALIDATION.md`.
- **Do not reinterpret the physics in passing.** In particular:
  - the default treatment below the PDF table is `lhapdf_continuation` ("matched");
  - the total cross section is the sum of the Q² histogram;
  - histograms hold bin integrals, never densities; bin-by-bin comparisons need identical edges
    (`histogram.same_binning`) and nothing is rebinned;
  - s = 2 m_p E_ν + m_p² with m_p = 0.938 GeV (not the PDG value), and Q²_max = s;
  - a structure-function flavour (`charm`, ...) is a subset of the total: never sum flavours;
  - scale and PDF uncertainties are never combined; never call LHAPDF's `uncertainty` with
    `alternative=True` (it corrupted the heap in the thesis environment);
  - the "log-log" continuation is linear in ln x for d²σ itself, not a power law.
- **Edit `uhedis/theory_card.yaml` only for a physics reason.**
- **`powheg/` files are the production files, unchanged.** The two example cards, the analysis and
  the steering are byte-identical to the production; the other production cards follow from the
  rules in `powheg/README.md`, which `tests/test_powheg_cards.py` checks. A new production goes in a
  new folder with its own test, never by editing these.
- **One heavy process at a time** on a laptop (a full-resolution YADISM run takes ~40 minutes and
  most of the memory).
- **No machine paths, private data or large files in tracked files.** Outputs go to `outputs/`
  (ignored). Tests that need `$HUB` carry `@pytest.mark.thesis_data` and use the `thesis_hub` fixture.
- **Ask before** pushing, merging to `main`, deleting files, or starting long runs.

## Running the tests

```
conda activate uhe-dis-repro
export LHAPDF_DATA_PATH=/path/to/share/LHAPDF
pytest -q                     # ~2 min, includes two coarse YADISM runs
pytest -q -m thesis_data      # needs $HUB, seconds
pytest -q -m extended         # four more coarse YADISM runs, ~3 min
```

A skipped test is not a passed test: `-rs` prints why each was skipped.

## Common tasks

| Task | How |
|---|---|
| run a calculation | `python -m uhedis.yadism_run --energy ... --out-root outputs/<name>`; options in `GUIDE.md` §4 |
| a new combination of settings | add it to `VARIANTS` in `settings.py`, with a comment saying which result needs it |
| a new setting | a field of `Settings` (with a unit in its name), validated in `__post_init__`, used in `structure_functions.theory_card` or `observable_card`; add it to the CLI only if a result needs it |
| a new histogram | edges in `kinematics.histogram_edges` (must match the POWHEG booking to compare), a `dsigma_d...` function using `_integrate_along_line`, an entry in `binned_cross_sections_from_d2sigma`, the name in `histogram.OBSERVABLES` |
| port a thesis-hub script | find the legacy output it produced, reproduce it at `rtol=1e-10` (or explain the tolerance), add a `thesis_data` test, then rows in `VALIDATION.md` and `THESIS_MAP.md` |
| a POWHEG card for another energy, PDF or process | `powheg/README.md`, "Which lines to change for what"; the s formula is `Settings.s_gev2` |

## Style

Plain functions with explicit inputs; names carry units (`sigma_pb`, `q2_gev2`); each module's
docstring starts with the equations it implements and the thesis labels; comments explain choices,
not code; errors instead of silent repairs; no option that no result needs. Commit messages say
what changed and how it was checked.

## Where the thesis lives

The thesis is cited by LaTeX label; `THESIS_MAP.md` gives the printed numbers. Its source, the
original calculator and the outputs that the `thesis_data` tests compare with are in the thesis data
folder (`$HUB`), which is not public.
