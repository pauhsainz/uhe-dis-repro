# uhe-dis-repro

Charged current neutrino deep inelastic scattering at 50–500 PeV: the code and inputs behind the
numbers of the MSc thesis *Ultra High Energy Neutrino Deep Inelastic Scattering Simulations*
(P. Hernandez Sainz, University of Amsterdam and Vrije Universiteit Amsterdam, Nikhef, 2026), which
compares the event generator POWHEG-BOX + PYTHIA8 with an independent NLO calculation built on
YADISM structure functions.

## What is here

| Part | What it does |
|---|---|
| `uhedis/` | the YADISM-based calculation: settings, structure functions, d²σ/dx dQ², the distributions in Q², x and y, bin integrals, scale envelopes and PDF bands |
| `powheg/` | two example POWHEG input cards with the rules that give every other card of the thesis, the analysis (histogram booking), the PYTHIA steering and the one build change to the `DIS_v` process |
| `examples/q2_marginal.py` | the calculation step by step, on a stored coarse grid (seconds, no PDF set needed) |
| `tests/` | checks against the original thesis code and outputs |

The POWHEG and PYTHIA programs themselves are not included, and this repository does not generate
events. Reading the POWHEG outputs, the final-state samples and the scripts for the remaining
quoted numbers are not included yet (`THESIS_MAP.md`, §3).

## Quick start

```
conda env create -f environment.yml && conda activate uhe-dis-repro && pip install -e .
lhapdf install PDF4LHC21_40                       # or: export LHAPDF_DATA_PATH=/path/to/share/LHAPDF
python examples/q2_marginal.py                    # a few seconds
python -m uhedis.yadism_run --energy 500PeV --n-x 24 --n-q2 20 --out-root outputs/coarse   # about a minute
pytest                                            # about two minutes
```

The coarse run should print `sigma_total = 7816.89391060804 pb`; its grid is deliberately coarse,
about 10% above the full-grid result, 7090.6 pb (`GUIDE.md`, section 3). YADISM and EKO print many
log lines, including a `CRITICAL` message that NaNs were set to zero: it appears in every run and is
expected. `environment.yml` was tested on macOS (Apple silicon); the same versions exist for Linux.

Some tests compare with the outputs of the original thesis scripts, which are kept in the thesis
data folder (`THESIS_HUB`, written `$HUB` in the documents). That folder is not public, so those
tests are skipped in a fresh clone, and `pytest -rs` says so: a skipped comparison is not a passed
one. The stored fixtures in `tests/fixtures/` cover the rest.

Places in the thesis are given by their LaTeX labels (for example `sec:yadism`); `THESIS_MAP.md`
lists their printed numbers.

## Which document to read

| You want to | Read |
|---|---|
| run the code, reproduce the thesis numbers, or compute something different | `GUIDE.md` |
| make POWHEG cards for another energy, PDF set or setting | `powheg/README.md` |
| work on this repository as an AI agent | `AGENTS.md` |
| find where a statement of the thesis is implemented | `THESIS_MAP.md` |
| know the naming, units and file rules | `CONVENTIONS.md` |
| see how each piece was checked against the thesis | `VALIDATION.md` |

## How this repository was made

The scripts, run cards and steering files of the thesis were collected, compiled and laid out, with
the help of Anthropic's Claude Opus 5.5 and Fable 5.1 models, in a format that we hope will be easy
for both humans and agents to read and implement. Every result the code reproduces is checked
against the original thesis outputs (`VALIDATION.md`).

## Citing and licence

If you use this code, please cite the thesis (`CITATION.cff`). The code and documents are released
under the MIT licence (`LICENSE`). `powheg/main31.cmnd` is PYTHIA's example steering file for
POWHEG events (PYTHIA is distributed under the GNU GPL, version 2 or later) with the settings of the
thesis, and `uhedis/theory_card.yaml` started from an NNPDF theory card; its header says which
fields are template leftovers.
