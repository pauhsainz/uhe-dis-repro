# Conventions

Proposed on 16 Nov 2026 and kept on 3 Dec, with the aim of making everything as simple and
clear as possible. The example that shows them in use is `examples/q2_marginal.py`; the modules to
read first are `uhedis/settings.py`, `kinematics.py`, `structure_functions.py`, `cross_section.py`
and `uncertainties.py`, in that order.

## Code

- **Plain functions with explicit inputs.** A function takes arrays and numbers and returns arrays
  and numbers. Reading files, the command line and printing live in `yadism_run.py` and the examples,
  not in the numerical functions.
- **Names say what the quantity is and carry its unit:** `sigma_pb`, `q2_gev2`, `e_nu_gev`,
  `w2_min_gev2`, `beam_energy_gev`. Dimensionless quantities have no suffix (`x`, `y`, `xi_r`).
- **Three small data holders, no class hierarchy:** `Settings` (inputs of a calculation),
  `StructureFunctionGrid` (what YADISM returned), `Histogram` (what is compared and plotted).
  `PhaseSpace` bundles the four cuts and s, because every integral needs all of them.
- **The order of the code follows the order of the physics.** Each module starts with the
  equations it implements. A comment explains a choice that is not obvious (why m_p = 0.938, why
  the booking edge is 1.001 × the cut); it does not narrate the code.
- **Errors instead of repairs.** Non-finite structure functions, mismatched bin edges, or a run
  directory holding other settings stop the program with a message that says what to do. The one
  silent operation kept from the thesis code, setting negative d²σ to zero, is counted and written
  to `metadata.json`.
- **Nothing unused.** No option exists unless an accepted thesis result needs it.

## Numbers

- **A histogram holds bin integrals in pb,** never densities. Divide by the width only to plot.
- **Files keep the thesis format:** `xs_<observable>.csv` with `bin_lo, bin_hi, sigma_bin_cm2`.
- **The total cross section is the sum of the Q² histogram.** The x_B-histogram sum and the 2D
  trapezoid are available under their own names and are never called "the total".
- **Observable names are POWHEG's histogram names:** `Q2`, `bjx`, `inel`, `inel_log` (the analysis
  also books the collider-frame `El`, `Eh`, `theta_log`, which the calculator does not compute).
- **Bin-by-bin comparisons require identical edges** (relative 1e-6). Nothing is rebinned.
- **Below the PDF grid, the default is `lhapdf_continuation`** ("matched"). `loglog` must be
  asked for. Every output states which one it used; figure labels are
  `matched (LHAPDF continuation)` and `log-log (d²σ grid extrapolation)`.
- **Scale points** are named by POWHEG's two-character tags (μ_R factor, then μ_F factor, `H` = ½).
- **Uncertainty components are never combined.**

## Files and data

- **One run, one directory,** in the layout of the thesis trees:
  `<root>/CC/<nu-p>/<300PeV>/<NLO>_running/<LHAPDF id>/member_<NNNN>[/scale_<tag>]/`.
  `metadata.json` is written last, so its presence marks a complete run.
- **One root per treatment, flavour and top option.** A directory never mixes them.
- **No data location is built into the code.** Functions take directories; `THESIS_HUB` is used
  only by the tests, as a default for the local checkout.
- **Tracked files contain no machine paths** and no large or private data. Fixtures are small.

## Tests

- `pytest` runs in a few minutes: fixtures, plus two one-minute YADISM runs when the PDF set is
  installed. Without the set (or without `LHAPDF_DATA_PATH` pointing at it) those two are
  skipped, and the skip reason is printed at the end of the run. `-m extended` adds four more coarse runs, `-m thesis_data` the comparisons that need
  the thesis folder, `-m full_resolution` the check of a 40-minute production-grid run.
- Tolerances are `rtol=1e-10` for results that must reproduce the thesis calculator. Anything
  looser is explained in `VALIDATION.md`.
