# Test fixtures

Small, derived from public PDF sets, and safe to share.

- `coarse/<case>/xs_*.csv`: histograms written by the original thesis calculator on a 24 x 20 grid.
  They are the expected values of the coarse tests.
  `coarse/PDF4LHC21_40_m0_300PeV_matched/` also holds `structure_functions.npz`, written by this
  package for the same settings, and `expected.json` with the original code's totals.
- `reference_300PeV_matched/xs_*.csv`: the production-grid result of the original calculator for
  PDF4LHC21_40 member 0 at 300 PeV with the matched treatment (run of 11 Nov 2026, 272 x 200
  nodes). Sum of `xs_Q2.csv`: 5961.847012812967 pb, the value quoted in the thesis.

File format: `bin_lo, bin_hi, sigma_bin_cm2`, the last column being the bin integral in cm2.
