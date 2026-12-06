# Validation

How this code was checked against the calculation of the thesis. The references are outputs of the
original thesis scripts, kept in the thesis data folder (`THESIS_HUB`, written `$HUB`), which is
not public; the tests that read it carry the marker `thesis_data` and are skipped without it.
Results that must reproduce the thesis calculator are compared at `rtol=1e-10`.

| # | What was compared | How to repeat it | Result |
|---|---|---|---|
| V1 | Distributions and totals computed from the d²σ grids saved by the thesis runs at 100, 300 and 500 PeV | `pytest -m thesis_data tests/test_thesis_references.py` | equal to 2×10⁻¹⁶ |
| V2 | Histogram bin edges at 50–500 PeV, against the bins of the thesis outputs (the POWHEG binning) | `pytest tests/test_kinematics.py`, and the same `thesis_data` test | equal |
| V3 | Six coarse YADISM runs (24 × 20 grid: both continuations below the PDF table, a scale point, another member, another energy, CT18NNLO) against the original calculator | `pytest` (two cases), `pytest -m extended` (four more) | identical output files |
| V4 | The 300 PeV production grid (272 × 200 nodes) against the thesis value, 5961.847012812967 pb | the 300 PeV central (about 40 minutes), then `pytest -m full_resolution` | identical output files |
| V5 | A 60 × 60 log-log run at 300 PeV against the same run in the thesis ensemble | run once, 17 Nov 2026 | identical output files |
| V6 | The thesis outputs record no non-finite structure function; this code stops on one | checked once over all thesis outputs | none recorded |
| V7 | Without options the continuation below the PDF table is LHAPDF's, with 272 and 279 x nodes at 300 and 500 PeV | `pytest tests/test_settings.py` | as in the thesis runs |
| V8 | Scale envelope and PDF band at 300 and 500 PeV against the thesis outputs (500 PeV: −8.79/+5.54 % and ±5.07 %) | `pytest -m thesis_data tests/test_uncertainties.py` | equal (`rtol=1e-10` per bin, `1e-9` for the totals) |
| V9 | The 30 production cards rebuilt from the two example cards; the analysis and the PYTHIA steering equal to the files the production used | `pytest tests/test_powheg_cards.py`, with `-m thesis_data` for the production copies | equal |

The calculator computes the four histograms `Q2`, `bjx`, `inel` and `inel_log`; V2–V5 were run when it
also computed three collider-frame histograms that no number in the thesis uses. The tests of V1–V3 and
V7–V9 passed again on 6 Dec 2026; V4, V5 and V6 were run on 16–17 Nov 2026.
