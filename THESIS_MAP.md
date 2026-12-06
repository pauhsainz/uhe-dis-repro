# Thesis ↔ code map

Where each method that the thesis describes for the YADISM side is implemented, how it is checked,
and what the repository does not contain yet. Places in the thesis are given by LaTeX label; their
printed numbers are listed in section 5.

## 1. What the thesis says, and where the code does it

| Thesis statement (label) | Code | Check |
|---|---|---|
| CC cross section, Eq. `eq:cc-xsec`: G_F²/(4πx) · (M_W²/(Q²+M_W²))² · [Y₊F₂ − y²F_L ± Y₋xF₃], + for ν | `cross_section.d2sigma_dx_dq2` | same formula and sign; V1 |
| Kinematics, Eqs. `eq:kinematics`, `eq:q2sxy`: y = Q²/(xs), W² = m_p² + Q²(1−x)/x | `kinematics` module docstring, `PhaseSpace.contains` | `test_kinematics.py` |
| s from the neutrino energy, m_p = 0.938 GeV in both codes (`sec:matched`, App. `app:powheg`) | `Settings.s_gev2` = 2 m_p E_ν + m_p²; `PROTON_MASS_GEV` | equals POWHEG's `Qmax` = s = 938000000.88 GeV² at 500 PeV |
| Cuts Q² ≥ 4, W² ≥ 4 GeV², 0 < x, y ≤ 1; Q²_max = s (`sec:kinematics`, `tab:matched`) | `Settings` defaults, `q2_max_gev2`, `PhaseSpace.contains` | `test_settings.py` |
| x ≥ Q²_min/s = 4.3×10⁻⁹ at 500 PeV (`sec:kinematics`) | `Settings.x_min_kinematic` | 4.264×10⁻⁹ |
| Six YADISM steps (`sec:yadism`, numbered list): set and member; C⊗f; combine into d²σ; integrate with the Jacobian for y; repeat per member and scale point; apply the prescription | steps 1–4: `structure_functions.compute_structure_functions`, `cross_section` steps 1–3 (`dsigma_dy` uses \|dQ²/dy\| = xs); step 5: one `yadism_run` call per member and scale point | steps 1–5; step 6: `uncertainties.pdf_band` (see the band rows below) |
| Grid uniform in ln x and ln Q²; d²σ interpolated linearly (`sec:yadism`, App. `app:numerical-checks`) | `make_interpolator`: linear in (ln x, ln Q²) | V1–V5 |
| 200×200 above the PDF floor, extended at the same density to the kinematic limit: 272×200 at 300 PeV, 279×200 at 500 PeV | `structure_functions.x_nodes`, `q2_nodes` | 279 reproduced; V4 (272) |
| Total = integral of the Q² distribution; the Q², x_B and y totals agree within 0.05% at 500 PeV | `BinnedCrossSections.sigma_total_pb` (sum of the Q² histogram) | 7090.62 / 7094.10 / 7092.31 pb |
| Matched treatment below the PDF floor: LHAPDF's continuation, as in POWHEG (`sec:yadism`, `sec:agree`) | `below_pdf_grid="lhapdf_continuation"` (default) | V4, V7 |
| Log-log alternative: d²σ extended **linearly in ln x** below the floor; −0.37% on the total at 500 PeV (App. `app:numerical-checks`, `sec:agree`) | `below_pdf_grid="loglog"`: grid stops at the floor, `make_interpolator` extrapolates | V5 |
| 60×60 grids about 1% high; used only for ratios to a 60×60 central (App. `app:numerical-checks`) | `VARIANTS["coarse60"]` | +0.96 to +1.04% at 50–500 PeV; bands within 0.04 pp |
| Theory: ZM-VFNS, α_s(M_Z) = 0.118 evolved by EKO, m_b = 4.92 GeV, full CKM, TMC on, G_F, M_W (`tab:matched`) | `theory_card.yaml`, `structure_functions.theory_card` | `test_settings.py` (M_W, G_F) |
| Top decoupled with m_t = 10⁷ GeV; missing top from FFNS5 + massive top (`sec:top`) | `top="none"` / `"massive_ffns5"` / `"control_ffns5"` | scheme change alone: 1×10⁻⁵ % |
| Any-charm fraction from YADISM: charm on either leg (`sec:charm`) | `sf_flavor="charm"`, a subset of the total, never summed with other flavours | — |
| Histograms on the POWHEG bins: 61 log bins in Q², 81 log bins in x_B and y above 10 PeV, 100 linear bins in y (`sec:frames`) | `kinematics.histogram_edges` | `test_bin_edges_at_every_scan_energy` |
| Lab-frame E_h panels = the log-y distribution with a relabelled axis (`sec:frames`) | histogram `inel_log` | — |
| Seven-point scale envelope, Eq. `eq:envelope`: min and max over the seven points, per bin and for the total (`sec:scale`) | `uncertainties.scale_envelope` | V8: thesis outputs at 300 and 500 PeV, `rtol=1e-10`; −8.79/+5.54 % at 500 PeV |
| PDF band at 68.27 % CL with each set's LHAPDF prescription; members summed over bins before combining (`sec:pdf`, Eq. `eq:symmhessian`) | `uncertainties.pdf_band` | V8; ±5.07 % at 500 PeV; Eq. `eq:symmhessian` in `test_uncertainties.py` |
| POWHEG run cards, seeds and the settings of Table `tab:card` (App. `app:powheg`) | `powheg/cards/` (two example cards), `powheg/README.md` (the rules for the other cards) | `test_powheg_cards.py` (the examples; with `-m thesis_data`, all 30 production cards rebuilt from them) |
| PYTHIA: dipole recoil, QED off, decays off, `pTmaxMatch = 2`, Monash (`sec:powheg`, App. `app:powheg`) | card keys `py8shower`, `py8QED`, `py8had`; `powheg/main31.cmnd`; DIS_v `py8/pythia83F77.cc` | card keys tested; interface read on 3 Dec |
| POWHEG histograms on the same bins as YADISM (`sec:frames`) | `powheg/pwhg_analysis_forwardhadron.f` (deployed sha256 `d467eefd…`) | hash tested; edges via `test_bin_edges_at_every_scan_energy` |

## 2. Names that differ between the thesis and the code

| Thesis | Code | Note |
|---|---|---|
| x_B | `x` | Bjorken x |
| "matched", LHAPDF continuation | `lhapdf_continuation` | default |
| "log-log" | `loglog` | the name refers to the axes (ln x, ln Q²), not to ln d²σ |
| E_h in figures (target rest frame, = yE_ν) | `inel_log` relabelled | |
| collider-frame E_ℓ, E_h, θ (`sec:frames`) | — | booked by the POWHEG analysis only; no quoted number uses them, so the calculator does not compute them |
| P (POWHEG), Y (YADISM) | — | the POWHEG side is not in the repository yet |

## 3. In the thesis but not in the repository yet

These are described in the thesis and computed by the thesis-hub scripts, but have no code here:

- the PDF-variance share by region (App. `app:variance`, `eq:pdf-variance-share`);
- reading and combining the POWHEG outputs: central, scale and PDF bands from the stored weights,
  the between-seed error (App. `app:numerical-checks`, `app:powheg`). The cards and the analysis that produced those outputs are in `powheg/`;
- the final-state samples (Chapter 5) and the validation runs (`sec:validation`);
- the figure scripts, which stay in the thesis analysis folder (App. `app:reproducibility`).

When they are written, add their rows to §1.

## 4. How to verify

```
export LHAPDF_DATA_PATH=/path/to/share/LHAPDF
pytest -q                 # 49 tests, about 2 minutes (two coarse YADISM runs)
pytest -q -m thesis_data  # the 11 of them that compare with the thesis outputs (need $HUB)
```

All 49 passed on 6 Dec 2026; without the thesis data folder 38 pass and the 11 are skipped.

## 5. Thesis labels and their printed numbers

| Label | In the thesis |
|---|---|
| `app:numerical-checks` | Appendix B, "Numerical checks" |
| `app:powheg` | Appendix C, "Running POWHEG at ultra-high energies" |
| `app:reproducibility` | Appendix D, "Reproducibility, and running YADISM at ultra-high energies" |
| `app:variance` | Section A.4, "PDF variance by region" |
| `eq:cc-xsec` | Eq. (2.6) |
| `eq:envelope` | Eq. (4.2) |
| `eq:kinematics` | Eq. (2.3) |
| `eq:pdf-variance-share` | Eq. (A.1) |
| `eq:q2sxy` | Eq. (2.4) |
| `eq:symmhessian` | Eq. (4.3) |
| `sec:agree` | Section 4.1, "A remarkable level of agreement" |
| `sec:charm` | Section 5.2, "Charm is nearly half of the events" |
| `sec:frames` | Section 3.4, "Frame choice and numerical (in)stability" |
| `sec:kinematics` | Section 2.2, "Deep inelastic scattering lets us look inside of a proton" |
| `sec:matched` | Section 3.5, "Matched settings" |
| `sec:pdf` | Section 4.2.3, "The PDF uncertainty" |
| `sec:powheg` | Section 3.3, "POWHEG-BOX-RES and PYTHIA8" |
| `sec:scale` | Section 4.2.2, "Missing higher order uncertainty" |
| `sec:top` | Section 4.2.1, "The missing top" |
| `sec:validation` | Section 3.7, "Validation against an established result" |
| `sec:yadism` | Section 3.2, "YADISM" |
| `tab:card` | Table C.1 |
| `tab:matched` | Table 3.1 |
| `tab:numbers300` | Table A.3 |
