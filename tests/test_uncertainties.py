"""Scale envelopes and PDF bands (uhedis/uncertainties.py)."""
import csv

import numpy as np
import pytest

from uhedis.histogram import OBSERVABLES, Histogram, read_csv
from uhedis.settings import SCALE_POINTS
from uhedis.uncertainties import pdf_band, read_members, read_scale_points, scale_envelope


def histogram(values):
    edges = np.arange(len(values) + 1, dtype=float)
    return Histogram(lo=edges[:-1], hi=edges[1:], sigma_pb=np.asarray(values, dtype=float))


def require_pdf_set(name):
    lhapdf = pytest.importorskip("lhapdf")
    if name not in lhapdf.availablePDFSets():
        pytest.skip(f"LHAPDF set {name} is not installed")
    return lhapdf


def test_scale_envelope_is_the_lowest_and_highest_point():
    values = {tag: [10.0 + i, 20.0 - i] for i, tag in enumerate(SCALE_POINTS)}
    band = scale_envelope({tag: histogram(v) for tag, v in values.items()})
    np.testing.assert_array_equal(band.lower_pb, [10.0, 14.0])
    np.testing.assert_array_equal(band.upper_pb, [16.0, 20.0])
    # The total is the envelope of the seven totals, not the sum of the per-bin edges.
    assert band.total_lower_pb == band.total_upper_pb == 30.0


def test_pdf_band_of_a_symmetric_hessian_set():
    lhapdf = require_pdf_set("PDF4LHC21_40")
    n_members = lhapdf.getPDFSet("PDF4LHC21_40").size            # 41: central + 40 eigenvectors
    rng = np.random.default_rng(1)
    shifts = rng.normal(0.0, 1.0, size=(n_members, 2))
    shifts[0] = 0.0
    members = [histogram([100.0 + a, 50.0 + b]) for a, b in shifts]
    band = pdf_band("PDF4LHC21_40", members)
    # Eq. eq:symmhessian: half-width = sqrt(sum_k (sigma_k - sigma_0)^2), in each bin ...
    np.testing.assert_allclose(band.upper_pb - band.central_pb,
                               np.sqrt((shifts**2).sum(axis=0)), rtol=1e-12)
    # ... and for the total, from the summed bins of each member.
    assert band.total_upper_pb - band.total_central_pb == pytest.approx(
        np.sqrt((shifts.sum(axis=1)**2).sum()), rel=1e-12)


MATCHED = "analytical-calculator/results/analytical_extrap_variants/lhapdf_continuation"
# Integrated bands of the thesis (sec:scale, sec:pdf, tab:numbers300): scale lower, scale upper, PDF half-width [%].
THESIS_BANDS = {"300PeV": (-8.285, 5.231, 4.463), "500PeV": (-8.791, 5.538, 5.072)}


@pytest.mark.thesis_data
@pytest.mark.parametrize("energy", sorted(THESIS_BANDS))
def test_bands_equal_the_thesis_outputs(thesis_hub, energy):
    """The bands of the matched calculation, as written by the original thesis code."""
    require_pdf_set("PDF4LHC21_40")
    set_dir = thesis_hub / MATCHED / "CC/nu-p" / energy / "NLO_running/93100"
    central_dir = set_dir / "member_0000"
    for observable in OBSERVABLES:
        scale = scale_envelope(read_scale_points(central_dir, observable))
        pdf = pdf_band("PDF4LHC21_40", read_members(set_dir, 41, observable))
        for band, kind in ((scale, "scale"), (pdf, "pdf")):
            expected_lower = read_csv(central_dir / f"xs_{observable}_{kind}min.csv").sigma_pb
            expected_upper = read_csv(central_dir / f"xs_{observable}_{kind}max.csv").sigma_pb
            np.testing.assert_allclose(band.lower_pb, expected_lower, rtol=1e-10, atol=0)
            np.testing.assert_allclose(band.upper_pb, expected_upper, rtol=1e-10, atol=0)

    # The totals (Q2 histogram): against the thesis summary file and the quoted values.
    with open(thesis_hub / MATCHED / f"pdf_uncertainty_summary_93100_{energy}.csv") as summary_file:
        summary = {row["observable"]: row for row in csv.DictReader(summary_file)}
    pdf_lower, pdf_upper = pdf_band("PDF4LHC21_40", read_members(set_dir, 41, "Q2")).total_percent()
    assert pdf_upper == pytest.approx(float(summary["Q2"]["pdf_unc_plus_pct"]), rel=1e-9)
    assert -pdf_lower == pytest.approx(float(summary["Q2"]["pdf_unc_minus_pct"]), rel=1e-9)
    scale_lower, scale_upper = scale_envelope(read_scale_points(central_dir, "Q2")).total_percent()
    assert (round(scale_lower, 3), round(scale_upper, 3), round(pdf_upper, 3)) == THESIS_BANDS[energy]
