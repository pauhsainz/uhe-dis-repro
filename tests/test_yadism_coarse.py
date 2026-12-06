"""The new calculator against the original thesis calculator, on a 24 x 20 grid.

Each case runs YADISM for about a minute. The expected histograms in `fixtures/coarse/`
were written by the original thesis code. At this grid size both
codes are deterministic, so the comparison is at rtol = 1e-10.
"""
import numpy as np
import pytest

from uhedis.cross_section import binned_cross_sections
from uhedis.histogram import OBSERVABLES, read_run
from uhedis.settings import Settings, apply_variants
from uhedis.structure_functions import compute_structure_functions

from conftest import FIXTURES

COARSE = dict(n_x=24, n_q2=20)
DEFAULT_CASES = {
    "PDF4LHC21_40_m0_300PeV_matched": Settings(e_nu_gev=3e8, **COARSE),
    "PDF4LHC21_40_m0_300PeV_loglog": apply_variants(Settings(e_nu_gev=3e8, **COARSE), "loglog"),
}
EXTENDED_CASES = {
    "PDF4LHC21_40_m0_300PeV_matched_scale1H": Settings(e_nu_gev=3e8, **COARSE).with_scale("1H"),
    "PDF4LHC21_40_m7_300PeV_matched": Settings(e_nu_gev=3e8, pdf_member=7, **COARSE),
    "PDF4LHC21_40_m0_500PeV_matched": Settings(e_nu_gev=5e8, **COARSE),
    "CT18NNLO_m0_300PeV_matched": Settings(e_nu_gev=3e8, pdf_set="CT18NNLO", **COARSE),
}


def check_against_original(case, settings):
    lhapdf = pytest.importorskip("lhapdf")
    if settings.pdf_set not in lhapdf.availablePDFSets():
        pytest.skip(f"LHAPDF set {settings.pdf_set} is not installed")
    result = binned_cross_sections(compute_structure_functions(settings), settings)
    expected = read_run(FIXTURES / "coarse" / case)
    for name in OBSERVABLES:
        np.testing.assert_allclose(result.histograms[name].sigma_pb, expected[name].sigma_pb,
                                   rtol=1e-10, atol=1e-30, err_msg=f"{case}: {name}")


@pytest.mark.yadism
@pytest.mark.parametrize("case", DEFAULT_CASES)
def test_coarse_run_equals_original_calculator(case):
    check_against_original(case, DEFAULT_CASES[case])


@pytest.mark.extended
@pytest.mark.parametrize("case", EXTENDED_CASES)
def test_further_coarse_runs_equal_original_calculator(case):
    check_against_original(case, EXTENDED_CASES[case])


def test_treatments_differ_only_below_the_pdf_floor():
    """Stored outputs of the original code: above the floor matched and log-log agree closely."""
    matched = read_run(FIXTURES / "coarse" / "PDF4LHC21_40_m0_300PeV_matched")["bjx"]
    loglog = read_run(FIXTURES / "coarse" / "PDF4LHC21_40_m0_300PeV_loglog")["bjx"]
    above = matched.lo >= 1.2e-6
    below = matched.hi <= 1.0e-6
    assert matched.sigma_pb[above].sum() == pytest.approx(loglog.sigma_pb[above].sum(), rel=0.02)
    assert matched.sigma_pb[below].sum() != pytest.approx(loglog.sigma_pb[below].sum(), rel=0.02)
