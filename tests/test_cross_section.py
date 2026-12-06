"""The steps after YADISM, tested on a stored coarse structure-function grid.

`fixtures/coarse/PDF4LHC21_40_m0_300PeV_matched/` holds F2, FL, xF3 for PDF4LHC21_40 member 0 at 300 PeV
(24 x nodes above the PDF floor, 20 Q2 nodes, matched treatment) and, as expected values,
the histograms written by the original thesis calculator for the same settings.
"""
import json

import numpy as np
import pytest

from uhedis.cross_section import binned_cross_sections, d2sigma_dx_dq2, integrate_over_bins
from uhedis.histogram import OBSERVABLES, read_run
from uhedis.settings import Settings
from uhedis.structure_functions import StructureFunctionGrid

from conftest import FIXTURES

COARSE = FIXTURES / "coarse" / "PDF4LHC21_40_m0_300PeV_matched"
COARSE_SETTINGS = Settings(e_nu_gev=3e8, n_x=24, n_q2=20)


@pytest.fixture(scope="module")
def coarse_result():
    grid = StructureFunctionGrid.load(COARSE / "structure_functions.npz")
    return binned_cross_sections(grid, COARSE_SETTINGS)


@pytest.mark.parametrize("name", OBSERVABLES)
def test_histograms_equal_the_original_calculator(coarse_result, name):
    expected = read_run(COARSE)[name]
    np.testing.assert_allclose(coarse_result.histograms[name].sigma_pb, expected.sigma_pb,
                               rtol=1e-10, atol=1e-30)


def test_total_is_the_sum_of_the_q2_histogram(coarse_result):
    expected = json.loads((COARSE / "expected.json").read_text())
    assert coarse_result.sigma_total_pb == coarse_result.histograms["Q2"].total_pb
    assert coarse_result.sigma_total_pb == pytest.approx(expected["sigma_total_pb"], rel=1e-10)
    assert coarse_result.sigma_grid_trapezoid_pb == pytest.approx(
        expected["sigma_grid_trapezoid_pb"], rel=1e-10)


def test_all_histograms_integrate_to_the_same_total(coarse_result):
    # On this coarse grid the histograms agree to a few percent (0.04% on the thesis grid).
    for name in OBSERVABLES:
        assert coarse_result.histograms[name].total_pb == pytest.approx(
            coarse_result.sigma_total_pb, rel=0.05)


def test_d2sigma_formula_at_one_point():
    s, x, q2 = 1.0e6, 0.1, 1.0e4
    f2, fl, xf3 = 2.0, 0.1, 0.5
    y = q2 / (x * s)                                    # 0.1
    bracket_nu = (1 + (1 - y)**2) * f2 - y**2 * fl + (1 - (1 - y)**2) * xf3
    bracket_nubar = (1 + (1 - y)**2) * f2 - y**2 * fl - (1 - (1 - y)**2) * xf3
    prefactor = (1.16637e-05**2 / (4 * np.pi * x) * (80.385**2 / (q2 + 80.385**2))**2
                 * 0.3893793656e9)
    grid = [np.array([[v]]) for v in (f2, fl, xf3)]
    for projectile, bracket in (("neutrino", bracket_nu), ("antineutrino", bracket_nubar)):
        value, n_negative = d2sigma_dx_dq2(*grid, np.array([x]), np.array([q2]), s, projectile)
        assert value[0, 0] == pytest.approx(prefactor * bracket, rel=1e-14) and n_negative == 0


def test_negative_d2sigma_is_set_to_zero_and_counted():
    grid = [np.array([[-1.0, 1.0]]), np.zeros((1, 2)), np.zeros((1, 2))]
    value, n_negative = d2sigma_dx_dq2(*grid, np.array([0.1]), np.array([10.0, 20.0]), 1e6,
                                       "neutrino")
    assert value[0, 0] == 0.0 and value[0, 1] > 0 and n_negative == 1


def test_non_finite_structure_functions_are_an_error():
    grid = [np.array([[np.nan]]), np.zeros((1, 1)), np.zeros((1, 1))]
    with pytest.raises(ValueError):
        d2sigma_dx_dq2(*grid, np.array([0.1]), np.array([10.0]), 1e6, "neutrino")


def test_bin_integrals_of_a_known_distribution():
    points = np.linspace(0.0, 2.0, 2001)
    density = 3.0 * points**2                           # integral from a to b is b^3 - a^3
    edges = np.array([0.0, 0.5, 1.0, 2.0, 3.0])         # last bin reaches beyond the samples
    np.testing.assert_allclose(integrate_over_bins(points, density, edges),
                               [0.125, 0.875, 7.0, 0.0], atol=2e-6)
