
import numpy as np
import pytest

from uhedis.histogram import OBSERVABLES, read_csv
from uhedis.kinematics import PhaseSpace, histogram_edges
from uhedis.settings import Settings

from conftest import FIXTURES

BASELINE = PhaseSpace.from_settings(Settings(e_nu_gev=3e8))


def test_cuts():
    s = BASELINE.s_gev2
    x = np.array([1e-4, 1e-4, 1e-4, 0.5, 0.999999, 1e-10])
    q2 = np.array([100.0, 3.9, 2e-4 * s, 100.0, 1e-6, 100.0])
    #             inside  Q2<4  y=2        inside W2<4     y>1
    assert BASELINE.contains(x, q2).tolist() == [True, False, False, True, False, False]
    assert BASELINE.x_min == 4.0 / s


def test_edges_have_the_booked_numbers_of_bins():
    edges = histogram_edges(BASELINE)
    assert {name: len(e) - 1 for name, e in edges.items()} == {
        "Q2": 61, "bjx": 81, "inel": 100, "inel_log": 81}
    assert edges["Q2"][0] == 4.0
    assert edges["Q2"][-1] == pytest.approx(1.001 * BASELINE.q2_max_gev2, rel=1e-14)
    assert edges["bjx"][0] == pytest.approx(BASELINE.x_min, rel=1e-14) and edges["bjx"][-1] == 1.0
    assert np.array_equal(edges["inel"], np.arange(101) / 100)


def test_fewer_x_bins_below_10_pev():
    low_energy = PhaseSpace.from_settings(Settings(e_nu_gev=1e5))
    assert len(histogram_edges(low_energy)["bjx"]) - 1 == 61


def test_edges_do_not_depend_on_the_numerical_grid():
    coarse = PhaseSpace.from_settings(Settings(e_nu_gev=3e8, n_x=60, n_q2=60))
    for name, edges in histogram_edges(BASELINE).items():
        assert np.array_equal(edges, histogram_edges(coarse)[name])


@pytest.mark.parametrize("name", OBSERVABLES)
def test_edges_equal_those_of_the_thesis_outputs(name):
    reference = read_csv(FIXTURES / "reference_300PeV_matched" / f"xs_{name}.csv")
    edges = histogram_edges(BASELINE)[name]
    # the files hold 11 significant digits
    np.testing.assert_allclose(edges[:-1], reference.lo, rtol=1e-10, atol=0)
    np.testing.assert_allclose(edges[1:], reference.hi, rtol=1e-10, atol=0)
