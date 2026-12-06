"""Comparisons that read the thesis data folder (skipped when it is absent).

    pytest -m thesis_data
"""
import json

import numpy as np
import pytest

from uhedis.cross_section import binned_cross_sections_from_d2sigma
from uhedis.histogram import OBSERVABLES, read_run
from uhedis.kinematics import PhaseSpace, histogram_edges
from uhedis.settings import Settings, apply_variants, parse_energy

RESULTS = "analytical-calculator/results"


@pytest.mark.thesis_data
@pytest.mark.parametrize("energy", ["100PeV", "300PeV", "500PeV"])
def test_distributions_from_the_saved_d2sigma_grids(thesis_hub, energy):
    """The production runs that saved d2sigma on its 200 x 200 grid (log-log treatment).

    Feeding that grid to this code must give the histograms the original code wrote in the
    same run. This isolates everything after YADISM and is deterministic.
    """
    run_dir = (thesis_hub / RESULTS / "analytical_collider_mode_2d_200" / "CC" / "nu-p" / energy
               / "NLO_running" / "93100" / "member_0000")
    saved = np.load(run_dir / "xs_2d_xQ2.npz")
    settings = apply_variants(Settings(e_nu_gev=parse_energy(energy)), "loglog")
    assert float(saved["s_GeV2"]) == settings.s_gev2
    assert float(saved["Q2max_GeV2"]) == settings.q2_max_gev2

    result = binned_cross_sections_from_d2sigma(
        saved["xgrid"], saved["Q2grid"], saved["d2sigma_dx_dQ2_pb_per_GeV2"], settings)

    expected = read_run(run_dir)
    for name in OBSERVABLES:
        np.testing.assert_allclose(result.histograms[name].sigma_pb, expected[name].sigma_pb,
                                   rtol=1e-10, atol=1e-30, err_msg=name)
    summary = json.loads((run_dir / "metadata_master.json").read_text())["sigma_total_summary"]
    assert result.sigma_total_pb == pytest.approx(summary["sigma_total_Q2_marginal_pb"], rel=1e-12)
    assert result.sigma_grid_trapezoid_pb == pytest.approx(
        summary["sigma_total_grid_trapezoid_pb"], rel=1e-12)


@pytest.mark.thesis_data
@pytest.mark.parametrize("energy", ["50PeV", "100PeV", "200PeV", "300PeV", "500PeV"])
def test_bin_edges_at_every_scan_energy(thesis_hub, energy):
    run_dir = (thesis_hub / RESULTS / "analytical_collider_mode" / "CC" / "nu-p" / energy
               / "NLO_running" / "93100" / "member_0000")
    edges = histogram_edges(PhaseSpace.from_settings(Settings(e_nu_gev=parse_energy(energy))))
    for name, expected in read_run(run_dir).items():
        np.testing.assert_allclose(edges[name][:-1], expected.lo, rtol=1e-10, atol=0, err_msg=name)
        np.testing.assert_allclose(edges[name][1:], expected.hi, rtol=1e-10, atol=0, err_msg=name)
