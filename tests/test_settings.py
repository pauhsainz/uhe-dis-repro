import math

import numpy as np
import pytest

from uhedis import settings as S
from uhedis.settings import Settings, apply_variants
from uhedis.structure_functions import interpolation_x_nodes, theory_card, x_nodes
from uhedis.yadism_run import settings_from_command_line

PDF4LHC21_X_MIN = 1.01563e-06   # lowest x of the PDF4LHC21_40 table


def test_constants_equal_the_theory_card():
    card = S.load_theory_card()
    assert card["MP"] == S.PROTON_MASS_GEV
    assert card["MW"] == S.W_MASS_GEV
    assert card["GF"] == S.FERMI_CONSTANT_GEV_MINUS2
    assert card["FNS"] == "ZM-VFNS" and card["alphas"] == 0.118


def test_kinematics_of_the_300_pev_baseline():
    baseline = Settings(e_nu_gev=3e8)
    assert baseline.s_gev2 == 562800000.879844
    assert baseline.q2_max_gev2 == baseline.s_gev2
    assert baseline.x_min_kinematic == 7.10732052904525e-09


def test_matched_continuation_is_the_default():
    assert Settings(e_nu_gev=3e8).below_pdf_grid == "lhapdf_continuation"
    from_cli, _, _ = settings_from_command_line(["--energy", "300PeV", "--out-root", "unused"])
    assert from_cli.below_pdf_grid == "lhapdf_continuation"
    assert from_cli == Settings(e_nu_gev=3e8)


@pytest.mark.parametrize("e_nu_gev, n_total", [(3e8, 272), (5e8, 279)])
def test_matched_grid_extends_to_x_min_at_equal_density(e_nu_gev, n_total):
    baseline = Settings(e_nu_gev=e_nu_gev)
    x = x_nodes(baseline, PDF4LHC21_X_MIN)
    assert len(x) == n_total                      # the grids of the thesis ensembles
    assert x[0] == pytest.approx(baseline.x_min_kinematic, rel=1e-12)
    spacing_all = math.log(x[-1] / x[0]) / (len(x) - 1)
    spacing_above = math.log(x[-1] / PDF4LHC21_X_MIN) / (baseline.n_x - 1)
    assert spacing_all == pytest.approx(spacing_above, rel=3e-3)


def test_loglog_grid_stops_at_the_pdf_floor():
    x = x_nodes(apply_variants(Settings(e_nu_gev=3e8), "loglog"), PDF4LHC21_X_MIN)
    assert len(x) == 200 and x[0] == PDF4LHC21_X_MIN


def test_treatments_coincide_when_the_pdf_table_covers_the_region():
    ct18_x_min = 1e-9
    matched = x_nodes(Settings(e_nu_gev=3e8), ct18_x_min)
    loglog = x_nodes(apply_variants(Settings(e_nu_gev=3e8), "loglog"), ct18_x_min)
    assert np.array_equal(matched, loglog) and len(matched) == 200


def test_scale_tags():
    assert Settings(e_nu_gev=3e8).scale_tag == "11"
    half_muf = Settings(e_nu_gev=3e8).with_scale("1H")
    assert (half_muf.xi_r, half_muf.xi_f) == (1.0, 0.5) and half_muf.scale_tag == "1H"
    assert len(S.SCALE_POINTS) == 7
    assert all(0.5 <= xi_r / xi_f <= 2.0 for xi_r, xi_f in S.SCALE_POINTS.values())


def test_invalid_choices_are_rejected():
    with pytest.raises(ValueError):
        Settings(e_nu_gev=3e8, below_pdf_grid="frozen")
    with pytest.raises(ValueError):
        Settings(e_nu_gev=3e8, target="oxygen")


def test_theory_card_for_each_top_treatment():
    no_top = theory_card(Settings(e_nu_gev=3e8))
    assert no_top["FNS"] == "ZM-VFNS" and no_top["mt"] == 1e7 and no_top["PTO"] == 1
    massive = theory_card(apply_variants(Settings(e_nu_gev=3e8), "top_ffns5"))
    assert massive["FNS"] == "FFNS" and massive["NfFF"] == 5 and massive["mt"] == 172.5
    control = theory_card(apply_variants(Settings(e_nu_gev=3e8), "top_ffns5_control"))
    assert control["FNS"] == "FFNS" and control["mt"] == 1e7
    scaled = theory_card(Settings(e_nu_gev=3e8).with_scale("H1"))
    assert (scaled["XIR"], scaled["XIF"]) == (0.5, 1.0)


def test_yadism_interpolation_grid():
    nodes = interpolation_x_nodes()
    assert len(nodes) == 53 and nodes[:5] == [1e-9, 3e-9, 1e-8, 3e-8, 1e-7] and nodes[-1] == 1.0
    try:
        from yadmark.data import observables
    except ImportError:
        return   # yadmark needs extra packages; the comparison below was made once (VALIDATION.md)
    assert nodes[4:] == observables.default_card["interpolation_xgrid"]


def test_energy_labels():
    assert S.parse_energy("300PeV") == 3e8 and S.energy_label(3e8) == "300PeV"
    assert S.energy_label(1e3) == "1TeV" and S.parse_energy("400GeV") == 400.0
