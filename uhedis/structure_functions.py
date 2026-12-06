"""Structure functions F2, FL and xF3 from YADISM on a grid in (x, Q2).

Thesis: Section sec:yadism and Table tab:matched; the region below the PDF
grid in Appendix app:numerical-checks.

YADISM computes the coefficient functions at the requested perturbative order and
convolutes them with the PDFs of one LHAPDF member. This module decides on which grid that
is done and how the region below the x floor of the PDF table is treated.

The x grid and the two treatments
---------------------------------
`n_x` nodes are spaced logarithmically between x_floor = max(x_min, xMin) and 1, where
x_min = q2_min / s is the kinematic limit and xMin is the lowest x of the PDF table.

If the table covers the whole region (xMin <= x_min: CT18NNLO, NNPDF4.0) that is all, and
the two treatments are the same calculation.

If the table ends above x_min (PDF4LHC21: xMin = 1.0156e-6, while x_min = 7.1e-9 at 300 PeV):

  "lhapdf_continuation"   the grid is extended down to x_min with the same spacing in ln x
                          (200 nodes become 272 at 300 PeV), and below xMin LHAPDF supplies
                          the PDF through the extrapolation method named in the set's .info
                          file ("continuation"). POWHEG obtains its PDFs in the same way, so
                          both codes see identical input.
  "loglog"                the grid stops at xMin. The cross section below it is produced
                          later by extrapolating d2sigma (cross_section.make_interpolator).

Note on resolution below 1e-7: YADISM samples the PDF only at the nodes of its own
interpolation grid (`interpolation_x_nodes`), which has five nodes between 1e-9 and 1e-7.
"""
from dataclasses import dataclass

import numpy as np

from uhedis.settings import load_theory_card

X_GRID_TOP = 1.0 - 1e-9          # highest x node (x = 1 itself is singular)
DECOUPLED_TOP_MASS_GEV = 1e7     # puts the top threshold far above every Q in the grid


@dataclass(frozen=True)
class StructureFunctionGrid:
    """Structure functions of one calculation.

    x           x nodes, increasing, shape [n_x_total]
    q2_gev2     Q2 nodes [GeV2], increasing, shape [n_q2]
    f2, fl, xf3 structure functions at the nodes, shape [n_x_total, n_q2]. xf3 is YADISM's
                "F3" observable, which is x F3.
    pdf_x_min   lowest x of the PDF table (LHAPDF xMin)
    """

    x: np.ndarray
    q2_gev2: np.ndarray
    f2: np.ndarray
    fl: np.ndarray
    xf3: np.ndarray
    pdf_x_min: float

    def save(self, path):
        np.savez_compressed(path, x=self.x, q2_gev2=self.q2_gev2, f2=self.f2, fl=self.fl,
                            xf3=self.xf3, pdf_x_min=self.pdf_x_min)

    @classmethod
    def load(cls, path):
        with np.load(path) as data:
            return cls(x=data["x"], q2_gev2=data["q2_gev2"], f2=data["f2"], fl=data["fl"],
                       xf3=data["xf3"], pdf_x_min=float(data["pdf_x_min"]))


# ------------------------------------------------------------------------------- grids

def x_nodes(settings, pdf_x_min):
    """The x nodes at which YADISM is evaluated (see the module docstring)."""
    x_min = settings.x_min_kinematic
    extend_below_pdf_grid = (settings.below_pdf_grid == "lhapdf_continuation"
                             and x_min < pdf_x_min)
    if not extend_below_pdf_grid:
        return np.geomspace(max(x_min, pdf_x_min), X_GRID_TOP, settings.n_x)
    # Same number of nodes per unit of ln x below the floor as above it.
    n_total = int(round(1 + (settings.n_x - 1)
                        * np.log(X_GRID_TOP / x_min) / np.log(X_GRID_TOP / pdf_x_min)))
    return np.geomspace(x_min, X_GRID_TOP, n_total)


def q2_nodes(settings):
    """The Q2 nodes [GeV2]: logarithmic from the lower to the upper cut."""
    return np.geomspace(settings.q2_min_gev2, settings.q2_max_gev2, settings.n_q2)


def interpolation_x_nodes():
    """The x nodes on which YADISM itself interpolates the PDFs.

    YADISM's default grid (30 logarithmic nodes from 1e-7 to 0.1, then linear to 1) plus four
    nodes below 1e-7, because the kinematics here reach x of a few 1e-9.
    """
    default = np.r_[np.geomspace(1e-7, 0.1, 30), np.linspace(0.1, 1.0, 20)[1:]]
    extra_low_x = [1e-9, 3e-9, 1e-8, 3e-8]
    return sorted(set(default.tolist() + extra_low_x))


# ------------------------------------------------------------------------ YADISM inputs

def theory_card(settings):
    """The YADISM theory card for these settings.

    Starts from theory_card.yaml and sets the perturbative order, the scale factors and
    the treatment of the top quark.
    """
    card = load_theory_card()
    card["PTO"] = settings.perturbative_order
    card["XIR"] = card["XIR"] * settings.xi_r
    card["XIF"] = card["XIF"] * settings.xi_f
    if settings.top == "none":
        # ZM-VFNS as in the card. With m_t far above the grid the calculation stays at
        # five flavours and contains no top production, like the POWHEG process.
        card["mt"] = DECOUPLED_TOP_MASS_GEV
    else:
        # Five massless flavours everywhere, and top produced from them through the massive
        # charged-current coefficient functions (b, s, d -> t and W g -> t qbar).
        card["FNS"] = "FFNS"
        card["NfFF"] = 5
        if settings.top == "control_ffns5":
            card["mt"] = DECOUPLED_TOP_MASS_GEV
    return card


def observable_card(settings, x, q2_gev2):
    """The YADISM observable card: which structure functions, and at which points."""
    points = [{"x": float(x_i), "Q2": float(q2_j), "y": float(q2_j) / (float(x_i) * settings.s_gev2)}
              for x_i in x for q2_j in q2_gev2]
    flavor = settings.sf_flavor
    return {
        "prDIS": "CC",
        "ProjectileDIS": settings.projectile,
        "TargetDIS": settings.target,
        "PolarizationDIS": 0,
        "PropagatorCorrection": 0,
        "NCPositivityCharge": None,
        "interpolation_xgrid": interpolation_x_nodes(),
        "interpolation_polynomial_degree": 4,
        "interpolation_is_log": True,
        "observables": {f"F2_{flavor}": points, f"FL_{flavor}": points, f"F3_{flavor}": points},
    }


# -------------------------------------------------------------------------- calculation

def compute_structure_functions(settings):
    """Run YADISM for one PDF member and one scale point.

    Takes about 40 minutes for the baseline grid and a minute for a coarse test grid.
    """
    import lhapdf
    import yadism

    lhapdf.setVerbosity(0)
    try:
        pdf = lhapdf.mkPDF(settings.pdf_set, settings.pdf_member)
    except RuntimeError as error:
        raise RuntimeError(
            f"LHAPDF cannot load {settings.pdf_set!r} member {settings.pdf_member}: {error}\n"
            f"Install it with:  lhapdf install {settings.pdf_set}") from error

    x = x_nodes(settings, pdf.xMin)
    q2_gev2 = q2_nodes(settings)
    values = yadism.run_yadism(theory_card(settings), observable_card(settings, x, q2_gev2))
    values = values.apply_pdf(pdf)

    def on_grid(name):
        results = [point["result"] for point in values[f"{name}_{settings.sf_flavor}"]]
        array = np.array(results).reshape(len(x), len(q2_gev2))
        if not np.all(np.isfinite(array)):
            raise ValueError(
                f"YADISM returned {np.count_nonzero(~np.isfinite(array))} non-finite values of "
                f"{name}. The result is not usable; nothing is patched.")
        return array

    return StructureFunctionGrid(x=x, q2_gev2=q2_gev2, f2=on_grid("F2"), fl=on_grid("FL"),
                                 xf3=on_grid("F3"), pdf_x_min=pdf.xMin)
