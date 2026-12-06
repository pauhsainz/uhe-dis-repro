"""Scientific settings of one calculation.

Thesis: Table tab:matched, the YADISM column.

Everything that changes a number is a field of `Settings`. The defaults are the thesis
baseline: charged-current nu_e p -> e- X at NLO QCD without top, mu_R = mu_F = Q,
PDF4LHC21_40 member 0, Q2 >= 4 GeV2 and W2 >= 4 GeV2.

Four things are kept apart on purpose:

  kinematic cuts          q2_min_gev2, w2_min_gev2, q2_max_gev2      (what is integrated)
  histogram booking       kinematics.histogram_edges                 (how it is binned)
  the PDF grid floor      xMin of the LHAPDF set                     (where the PDF is tabulated)
  numerical grids         n_x, n_q2, n_eval, n_x_line                (how accurately it is computed)

File locations are not settings; functions that read or write files take a directory.
"""
from dataclasses import dataclass, replace
from pathlib import Path

import yaml

# ---------------------------------------------------------------------------- constants

# Proton mass used to convert the neutrino energy into s. It is 0.938, not the PDG value:
# the POWHEG run cards choose their beam energies so that (s - m_p^2) / (2 m_p) is exactly
# the labelled neutrino energy with m_p = 0.938 GeV. The same value is in the theory card.
PROTON_MASS_GEV = 0.938

# Electroweak inputs of the cross-section formula. They equal the theory card's MW and GF
# and the POWHEG cards' Wmass and GF (tests/test_settings.py checks the theory card).
W_MASS_GEV = 80.385
FERMI_CONSTANT_GEV_MINUS2 = 1.16637e-05

GEV_MINUS2_TO_PB = 0.3893793656e9  # (hbar c)^2
PB_TO_CM2 = 1e-36
CM2_TO_PB = 1e36

# One Gaussian sigma. Every PDF band in the thesis is quoted at this confidence level.
PDF_CONFIDENCE_LEVEL_PERCENT = 68.268949213708585

THEORY_CARD_PATH = Path(__file__).with_name("theory_card.yaml")

# Seven-point scale variation. A tag has two characters, the factor on mu_R and then the
# factor on mu_F, with "H" for one half. These are the tags POWHEG uses for its weights.
SCALE_POINTS = {
    "11": (1.0, 1.0),
    "H1": (0.5, 1.0),
    "HH": (0.5, 0.5),
    "12": (1.0, 2.0),
    "22": (2.0, 2.0),
    "1H": (1.0, 0.5),
    "21": (2.0, 1.0),
}
CENTRAL_SCALE_TAG = "11"

PERTURBATIVE_ORDER_NAMES = {0: "LO", 1: "NLO", 2: "NNLO"}

BELOW_PDF_GRID_TREATMENTS = ("lhapdf_continuation", "loglog")
STRUCTURE_FUNCTION_FLAVORS = ("total", "charm", "light", "bottom", "top")
TOP_TREATMENTS = ("none", "massive_ffns5", "control_ffns5")


# ----------------------------------------------------------------------------- settings

@dataclass(frozen=True)
class Settings:
    """All inputs of one YADISM calculation.

    e_nu_gev            neutrino energy in the proton rest frame [GeV]
    projectile          "neutrino" or "antineutrino"
    target              "proton" or "neutron"
    perturbative_order  0 = LO, 1 = NLO, 2 = NNLO (order of the coefficient functions)
    pdf_set, pdf_member LHAPDF set name and member index (0 = central)
    xi_r, xi_f          mu_R = xi_r * Q and mu_F = xi_f * Q
    q2_min_gev2         lower cut on Q2 [GeV2]
    w2_min_gev2         lower cut on the hadronic invariant mass squared [GeV2]
    below_pdf_grid      what supplies the cross section below the x floor of the PDF grid:
                          "lhapdf_continuation"  YADISM is run down to the kinematic x_min
                              and LHAPDF extrapolates the PDF with its own "continuation"
                              method, as it does inside POWHEG ("matched"; the default).
                          "loglog"  YADISM is run down to the PDF floor only, and
                              d2sigma/dx dQ2 is extended as a straight line in
                              (ln x, ln Q2) below it (the treatment used until Nov 2026).
                        The two differ only for PDF sets whose grid ends above x_min.
    n_x                 number of x nodes between max(x_min, PDF floor) and 1. With
                        "lhapdf_continuation" further nodes are added below the floor at
                        the same spacing in ln x (structure_functions.x_nodes).
    n_q2                number of Q2 nodes between q2_min and q2_max
    n_eval              points at which each one-dimensional distribution is evaluated
    n_x_line            points of the inner x integration of those distributions
    sf_flavor           which YADISM structure functions enter: "total" is the inclusive
                        cross section; "charm" is the charm-tagged part, which is a subset of
                        the total and not a term of a sum over flavours.
    top                 "none"            ZM-VFNS, top decoupled (m_t set to 1e7 GeV)
                        "massive_ffns5"   five massless flavours plus massive top production
                        "control_ffns5"   the same scheme with m_t = 1e7 GeV (no top)
    proton_mass_gev     see PROTON_MASS_GEV
    """

    e_nu_gev: float
    projectile: str = "neutrino"
    target: str = "proton"
    perturbative_order: int = 1
    pdf_set: str = "PDF4LHC21_40"
    pdf_member: int = 0
    xi_r: float = 1.0
    xi_f: float = 1.0
    q2_min_gev2: float = 4.0
    w2_min_gev2: float = 4.0
    below_pdf_grid: str = "lhapdf_continuation"
    n_x: int = 200
    n_q2: int = 200
    n_eval: int = 2000
    n_x_line: int = 600
    sf_flavor: str = "total"
    top: str = "none"
    proton_mass_gev: float = PROTON_MASS_GEV

    def __post_init__(self):
        _require(self.projectile, ("neutrino", "antineutrino"), "projectile")
        _require(self.target, ("proton", "neutron"), "target")
        _require(self.perturbative_order, tuple(PERTURBATIVE_ORDER_NAMES), "perturbative_order")
        _require(self.below_pdf_grid, BELOW_PDF_GRID_TREATMENTS, "below_pdf_grid")
        _require(self.sf_flavor, STRUCTURE_FUNCTION_FLAVORS, "sf_flavor")
        _require(self.top, TOP_TREATMENTS, "top")
        if self.e_nu_gev <= 0:
            raise ValueError(f"e_nu_gev must be positive, got {self.e_nu_gev}")

    @property
    def s_gev2(self):
        """Squared centre-of-mass energy, s = 2 m_p E_nu + m_p^2 [GeV2]."""
        return 2.0 * self.proton_mass_gev * self.e_nu_gev + self.proton_mass_gev**2

    @property
    def q2_max_gev2(self):
        """Upper cut on Q2 [GeV2]. It is s, as in every POWHEG production card."""
        return max(1.01 * self.q2_min_gev2, self.s_gev2)

    @property
    def x_min_kinematic(self):
        """Smallest Bjorken x allowed by Q2 >= q2_min and y <= 1."""
        return self.q2_min_gev2 / self.s_gev2

    @property
    def scale_tag(self):
        """Two-character tag of (xi_r, xi_f), e.g. "11" or "1H"."""
        for tag, point in SCALE_POINTS.items():
            if point == (self.xi_r, self.xi_f):
                return tag
        raise ValueError(f"(xi_r, xi_f) = ({self.xi_r}, {self.xi_f}) is not one of the seven points")

    def with_scale(self, tag):
        """The same settings at another point of the seven-point variation."""
        xi_r, xi_f = SCALE_POINTS[tag]
        return replace(self, xi_r=xi_r, xi_f=xi_f)


def _require(value, allowed, name):
    if value not in allowed:
        raise ValueError(f"{name} must be one of {allowed}, got {value!r}")


# ----------------------------------------------------------------------------- variants

# Deviations from the baseline that accepted thesis results need, and nothing else.
VARIANTS = {
    # The alternative continuation below the PDF table, for comparison with the default.
    "loglog": dict(below_pdf_grid="loglog"),
    # Coarse grid. Its absolute cross section is about 1% high, so it is used only for
    # quantities relative to a central value computed on the same grid (PDF and scale bands).
    "coarse60": dict(n_x=60, n_q2=60),
    # Charm fraction R_c = sigma_charm / sigma_CC.
    "charm": dict(sf_flavor="charm"),
    # Size of the omitted top contribution, and its no-top control in the same scheme.
    "top_ffns5": dict(top="massive_ffns5"),
    "top_ffns5_control": dict(top="control_ffns5"),
}


def apply_variants(settings, *names):
    """Return `settings` with the named variants applied in order."""
    for name in names:
        settings = replace(settings, **VARIANTS[name])
    return settings


# -------------------------------------------------------------------------- theory card

def load_theory_card():
    """The YADISM theory card as a dictionary (scheme, masses, CKM matrix, alpha_s)."""
    with open(THEORY_CARD_PATH) as card_file:
        return yaml.safe_load(card_file)


# ------------------------------------------------------------------------ energy labels

_ENERGY_UNITS_GEV = {"EeV": 1e9, "PeV": 1e6, "TeV": 1e3, "GeV": 1.0}


def parse_energy(text):
    """ "300PeV" -> 3e8 [GeV]. A bare number is taken as GeV."""
    text = str(text).strip()
    for unit, in_gev in _ENERGY_UNITS_GEV.items():
        if text.lower().endswith(unit.lower()):
            return float(text[: -len(unit)]) * in_gev
    return float(text)


def energy_label(e_gev):
    """3e8 [GeV] -> "300PeV". Used in directory names."""
    for unit, in_gev in _ENERGY_UNITS_GEV.items():
        value = e_gev / in_gev
        if value >= 1.0 and abs(round(value) - value) < 1e-6 * value:
            return f"{int(round(value))}{unit}"
    return f"{e_gev:.6g}GeV"
