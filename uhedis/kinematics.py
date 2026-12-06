"""DIS kinematics: invariants, the integration region and the histogram bin edges.

Thesis: Eqs. eq:kinematics and eq:q2sxy; frames in Section sec:frames
(4_two_methods.tex).

Inclusive DIS at fixed s has two independent variables. This code uses Bjorken x and Q2
[GeV2], from which

    y  = Q2 / (x s)                      inelasticity
    W2 = m_p^2 + Q2 (1 / x - 1)          hadronic invariant mass squared [GeV2]

The integration region is  0 < x <= 1,  q2_min <= Q2 <= q2_max,  0 < y <= 1,  W2 >= w2_min.

The four histograms (Q2, x, and y in linear and logarithmic bins) are of Lorentz-invariant
quantities, so nothing here depends on the frame.
The hadronic energy in the target rest frame is E_h = y E_nu: its distribution is the
logarithmic y histogram with a relabelled axis.
"""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class PhaseSpace:
    """The integration region of one calculation. All quantities in GeV2 except the mass."""

    s_gev2: float
    q2_min_gev2: float
    q2_max_gev2: float
    w2_min_gev2: float
    proton_mass_gev: float

    @classmethod
    def from_settings(cls, settings):
        return cls(s_gev2=settings.s_gev2,
                   q2_min_gev2=settings.q2_min_gev2,
                   q2_max_gev2=settings.q2_max_gev2,
                   w2_min_gev2=settings.w2_min_gev2,
                   proton_mass_gev=settings.proton_mass_gev)

    @property
    def x_min(self):
        """Smallest x in the region (Q2 = q2_min at y = 1)."""
        return self.q2_min_gev2 / self.s_gev2

    def contains(self, x, q2_gev2):
        """Boolean array: which points (x, Q2) lie inside the integration region."""
        y = q2_gev2 / (x * self.s_gev2)
        w2_gev2 = self.proton_mass_gev**2 + q2_gev2 * (1.0 / x - 1.0)
        return ((x > 0) & (x <= 1.0)
                & (q2_gev2 >= self.q2_min_gev2) & (q2_gev2 <= self.q2_max_gev2)
                & (y > 0) & (y <= 1.0)
                & (w2_gev2 >= self.w2_min_gev2))


def histogram_edges(phase_space):
    """Bin edges of the four histograms, identical to those booked by the POWHEG analysis.

    Returns {observable: array of n_bins + 1 edges}. The edges depend on s and on the cuts
    only, never on the numerical grids, so a coarse and a fine calculation share them.

    Each line mirrors one booking call of the Fortran analysis, which takes the number of
    BINS; the arrays below therefore have one more entry.
    """
    s = phase_space.s_gev2
    q2_min = phase_space.q2_min_gev2
    x_min = phase_space.x_min

    # The Q2 histogram is booked up to 1.001 times the cut, so that events at the cut fall
    # inside the last bin. The cut itself stays at q2_max.
    q2_booking_max = 1.001 * phase_space.q2_max_gev2

    # The analysis uses 81 bins in x when the equivalent fixed-target neutrino energy
    # (s - m_p^2) / (2 m_p) exceeds 10 PeV, and 61 below.
    e_nu_equivalent = (s - phase_space.proton_mass_gev**2) / (2.0 * phase_space.proton_mass_gev)
    n_x_bins = 81 if e_nu_equivalent > 1e7 else 61

    return {
        "Q2": np.geomspace(q2_min, q2_booking_max, 61 + 1),
        "bjx": np.geomspace(x_min, 1.0, n_x_bins + 1),
        # i / 100 rather than linspace: bitwise equal to the edges POWHEG writes.
        "inel": np.arange(100 + 1, dtype=float) / 100.0,
        "inel_log": np.geomspace(x_min, 1.0, n_x_bins + 1),
    }
