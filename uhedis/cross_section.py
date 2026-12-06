"""From structure functions to binned cross sections.

Thesis: Eq. eq:cc-xsec; Section sec:yadism; the "loglog"
continuation in Appendix app:numerical-checks. Map of all statements: THESIS_MAP.md.

The charged-current cross section on a nucleon is

    d2sigma     G_F^2      (   M_W^2    )^2
    -------  = -------- *  ( ---------- )   * [ Y+ F2 - y^2 FL  +/-  Y- xF3 ]
    dx dQ2     4 pi x      ( Q2 + M_W^2 )

with Y+- = 1 +- (1 - y)^2, y = Q2 / (x s), and the upper sign for neutrinos.

The calculation has three steps, in this order:

  1. `d2sigma_dx_dq2`      the formula above on the (x, Q2) grid of the structure functions
  2. `dsigma_d...`         one-dimensional distributions in Q2, x and y: at each value,
                           an integral along a line in the (x, Q2) plane, with d2sigma
                           interpolated linearly in (ln x, ln Q2)
  3. `integrate_over_bins` the integral of each distribution over each histogram bin

`binned_cross_sections` runs the three steps for the four histograms.

Where the grid does not reach the kinematic x_min (the "loglog" treatment of a PDF set whose
table ends above x_min), step 2 continues d2sigma below the lowest x node along the straight
line through the last two nodes in (ln x, ln Q2). With "lhapdf_continuation" the grid covers
the whole region and nothing is extrapolated here.
"""
from dataclasses import dataclass

import numpy as np
import scipy.integrate
import scipy.interpolate

from uhedis.histogram import Histogram
from uhedis.kinematics import PhaseSpace, histogram_edges
from uhedis.settings import FERMI_CONSTANT_GEV_MINUS2, GEV_MINUS2_TO_PB, W_MASS_GEV


# -------------------------------------------------------------- step 1: d2sigma on the grid

def d2sigma_dx_dq2(f2, fl, xf3, x, q2_gev2, s_gev2, projectile):
    """Double-differential cross section [pb / GeV2] on the structure-function grid.

    f2, fl, xf3     structure functions, shape [n_x, n_q2]
    x, q2_gev2      the grid nodes, shapes [n_x] and [n_q2]
    projectile      "neutrino" or "antineutrino" (sign of the xF3 term)

    Returns (d2sigma, n_negative). Negative values are set to zero, as a cross section
    cannot be negative; n_negative counts them. They occur where PDF members are negative
    at small x or where FL exceeds F2 near y = 1.
    """
    x_2d, q2_2d = np.meshgrid(x, q2_gev2, indexing="ij")
    y = q2_2d / (x_2d * s_gev2)
    y_plus = 1 + (1 - y)**2
    y_minus = 1 - (1 - y)**2
    xf3_sign = 1.0 if projectile == "neutrino" else -1.0
    d2sigma = (FERMI_CONSTANT_GEV_MINUS2**2 / (4 * np.pi * x_2d)
               * (W_MASS_GEV**2 / (q2_2d + W_MASS_GEV**2))**2
               * (y_plus * f2 - y**2 * fl + xf3_sign * y_minus * xf3))
    if not np.all(np.isfinite(d2sigma)):
        raise ValueError("d2sigma is not finite at some grid points: the structure functions "
                         "or the grid are faulty and the result must not be used.")
    n_negative = int(np.count_nonzero(d2sigma < 0))
    return np.maximum(d2sigma, 0.0) * GEV_MINUS2_TO_PB, n_negative


# ------------------------------------------------- step 2: one-dimensional distributions

def make_interpolator(x, q2_gev2, d2sigma):
    """Interpolator of d2sigma, linear in (ln x, ln Q2).

    Outside the grid it continues linearly in the same variables: d2sigma itself follows the
    straight line through the last two nodes in ln x. This is not a power law (that would be
    a straight line in ln d2sigma), and it grows more slowly towards small x, which is why the
    "loglog" treatment gives less cross section below the PDF floor than LHAPDF's continuation.
    The only place where this is used is below the lowest x node; see the module docstring.
    """
    return scipy.interpolate.RegularGridInterpolator(
        (np.log(x), np.log(q2_gev2)), d2sigma,
        method="linear", bounds_error=False, fill_value=None)


def _evaluate(interpolator, x, q2_gev2):
    points = np.column_stack([np.log(x), np.log(q2_gev2)])
    return np.maximum(interpolator(points), 0.0)


def _integrate_along_line(interpolator, x, q2_gev2, jacobian, variable, phase_space):
    """Trapezoid integral of jacobian * d2sigma along a line of points (x, Q2) [pb / unit].

    `variable` is the integration variable at the same points (x, or Q2 for dsigma/dx).
    Only the points inside the cuts contribute; with fewer than two of them the result is 0.
    """
    inside = phase_space.contains(x, q2_gev2)
    if inside.sum() < 2:
        return 0.0
    d2sigma = _evaluate(interpolator, x[inside], q2_gev2[inside])
    return float(np.trapezoid(d2sigma * jacobian[inside], variable[inside]))


def _x_line(x_low, n_points):
    """Logarithmically spaced x values from x_low up to just below 1."""
    return np.geomspace(x_low, 1.0 - 1e-12, n_points)


def dsigma_dq2(interpolator, q2_points, phase_space, n_x_line):
    """dsigma/dQ2 [pb / GeV2] at each Q2: integral over x at fixed Q2."""
    result = np.zeros(len(q2_points))
    for i, q2 in enumerate(q2_points):
        x = _x_line(max(q2, phase_space.q2_min_gev2) / phase_space.s_gev2, n_x_line)  # y <= 1
        result[i] = _integrate_along_line(interpolator, x, np.full_like(x, q2),
                                          np.ones_like(x), x, phase_space)
    return result


def dsigma_dx(interpolator, x_points, phase_space, n_q2_line):
    """dsigma/dx [pb] at each x: integral over Q2 at fixed x."""
    result = np.zeros(len(x_points))
    for i, x in enumerate(x_points):
        q2_high = min(phase_space.q2_max_gev2, x * phase_space.s_gev2)  # y <= 1
        q2 = np.geomspace(phase_space.q2_min_gev2, q2_high, n_q2_line)
        result[i] = _integrate_along_line(interpolator, np.full_like(q2, x), q2,
                                          np.ones_like(q2), q2, phase_space)
    return result


def dsigma_dy(interpolator, y_points, phase_space, n_x_line):
    """dsigma/dy [pb] at each y: along Q2 = x y s, with |dQ2/dy| = x s."""
    s = phase_space.s_gev2
    result = np.zeros(len(y_points))
    for i, y in enumerate(y_points):
        if y <= 0 or y >= 1:
            continue
        x = _x_line(phase_space.q2_min_gev2 / (y * s), n_x_line)
        result[i] = _integrate_along_line(interpolator, x, x * s * y, x * s, x, phase_space)
    return result


# -------------------------------------------------------------------- step 3: bin integrals

def integrate_over_bins(points, density, edges):
    """Integral of a sampled distribution over each bin [pb].

    points, density     the distribution dsigma/dX sampled at increasing X
    edges               n_bins + 1 bin edges

    The cumulative trapezoid integral is interpolated linearly at the bin edges and
    differenced. Outside the sampled range the distribution is taken as zero.
    """
    density = np.maximum(np.asarray(density, dtype=float), 0.0)
    cumulative = np.concatenate([[0.0], scipy.integrate.cumulative_trapezoid(density, points)])
    cumulative_at = scipy.interpolate.interp1d(
        points, cumulative, kind="linear", bounds_error=False,
        fill_value=(0.0, float(cumulative[-1])))
    edges = np.asarray(edges, dtype=float)
    return np.maximum(cumulative_at(edges[1:]) - cumulative_at(edges[:-1]), 0.0)


# ---------------------------------------------------------------------------- all together

@dataclass(frozen=True)
class BinnedCrossSections:
    """Result of one calculation.

    histograms              {observable: Histogram}, bin integrals in pb
    sigma_total_pb          the total cross section [pb]: the sum of the Q2 histogram.
                            This is the one reference total of the thesis.
    sigma_grid_trapezoid_pb two-dimensional trapezoid integral over the grid nodes inside
                            the cuts [pb]. A diagnostic only: it is too high by 0.1-1%
                            because it cannot follow the edges of the region.
    n_negative_d2sigma      grid points at which d2sigma was negative and set to zero
    """

    histograms: dict
    sigma_total_pb: float
    sigma_grid_trapezoid_pb: float
    n_negative_d2sigma: int


def binned_cross_sections(structure_functions, settings):
    """The four histograms from a `StructureFunctionGrid` and the settings that produced it."""
    grid = structure_functions
    d2sigma, n_negative = d2sigma_dx_dq2(grid.f2, grid.fl, grid.xf3, grid.x, grid.q2_gev2,
                                         settings.s_gev2, settings.projectile)
    return binned_cross_sections_from_d2sigma(grid.x, grid.q2_gev2, d2sigma, settings, n_negative)


def binned_cross_sections_from_d2sigma(x, q2_gev2, d2sigma, settings, n_negative=0):
    """Steps 2 and 3 for a d2sigma grid [pb / GeV2] of shape [len(x), len(q2_gev2)]."""
    phase_space = PhaseSpace.from_settings(settings)
    edges = histogram_edges(phase_space)
    interpolator = make_interpolator(x, q2_gev2, d2sigma)
    n_eval, n_x_line = settings.n_eval, settings.n_x_line
    x_min = phase_space.x_min

    densities = {}  # observable -> (evaluation points, dsigma/dX at those points)

    q2_points = np.geomspace(phase_space.q2_min_gev2, phase_space.q2_max_gev2, n_eval)
    densities["Q2"] = (q2_points, dsigma_dq2(interpolator, q2_points, phase_space, n_x_line))

    x_points = np.geomspace(x_min, 1.0 - 1e-9, n_eval)
    densities["bjx"] = (x_points, dsigma_dx(interpolator, x_points, phase_space,
                                            n_q2_line=max(20, settings.n_q2)))

    # y is binned twice, linearly and logarithmically, from the same distribution.
    y_points = np.geomspace(x_min, 1.0 - 1e-9, n_eval)
    densities["inel"] = (y_points, dsigma_dy(interpolator, y_points, phase_space, n_x_line))
    densities["inel_log"] = densities["inel"]

    histograms = {}
    for name, (points, density) in densities.items():
        sigma_pb = integrate_over_bins(points, density, edges[name])
        histograms[name] = Histogram(lo=edges[name][:-1], hi=edges[name][1:], sigma_pb=sigma_pb)

    x_2d, q2_2d = np.meshgrid(x, q2_gev2, indexing="ij")
    inside = phase_space.contains(x_2d, q2_2d)
    grid_trapezoid = float(np.trapezoid(
        np.trapezoid(np.where(inside, d2sigma, 0.0), q2_gev2, axis=1), x))

    return BinnedCrossSections(histograms=histograms,
                               sigma_total_pb=histograms["Q2"].total_pb,
                               sigma_grid_trapezoid_pb=grid_trapezoid,
                               n_negative_d2sigma=n_negative)
