"""The one histogram layout used for YADISM and POWHEG results.

Thesis: the binning in Section sec:frames; the POWHEG booking in powheg/.

A `Histogram` holds the cross section integrated over each bin, in pb. It is never a
density: dividing by the bin width is a plotting step (`Histogram.density`).

Files on disk keep the format of the thesis outputs, `xs_<observable>.csv` with columns
`bin_lo, bin_hi, sigma_bin_cm2`, where the last column is again the bin integral, in cm2.

Observable names are the histogram names of the POWHEG analysis:

  Q2         Q2 [GeV2]          61 logarithmic bins
  bjx        Bjorken x          81 logarithmic bins (61 below 10 PeV)
  inel       inelasticity y     100 linear bins
  inel_log   inelasticity y     same bins as bjx; relabelled, it is E_h = y E_nu in the target frame

The POWHEG analysis also books three collider-frame histograms (El, Eh, theta_log); no thesis
number uses them, so they are not computed here.
"""
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from uhedis.settings import CM2_TO_PB, PB_TO_CM2

OBSERVABLES = ("Q2", "bjx", "inel", "inel_log")

# Two edges are "the same" if they agree to this relative accuracy. POWHEG writes its edges
# with about 8 significant digits, so identical binnings differ by up to 4e-8 after reading.
# Binnings that really differ (another energy, another Q2 range) differ by 1e-3 or more.
EDGE_RTOL = 1e-6


@dataclass(frozen=True)
class Histogram:
    """Cross section per bin.

    lo, hi      lower and upper bin edges, shape [n_bins], in the unit of the observable
    sigma_pb    cross section integrated over each bin [pb], shape [n_bins]
    error_pb    Monte Carlo statistical error of sigma_pb [pb], or None (YADISM has none)
    """

    lo: np.ndarray
    hi: np.ndarray
    sigma_pb: np.ndarray
    error_pb: np.ndarray | None = None

    @property
    def total_pb(self):
        """Sum over bins [pb]."""
        return float(np.sum(self.sigma_pb))

    @property
    def density(self):
        """d(sigma)/d(observable): pb per unit of the observable."""
        return self.sigma_pb / (self.hi - self.lo)

    @property
    def edges(self):
        """The n_bins + 1 bin edges."""
        return np.append(self.lo, self.hi[-1])


def same_binning(a, b, rtol=EDGE_RTOL):
    """True if two histograms have the same number of bins and the same edges.

    Bin-by-bin ratios are formed only between histograms that pass this test. Rebinning one
    onto the other is never done: it would spread each source bin flat over the target bins
    and produce a sawtooth in the ratio that looks like physics.
    """
    return (a.lo.shape == b.lo.shape
            and np.allclose(a.lo, b.lo, rtol=rtol, atol=0.0)
            and np.allclose(a.hi, b.hi, rtol=rtol, atol=0.0))


def require_same_binning(a, b, what):
    """Raise a clear error unless `same_binning(a, b)`."""
    if not same_binning(a, b):
        raise ValueError(
            f"{what}: bin edges differ ({len(a.lo)} bins from {a.lo[0]:.6g} to {a.hi[-1]:.6g} "
            f"against {len(b.lo)} bins from {b.lo[0]:.6g} to {b.hi[-1]:.6g}). "
            "Histograms are compared bin by bin only on identical edges.")


def write_csv(histogram, path):
    """Write `xs_<observable>.csv`: bin_lo, bin_hi, sigma_bin_cm2 (bin integral in cm2)."""
    with open(path, "w", newline="") as csv_file:
        csv_file.write("bin_lo,bin_hi,sigma_bin_cm2\n")
        for lo, hi, sigma_cm2 in zip(histogram.lo, histogram.hi, histogram.sigma_pb * PB_TO_CM2):
            csv_file.write(f"{lo:.10e},{hi:.10e},{sigma_cm2:.16e}\n")


def read_csv(path):
    """Read `xs_<observable>.csv` into a Histogram (sigma converted from cm2 to pb)."""
    table = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return Histogram(lo=table[:, 0], hi=table[:, 1], sigma_pb=table[:, 2] * CM2_TO_PB)


def read_run(run_dir, observables=OBSERVABLES):
    """All histograms of one YADISM run directory: {observable: Histogram}."""
    return {name: read_csv(Path(run_dir) / f"xs_{name}.csv") for name in observables}
