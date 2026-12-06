"""Scale envelopes and PDF bands of binned cross sections.

Thesis: Sections sec:scale and sec:pdf, Eqs. eq:envelope and eq:symmhessian.

Both functions take histograms that share their bin edges, for one observable:

  scale_envelope   the seven-point envelope: in each bin, and for the total, the lowest and the
                   highest value over the seven scale points. It is a convention, not a
                   confidence interval.
  pdf_band         the PDF uncertainty at 68.27% CL from one histogram per member of the set,
                   combined with LHAPDF's own prescription for that set: symmetric Hessian for
                   PDF4LHC21, asymmetric Hessian rescaled from 90% for CT18, replicas for NNPDF4.0.

For the total, the bins of each scale point or member are summed first and the totals are then
combined. This keeps the bin-to-bin correlation of a variation, which combining the per-bin
bands would lose. The two kinds of uncertainty are never combined with each other.

    python -m uhedis.uncertainties <run root>/CC/nu-p/500PeV/NLO_running/93100 --pdf-set PDF4LHC21_40

prints both for the total cross section (the Q2 histogram).
"""
import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from uhedis.histogram import read_csv, require_same_binning
from uhedis.settings import CENTRAL_SCALE_TAG, PDF_CONFIDENCE_LEVEL_PERCENT, SCALE_POINTS


@dataclass(frozen=True)
class Band:
    """A central prediction with a lower and an upper edge, per bin and for the total [pb]."""

    central_pb: np.ndarray
    lower_pb: np.ndarray
    upper_pb: np.ndarray
    total_central_pb: float
    total_lower_pb: float
    total_upper_pb: float

    def total_percent(self):
        """(lower, upper) edge of the total relative to its central value, in percent."""
        return (100.0 * (self.total_lower_pb / self.total_central_pb - 1.0),
                100.0 * (self.total_upper_pb / self.total_central_pb - 1.0))


def scale_envelope(histograms_by_tag):
    """Seven-point envelope from {scale tag: Histogram} with all seven tags of SCALE_POINTS."""
    if set(histograms_by_tag) != set(SCALE_POINTS):
        raise ValueError(f"need the seven scale points {sorted(SCALE_POINTS)}, "
                         f"got {sorted(histograms_by_tag)}")
    central = histograms_by_tag[CENTRAL_SCALE_TAG]
    for tag, histogram in histograms_by_tag.items():
        require_same_binning(central, histogram, f"scale point {tag}")
    stack = np.array([histogram.sigma_pb for histogram in histograms_by_tag.values()])
    totals = stack.sum(axis=1)
    return Band(central_pb=central.sigma_pb, lower_pb=stack.min(axis=0), upper_pb=stack.max(axis=0),
                total_central_pb=central.total_pb,
                total_lower_pb=float(totals.min()), total_upper_pb=float(totals.max()))


def pdf_band(pdf_set_name, member_histograms):
    """PDF band at 68.27% CL from [Histogram of member 0, member 1, ...] of the whole set."""
    import lhapdf

    pdf_set = lhapdf.getPDFSet(pdf_set_name)
    if len(member_histograms) != pdf_set.size:
        raise ValueError(f"{pdf_set_name} has {pdf_set.size} members, got {len(member_histograms)}")
    for member, histogram in enumerate(member_histograms):
        require_same_binning(member_histograms[0], histogram, f"PDF member {member}")
    stack = np.array([histogram.sigma_pb for histogram in member_histograms])

    def combine(values):
        # LHAPDF knows each set's prescription; never pass alternative=True (it corrupts the heap).
        u = pdf_set.uncertainty(values.tolist(), PDF_CONFIDENCE_LEVEL_PERCENT)
        return u.central, u.central - u.errminus, u.central + u.errplus

    per_bin = np.array([combine(stack[:, b]) for b in range(stack.shape[1])])
    total_central, total_lower, total_upper = combine(stack.sum(axis=1))
    return Band(central_pb=per_bin[:, 0], lower_pb=per_bin[:, 1], upper_pb=per_bin[:, 2],
                total_central_pb=total_central, total_lower_pb=total_lower,
                total_upper_pb=total_upper)


# ------------------------------------------------------------------ reading run directories

def read_scale_points(central_run_dir, observable):
    """{tag: Histogram} from a member_0000 directory and its scale_<tag> subdirectories."""
    central_run_dir = Path(central_run_dir)
    return {tag: read_csv((central_run_dir if tag == CENTRAL_SCALE_TAG
                           else central_run_dir / f"scale_{tag}") / f"xs_{observable}.csv")
            for tag in SCALE_POINTS}


def read_members(pdf_set_dir, n_members, observable):
    """[Histogram of member 0, 1, ...] from the member_<NNNN> directories of one PDF set."""
    return [read_csv(Path(pdf_set_dir) / f"member_{member:04d}" / f"xs_{observable}.csv")
            for member in range(n_members)]


def main(argv=None):
    import lhapdf

    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("pdf_set_dir", help="directory holding member_0000, member_0001, ...")
    parser.add_argument("--pdf-set", default="PDF4LHC21_40")
    parser.add_argument("--observable", default="Q2")
    args = parser.parse_args(argv)

    n_members = lhapdf.getPDFSet(args.pdf_set).size
    central_dir = Path(args.pdf_set_dir) / "member_0000"
    scale = scale_envelope(read_scale_points(central_dir, args.observable))
    pdf = pdf_band(args.pdf_set, read_members(args.pdf_set_dir, n_members, args.observable))
    print(f"sigma (sum of the {args.observable} histogram) = {scale.total_central_pb:.6f} pb")
    print("scale envelope: {:+.2f} / {:+.2f} %".format(*scale.total_percent()))
    print("PDF band ({}, {} members, 68.27% CL): {:+.2f} / {:+.2f} %".format(
        args.pdf_set, n_members, *pdf.total_percent()))


if __name__ == "__main__":
    main()
