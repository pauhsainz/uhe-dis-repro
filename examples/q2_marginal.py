"""dsigma/dQ2 and the total cross section, step by step.

    python examples/q2_marginal.py                  # stored coarse grid, a few seconds
    python examples/q2_marginal.py --run-dir DIR    # a directory written by uhedis.yadism_run

Charged-current nu_e p at 300 PeV, NLO, PDF4LHC21_40, with LHAPDF's continuation of the PDFs
below their x grid. Without arguments it reads structure functions that were computed once
with YADISM on a coarse grid and stored in tests/fixtures/, so it needs neither YADISM nor a
PDF set. The coarse grid is for demonstration: its total is 10% above the thesis value.
"""
import argparse
from pathlib import Path

import numpy as np

from uhedis.cross_section import d2sigma_dx_dq2, dsigma_dq2, integrate_over_bins, make_interpolator
from uhedis.kinematics import PhaseSpace, histogram_edges
from uhedis.metadata import read_metadata
from uhedis.settings import Settings
from uhedis.structure_functions import StructureFunctionGrid

COARSE_EXAMPLE = (Path(__file__).resolve().parent.parent
                  / "tests" / "fixtures" / "coarse" / "PDF4LHC21_40_m0_300PeV_matched")

parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--run-dir", type=Path, default=None)
args = parser.parse_args()

if args.run_dir is None:
    run_dir = COARSE_EXAMPLE
    settings = Settings(e_nu_gev=3e8, n_x=24, n_q2=20)
else:
    run_dir = args.run_dir
    settings = Settings(**read_metadata(run_dir / "metadata.json")["settings"])

# 1. Structure functions F2, FL, xF3 on the (x, Q2) grid, as YADISM returned them.
grid = StructureFunctionGrid.load(run_dir / "structure_functions.npz")
print(f"E_nu = {settings.e_nu_gev:.3g} GeV, s = {settings.s_gev2:.6g} GeV2, {settings.pdf_set} "
      f"member {settings.pdf_member}, below the PDF grid: {settings.below_pdf_grid}")
print(f"grid: {len(grid.x)} x nodes from {grid.x[0]:.3e} to 1 "
      f"(PDF table starts at {grid.pdf_x_min:.3e}), {len(grid.q2_gev2)} Q2 nodes")

# 2. d2sigma/dx dQ2 [pb/GeV2] at the grid nodes.
d2sigma, n_negative = d2sigma_dx_dq2(grid.f2, grid.fl, grid.xf3, grid.x, grid.q2_gev2,
                                     settings.s_gev2, settings.projectile)

# 3. dsigma/dQ2 [pb/GeV2]: at each Q2, integrate over x inside the cuts.
phase_space = PhaseSpace.from_settings(settings)
interpolator = make_interpolator(grid.x, grid.q2_gev2, d2sigma)
q2_points = np.geomspace(settings.q2_min_gev2, settings.q2_max_gev2, settings.n_eval)
dsigma = dsigma_dq2(interpolator, q2_points, phase_space, settings.n_x_line)

# 4. Integrate over the 61 Q2 bins of the POWHEG analysis; their sum is the total.
edges = histogram_edges(phase_space)["Q2"]
sigma_bin_pb = integrate_over_bins(q2_points, dsigma, edges)

print("\n   Q2 bin [GeV2]              sigma in bin [pb]")
for i in range(0, len(sigma_bin_pb), 6):
    print(f"   {edges[i]:10.4g} - {edges[i + 1]:<10.4g}   {sigma_bin_pb[i]:12.6f}")
print(f"\nsigma_total = {sigma_bin_pb.sum():.6f} pb")
