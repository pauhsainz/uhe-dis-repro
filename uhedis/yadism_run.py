"""Run one YADISM calculation and write its results.

    python -m uhedis.yadism_run --energy 300PeV --out-root outputs/matched

One invocation is one calculation (one energy, PDF member and scale point) in one process.
PDF members and scale points are obtained by calling it again with --member or --scale.
Run them one after the other: each needs most of the memory of a laptop.

It writes into

    <out-root>/CC/<nu-p>/<300PeV>/<NLO>_running/<LHAPDF id>/member_<NNNN>[/scale_<tag>]/

    xs_<observable>.csv        four histograms (Q2, bjx, inel, inel_log): bin_lo, bin_hi, sigma_bin_cm2
    structure_functions.npz    F2, FL, xF3 on the (x, Q2) grid, from which everything else follows
    metadata.json              settings and total cross section (written last)

A run whose metadata.json exists with the same settings is complete and is skipped, so a
list of commands can simply be repeated after an interruption. Use a different --out-root
for each treatment, flavour or top option: a directory never mixes them.
"""
import argparse
import time
from dataclasses import asdict
from pathlib import Path

from uhedis import histogram, metadata
from uhedis.cross_section import binned_cross_sections
from uhedis.settings import (BELOW_PDF_GRID_TREATMENTS, PERTURBATIVE_ORDER_NAMES, SCALE_POINTS,
                             STRUCTURE_FUNCTION_FLAVORS, TOP_TREATMENTS, Settings, energy_label,
                             parse_energy)
from uhedis.structure_functions import compute_structure_functions


def run_directory(out_root, settings, lhapdf_id):
    """Directory of one run. The layout is that of the thesis output trees."""
    process = (("nu" if settings.projectile == "neutrino" else "nubar")
               + "-" + ("p" if settings.target == "proton" else "n"))
    order = PERTURBATIVE_ORDER_NAMES[settings.perturbative_order]
    directory = (Path(out_root) / "CC" / process / energy_label(settings.e_nu_gev)
                 / f"{order}_running" / str(lhapdf_id) / f"member_{settings.pdf_member:04d}")
    if settings.scale_tag != "11":
        directory = directory / f"scale_{settings.scale_tag}"
    return directory


def run(settings, out_root, overwrite=False):
    """Compute and write one run. Returns its directory."""
    import lhapdf

    lhapdf_id = lhapdf.getPDFSet(settings.pdf_set).lhapdfID   # of the set (member 0)
    directory = run_directory(out_root, settings, lhapdf_id)
    metadata_path = directory / "metadata.json"

    if metadata_path.exists() and not overwrite:
        existing = metadata.read_metadata(metadata_path)["settings"]
        if existing == asdict(settings):
            print(f"Already complete, skipped: {directory}")
            return directory
        different = {name: (existing.get(name), value)
                     for name, value in asdict(settings).items() if existing.get(name) != value}
        raise SystemExit(
            f"{directory} holds a run with other settings (existing, requested): {different}.\n"
            "Choose another --out-root, or pass --overwrite to replace it.")

    print("Settings:")
    for name, value in asdict(settings).items():
        print(f"  {name:20s} {value}")
    print(f"  {'s_gev2':20s} {settings.s_gev2!r}")
    print(f"  {'x_min_kinematic':20s} {settings.x_min_kinematic:.6e}", flush=True)

    start = time.time()
    structure_functions = compute_structure_functions(settings)
    result = binned_cross_sections(structure_functions, settings)
    run_time_s = time.time() - start

    directory.mkdir(parents=True, exist_ok=True)
    metadata_path.unlink(missing_ok=True)   # an overwritten run is incomplete until the end
    for name, one_histogram in result.histograms.items():
        histogram.write_csv(one_histogram, directory / f"xs_{name}.csv")
    structure_functions.save(directory / "structure_functions.npz")
    metadata.write_metadata(
        metadata.yadism_metadata(settings, structure_functions, result, lhapdf_id, run_time_s),
        metadata_path)

    grid = structure_functions
    print(f"\nGrid: {len(grid.x)} x nodes from {grid.x[0]:.4e} (PDF table starts at "
          f"{grid.pdf_x_min:.4e}), {len(grid.q2_gev2)} Q2 nodes; {run_time_s:.0f} s")
    print(f"sigma_total = {result.sigma_total_pb!r} pb   (sum of the Q2 histogram)")
    print("Sum of each histogram relative to sigma_total:")
    for name, one_histogram in result.histograms.items():
        print(f"  {name:10s} {one_histogram.total_pb / result.sigma_total_pb - 1:+.2e}")
    if result.n_negative_d2sigma:
        print(f"d2sigma was negative and set to zero at {result.n_negative_d2sigma} of "
              f"{grid.f2.size} grid points.")
    print(f"Written to {directory}")
    return directory


def settings_from_command_line(argv=None):
    """Parse the command line. Returns (settings, out_root, overwrite)."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    default = Settings(e_nu_gev=1.0)
    parser.add_argument("--energy", required=True, type=parse_energy,
                        help="neutrino energy in the proton rest frame, e.g. 300PeV")
    parser.add_argument("--out-root", required=True, help="top directory of the output tree")
    parser.add_argument("--pdf-set", default=default.pdf_set,
                        help=f"LHAPDF set name (default {default.pdf_set})")
    parser.add_argument("--member", type=int, default=default.pdf_member,
                        help="PDF member; 0 is the central one (default 0)")
    parser.add_argument("--scale", default="11", choices=sorted(SCALE_POINTS),
                        help="scale point: factor on mu_R, then on mu_F; H = 1/2 (default 11)")
    parser.add_argument("--below-pdf-grid", default=default.below_pdf_grid,
                        choices=BELOW_PDF_GRID_TREATMENTS,
                        help="treatment below the x floor of the PDF table "
                             "(default: lhapdf_continuation, as in POWHEG)")
    parser.add_argument("--n-x", type=int, default=default.n_x,
                        help=f"x nodes above the PDF table floor (default {default.n_x}; 24 for a quick test)")
    parser.add_argument("--n-q2", type=int, default=default.n_q2,
                        help=f"Q2 nodes (default {default.n_q2}; 20 for a quick test)")
    parser.add_argument("--sf-flavor", default=default.sf_flavor,
                        choices=STRUCTURE_FUNCTION_FLAVORS,
                        help="structure functions: total (default), or one flavour at the weak vertex")
    parser.add_argument("--top", default=default.top, choices=TOP_TREATMENTS,
                        help="top quark: none (default, decoupled as in POWHEG) or the FFNS5 options")
    parser.add_argument("--projectile", default=default.projectile,
                        choices=("neutrino", "antineutrino"))
    parser.add_argument("--target", default=default.target, choices=("proton", "neutron"))
    parser.add_argument("--order", type=int, default=default.perturbative_order,
                        choices=sorted(PERTURBATIVE_ORDER_NAMES), help="0 LO, 1 NLO, 2 NNLO")
    parser.add_argument("--overwrite", action="store_true",
                        help="recompute even if the run directory already holds a result")
    args = parser.parse_args(argv)

    xi_r, xi_f = SCALE_POINTS[args.scale]
    settings = Settings(
        e_nu_gev=args.energy, projectile=args.projectile, target=args.target,
        perturbative_order=args.order, pdf_set=args.pdf_set, pdf_member=args.member,
        xi_r=xi_r, xi_f=xi_f, below_pdf_grid=args.below_pdf_grid, n_x=args.n_x,
        n_q2=args.n_q2, sf_flavor=args.sf_flavor, top=args.top)
    return settings, args.out_root, args.overwrite


if __name__ == "__main__":
    run(*settings_from_command_line())
