"""`metadata.json`: the settings and main results of one run.

Written last, so its presence marks a finished run; `yadism_run.run` reads the settings back to
skip a finished run or to refuse one made with other settings.

  settings              the full Settings of the run
  lhapdf_id, pdf_x_min  LHAPDF id of the set; lowest x of its table
  sigma_total_pb        total cross section [pb], the sum of the Q2 histogram
  numerics              grid sizes, negative d2sigma count, the sums of the other histograms
  run_time_s            time taken by the run [s]
"""
import json
from dataclasses import asdict


def yadism_metadata(settings, structure_functions, result, lhapdf_id, run_time_s):
    """Metadata of one YADISM run.

    structure_functions     the StructureFunctionGrid of the run
    result                  its BinnedCrossSections
    """
    return {
        "settings": asdict(settings),
        "lhapdf_id": lhapdf_id,
        "pdf_x_min": structure_functions.pdf_x_min,
        "sigma_total_pb": result.sigma_total_pb,
        "numerics": {
            "below_pdf_grid": settings.below_pdf_grid,
            "n_x_total": len(structure_functions.x),
            "x_grid_floor": float(structure_functions.x[0]),
            "n_q2": settings.n_q2,
            "n_negative_d2sigma": result.n_negative_d2sigma,
            "sigma_grid_trapezoid_pb": result.sigma_grid_trapezoid_pb,
            "histogram_totals_pb": {name: histogram.total_pb
                                    for name, histogram in result.histograms.items()},
        },
        "run_time_s": round(run_time_s, 1),
    }


def write_metadata(metadata, path):
    with open(path, "w") as json_file:
        json.dump(metadata, json_file, indent=2)
        json_file.write("\n")


def read_metadata(path):
    with open(path) as json_file:
        return json.load(json_file)
