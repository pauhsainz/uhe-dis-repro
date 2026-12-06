"""The pinned production-grid check: PDF4LHC21_40 member 0 at 300 PeV, matched treatment.

    python -m uhedis.yadism_run --energy 300PeV --out-root outputs/matched     # about 40 minutes
    pytest -m full_resolution

The reference is the run of 11 Nov 2026 with the original thesis calculator (272 x 200 nodes),
whose histograms are stored in `fixtures/reference_300PeV_matched/`. Its total,
5961.847012812967 pb, is the matched YADISM cross section quoted in Appendix `app:reproducibility`.
"""
import os
from pathlib import Path

import numpy as np
import pytest

from uhedis.histogram import OBSERVABLES, read_run
from uhedis.metadata import read_metadata

from conftest import FIXTURES, REPOSITORY

REFERENCE_TOTAL_PB = 5961.847012812967
DEFAULT_RUN = REPOSITORY / "outputs/matched/CC/nu-p/300PeV/NLO_running/93100/member_0000"


@pytest.mark.full_resolution
def test_300_pev_matched_reference():
    run_dir = Path(os.environ.get("UHEDIS_FULL_RESOLUTION_RUN", DEFAULT_RUN))
    if not (run_dir / "metadata.json").exists():
        pytest.skip(f"no completed run in {run_dir}")
    metadata = read_metadata(run_dir / "metadata.json")
    assert metadata["numerics"]["below_pdf_grid"] == "lhapdf_continuation"
    assert (metadata["numerics"]["n_x_total"], metadata["numerics"]["n_q2"]) == (272, 200)

    assert metadata["sigma_total_pb"] == pytest.approx(REFERENCE_TOTAL_PB, rel=1e-10)
    result, expected = read_run(run_dir), read_run(FIXTURES / "reference_300PeV_matched")
    for name in OBSERVABLES:
        np.testing.assert_allclose(result[name].sigma_pb, expected[name].sigma_pb,
                                   rtol=1e-10, atol=1e-30, err_msg=name)
