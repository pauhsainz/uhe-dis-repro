import os
from pathlib import Path

import pytest

REPOSITORY = Path(__file__).resolve().parent.parent
FIXTURES = Path(__file__).resolve().parent / "fixtures"


@pytest.fixture
def thesis_hub():
    """The thesis data folder (THESIS_HUB, default ../thesis-hub); the test is skipped without it."""
    path = Path(os.environ.get("THESIS_HUB", REPOSITORY.parent / "thesis-hub"))
    if not path.is_dir():
        pytest.skip(f"thesis data folder not found: {path}")
    return path
