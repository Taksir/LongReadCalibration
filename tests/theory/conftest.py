import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


@pytest.fixture(autouse=True)
def _redirect_tables(tmp_path, monkeypatch):
    """Tests write their tables to a temp dir, never to results/theory_check/raw."""
    from lib import runner
    monkeypatch.setattr(runner, "OUT", str(tmp_path))
