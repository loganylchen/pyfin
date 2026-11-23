"""pytest configuration shared by tests/unit and tests/integration."""

import sys
from pathlib import Path

import pytest

# Run against this checkout even when another PyFIN is installed.
PROJECT_ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(PROJECT_ROOT))


def pytest_collection_modifyitems(config, items):
    """Everything with "integration" in its node id carries the integration
    marker, so `-m "not integration"` selects the fast tests."""
    for item in items:
        if "integration" in item.nodeid:
            item.add_marker("integration")


@pytest.fixture(autouse=True)
def _fresh_krill_process_state():
    """The GPU failure count and the shared aligner sessions are per process;
    no test inherits another's."""
    from fin.scoring import krill_aligner

    krill_aligner._gpu_failures.clear()
    krill_aligner.release_shared_sessions()
    yield
    krill_aligner._gpu_failures.clear()
    krill_aligner.release_shared_sessions()
