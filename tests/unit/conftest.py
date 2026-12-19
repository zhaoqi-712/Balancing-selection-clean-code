"""Shared helpers. ``legacy`` imports a module of the thesis code (legacy/input_merged_region) so the
refactored functions can be compared with the originals on the same inputs.
"""

import importlib
import os
import sys

import pytest

LEGACY_DIR = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "legacy", "input_merged_region")
)


@pytest.fixture
def legacy():
    """Function that imports a module of the thesis code by name, e.g. ``legacy("depth_calculation")``."""
    if LEGACY_DIR not in sys.path:
        sys.path.insert(0, LEGACY_DIR)
    return importlib.import_module
