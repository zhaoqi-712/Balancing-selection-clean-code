"""Make the legacy pipeline modules importable in tests."""
import os
import sys

LEGACY_DIR = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "legacy", "input_merged_region")
)
if LEGACY_DIR not in sys.path:
    sys.path.insert(0, LEGACY_DIR)
