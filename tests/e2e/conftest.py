import os
import sys

LEGACY_DIR = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..", "legacy", "input_merged_region")
)
UNIT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "unit"))
for d in (LEGACY_DIR, UNIT_DIR):
    if d not in sys.path:
        sys.path.insert(0, d)
