#!/usr/bin/env python3
# PYTHON_ARGCOMPLETE_OK
"""
Run constant-ph-utils from a checkout, without installing it:
``python run_analysis.py ...`` is the same as ``cph-analysis ...``.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import os
import sys

# Use the package next to this script, also when another version is installed
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

from constant_ph_utils.cli import main  # noqa: E402

if __name__ == "__main__":
    main()
