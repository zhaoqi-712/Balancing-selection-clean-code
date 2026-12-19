"""``python -m balsel``: the same as the ``balsel`` command."""

import sys

from .cli import main

sys.exit(main())
