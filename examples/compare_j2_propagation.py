"""Shortcut for the J2 comparison. Edit settings in compare_propagation.py."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from examples.compare_propagation import main


if __name__ == "__main__":
    main(include_j2=True)
