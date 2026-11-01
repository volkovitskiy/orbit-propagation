"""Shortcut for comparing ground tracks. Edit settings in plot_ground_track.py."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from examples.plot_ground_track import main


if __name__ == "__main__":
    main(compare_j2=True)
