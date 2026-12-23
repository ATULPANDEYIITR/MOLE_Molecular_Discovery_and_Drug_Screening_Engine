"""Direct-source launcher for the MOLE command-line interface."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from mole.cli import main  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(main())
