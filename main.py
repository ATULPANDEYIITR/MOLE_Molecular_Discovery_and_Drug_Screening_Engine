"""Direct-source launcher for the MOLE command-line interface."""

import importlib
import sys
from pathlib import Path


def main() -> None:
    """Load the source package and execute its command-line entry point."""
    sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
    cli = importlib.import_module("mole.cli")
    raise SystemExit(cli.main())


if __name__ == "__main__":
    main()
