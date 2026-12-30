"""Runtime guard: refuse Python optimization flags (-O / PYTHONOPTIMIZE)."""

from __future__ import annotations

import os
import sys


def enforce_unoptimized() -> None:
    """Exit with literal code 2 if assertions are disabled or PYTHONOPTIMIZE is set."""
    opt_env = os.environ.get("PYTHONOPTIMIZE", "").strip()
    if (not __debug__) or (sys.flags.optimize != 0) or (opt_env not in ("", "0")):
        sys.stderr.write(
            "ERROR: Running with python -O or PYTHONOPTIMIZE is forbidden "
            "(exit 2).\n"
        )
        raise SystemExit(2)
