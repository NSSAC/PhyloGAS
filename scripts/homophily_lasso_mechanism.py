#!/usr/bin/env python3
"""CLI wrapper for :mod:`phylogas.benchmark.mechanism`.

Kept at ``scripts/homophily_lasso_mechanism.py`` so existing Slurm/cluster
invocations continue working verbatim while the core mechanism analysis lives
inside the installable ``phylogas.benchmark`` package.
"""

from __future__ import annotations

import sys
from pathlib import Path

try:
    from phylogas.benchmark.mechanism import (  # noqa: F401
        ATTR_NAMES,
        HOP_DISTANCES,
        main,
        run_mechanism_analysis,
    )
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from phylogas.benchmark.mechanism import (  # noqa: F401
        ATTR_NAMES,
        HOP_DISTANCES,
        main,
        run_mechanism_analysis,
    )


if __name__ == "__main__":
    raise SystemExit(main())
