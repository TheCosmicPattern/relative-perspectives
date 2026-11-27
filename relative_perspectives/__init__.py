"""Relative Perspectives — Parsimonious exact Z/Q front door over `PRCT_TOOL_a1`.

Core discipline: test whether Negative Rendition (exclusions, zero-checks, seams) +
Dispersed Whole Input (co-present views, rest of graph, external roots, full period)
already determine the positive form before introducing any added topography.

Top-level entrypoints:
  * `check_topography`     — Anti-Topography Gate on any table, network, root list, periodic shear, or Jacobian
  * `audit_anti_topography` — Full 5-witness + genuine-obstruction failing-twin audit
  * `unfold` / `cowork`    — Sequential residual-product unfolding & auto-routing
  * `verify_all`           — Run all 66 exact Z/Q verification suites

Four Face namespaces (lean operational surface; all 91 curated functions remain directly in `PRCT_TOOL_a1`):
  * `tables`   (Face I)   * `discrete` (Face II)   * `geometry` (Face III)   * `closure`  (Face IV)
"""
from __future__ import annotations

from PRCT_TOOL_a1 import (
    PRCTInputError,
    PRCTResourceLimit,
    audit_anti_topography_principle as audit_anti_topography,
    check_topography_necessity as check_topography,
    cowork_auto_pipeline as cowork,
    lookup_glossary as glossary,
    main as cli_main,
    reveal_from_nots_and_nts as unfold,
    run_self_test as verify_all,
)
from . import closure, discrete, geometry, tables

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "check_topography",
    "audit_anti_topography",
    "unfold",
    "cowork",
    "verify_all",
    "glossary",
    "cli_main",
    "tables",
    "discrete",
    "geometry",
    "closure",
    "PRCTInputError",
    "PRCTResourceLimit",
]
