"""Relative Perspectives — Unified exact Z/Q & Silicon Architecture (`THE ONE`).

Organizes all four mutually reproducing axiom Faces + LLMs hardware/bounded-context
engines around one double-entry `ObservationPacket(FOR, AFT, UN -> WHOLE)`:
  * `analyze(payload)`     — Single unified Push/Pop analyzer across every modality
  * `showcase()`           — End-to-end demonstration of THE ONE at maximum potential
  * `check_topography`     — Anti-Topography Gate on tables, networks, roots, shear, or maps
  * `audit_anti_topography` — Full 5-witness + genuine-obstruction failing-twin audit
  * `unfold` / `cowork`    — Sequential residual-product unfolding & auto-routing
  * `verify_all`           — Run all 74 exact Z/Q verification suites

Clean modular namespaces:
  * `tables`   (Face I)   * `discrete` (Face II)  * `geometry` (Face III)
  * `closure`  (Face IV)  * `silicon`  (LLMs)     * `one`      (THE ONE)
"""
from __future__ import annotations

from typing import Optional, Sequence

from . import closure, discrete, geometry, one, silicon, tables, verify
from ._core import (
    PRCTInputError,
    PRCTResourceLimit,
    lookup_glossary as glossary,
)
from .closure import (
    audit_anti_topography_principle as audit_anti_topography,
    check_topography_necessity as check_topography,
)
from .discrete import (
    collatz_shortcut_ledger,
    dissolve_collatz_operators,
    mod_not_field,
)
from .one import (
    CarrierKind,
    ObservationPacket,
    PRCTCarrier,
    PRCTSwissMultitool,
    PRCTWhole,
    Persistence,
    analyze,
    cowork_auto_pipeline as cowork,
    reveal_from_nots_and_nts as unfold,
    showcase,
)
from .silicon import (
    BoundedContextEngine,
    ExactDotF40,
    GF16ZeroByteECC,
    GapNotSpaceCodec,
    MersenneTessLocalizer,
    Wind13Codec,
    audit_carrier_bias,
)
from .verify import run_self_test as verify_all


def cli_main(argv: Optional[Sequence[str]] = None) -> int:
    """Lazy CLI entrypoint avoiding eager submodule import before `-m relative_perspectives.cli`."""
    from .cli import main

    return main(argv)


__version__ = "2.0.0"

__all__ = [
    "__version__",
    "analyze",
    "showcase",
    "ObservationPacket",
    "CarrierKind",
    "Persistence",
    "BoundedContextEngine",
    "ExactDotF40",
    "GF16ZeroByteECC",
    "GapNotSpaceCodec",
    "MersenneTessLocalizer",
    "Wind13Codec",
    "audit_carrier_bias",
    "dissolve_collatz_operators",
    "mod_not_field",
    "collatz_shortcut_ledger",
    "PRCTCarrier",
    "PRCTSwissMultitool",
    "PRCTWhole",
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
    "silicon",
    "one",
    "verify",
    "PRCTInputError",
    "PRCTResourceLimit",
]
