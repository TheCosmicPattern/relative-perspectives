"""Face IV — Anti-Topography Gate, sequential residual closure, double-annihilator duality, and verification."""
from __future__ import annotations

from PRCT_TOOL_a1 import (
    PRCTCarrier,
    PRCTSwissMultitool,
    PRCTWhole,
    audit_anti_topography_principle as audit_anti_topography,
    calibration_not_not_and_period_six_bridge as double_annihilator_audit,
    check_topography_necessity as check_topography,
    cowork_auto_pipeline as cowork,
    not_nt_galois_self_closure_audit as audit_exclusion_tie_adjunction,
    reveal_from_nots_and_nts as unfold,
    run_self_test as verify_all,
)

__all__ = [
    "check_topography",
    "audit_anti_topography",
    "unfold",
    "cowork",
    "verify_all",
    "double_annihilator_audit",
    "audit_exclusion_tie_adjunction",
    "PRCTCarrier",
    "PRCTSwissMultitool",
    "PRCTWhole",
]
