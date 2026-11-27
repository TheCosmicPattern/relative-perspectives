"""Face I — Multi-view tables, forbidden combinations, phantom-join repair, and lossless splits."""
from __future__ import annotations

from PRCT_TOOL_a1 import (
    PreparedScene,
    analyze_arbitrary_residuals as analyze_residuals,
    audit_and_repair_views as repair_views,
    decompose_empirical_laws as decompose_laws,
    minimal_forbidden_partials_nkots as minimal_forbidden,
    reciprocal_surface_match as reciprocal_match,
    schur_covariance_split as schur_split,
    wrap_lossy_cleave as wrap_cleave,
)

__all__ = [
    "PreparedScene",
    "repair_views",
    "minimal_forbidden",
    "decompose_laws",
    "reciprocal_match",
    "wrap_cleave",
    "analyze_residuals",
    "schur_split",
]
