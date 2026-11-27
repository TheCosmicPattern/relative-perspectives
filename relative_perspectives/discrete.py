"""Face II — Tight discrete codes, horizon bit decimation, signed-zero carry, lifts, and 1.000x streams."""
from __future__ import annotations

from PRCT_TOOL_a1 import (
    audit_dynamic_horizon_binary_carry_and_coupled_tower as audit_binary_carry,
    base_as_h_in_tophat as radix_as_check,
    epoch_inverse_844_decode as epoch_decode,
    epoch_inverse_844_encode as epoch_encode,
    epoch_inverse_844_random_access as epoch_random_access,
    golay24_decode,
    golay24_encode,
    purify_galois_closure_with_horizon_decimation as audit_horizon_decimation,
    rx_eac_n as end_around_add,
    verify_modular_null_to_output_lift as audit_modular_null_lift,
)

__all__ = [
    "epoch_encode",
    "epoch_decode",
    "epoch_random_access",
    "golay24_encode",
    "golay24_decode",
    "end_around_add",
    "radix_as_check",
    "audit_horizon_decimation",
    "audit_modular_null_lift",
    "audit_binary_carry",
]
