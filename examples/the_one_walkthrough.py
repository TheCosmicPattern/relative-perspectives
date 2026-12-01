#!/usr/bin/env python3
"""Interactive end-to-end walkthrough of Relative Perspectives (THE ONE).

Run directly with zero external dependencies (identical under `python3 -B` and `python3 -B -O`):
    python3 -B -O examples/the_one_walkthrough.py
"""
from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import relative_perspectives as rp  # noqa: E402
from relative_perspectives import (  # noqa: E402
    BoundedContextEngine,
    CarrierKind,
    ExactDotF40,
    GF16ZeroByteECC,
    GapNotSpaceCodec,
    MersenneTessLocalizer,
    ObservationPacket,
    PRCTWhole,
    Persistence,
    Wind13Codec,
    analyze,
    audit_carrier_bias,
    dissolve_collatz_operators,
    showcase,
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def _banner(title: str) -> None:
    print()
    print(f"=== {title} ===")


def main() -> int:
    print("RELATIVE PERSPECTIVES — THE ONE (walkthrough)")
    print("Zero external dependencies | Exact Z/Q arithmetic | 4 Self-Reproducing Faces")

    # 1. Unified Packet Algebra (FOR + AFT + UN == WHOLE, FOR ^ AFT ^ UN == WHOLE)
    _banner("1. Unified ObservationPacket Double-Entry Law")
    pkt_add = ObservationPacket(
        whole=Fraction(23, 7),
        view_for=Fraction(3),
        lift_aft=Fraction(0),
        residual_un=Fraction(2, 7),
        carrier_kind=CarrierKind.ORDERED,
        persistence=Persistence.REPAIRABLE,
        recomposed_exact=True,
        minimal_discriminator="Remainder 2/7 survives integer quotient 3",
        provenance="walkthrough.additive",
        algebra_law="additive",
    )
    pkt_xor = ObservationPacket(
        whole=0xCA,
        view_for=0x37,
        lift_aft=0x51,
        residual_un=0xCA ^ 0x37 ^ 0x51,
        carrier_kind=CarrierKind.PARITY,
        persistence=Persistence.DISPLACEABLE,
        recomposed_exact=True,
        minimal_discriminator="XOR-sum residual closes 8-lane parity check",
        provenance="walkthrough.xor",
        algebra_law="xor",
    )
    _check(pkt_add.verify_double_entry(), "Additive double-entry invariant failed")
    _check(pkt_xor.verify_double_entry(), "XOR double-entry invariant failed")
    print(f"Additive packet : {pkt_add.to_dict()['whole']} = {pkt_add.to_dict()['FOR_view']} + {pkt_add.to_dict()['UN_residual']}")
    print(f"XOR packet      : 0x{pkt_xor.whole:02X} = 0x{pkt_xor.view_for:02X} ^ 0x{pkt_xor.lift_aft:02X} ^ 0x{pkt_xor.residual_un:02X}")

    # 2. Silicon Carrier-Bias Gate & Wind13 Exponent-Preserving Lattice
    _banner("2. Silicon Carrier-Bias Gate & Wind13 vs. Hamming [7,4,3]")
    bias = audit_carrier_bias()
    _check(bias["all_exact"], "Carrier bias audit failed")
    _check(bias["recommended_carrier"] == CarrierKind.ORDERED, "Expected ORDERED carrier")
    tok = Wind13Codec.encode_u16(0x3F95)
    rel_err = Wind13Codec.relative_error(0x3F95)
    print(f"Ordered BF16 cliff (0x7F -> 0x80) : {bias['cliff_jump_0x7F_to_0x80_hamming_bits']} Hamming bit flips")
    print(f"Max [7,4,3] unweighted snap error : {bias['max_hamming_snap_rel_error']}")
    print(f"Max Wind13 relative error         : {bias['max_wind13_rel_error']}")
    print(f"Wind13(0x3F95) token={tok}, rel_err={rel_err}")

    # 3. Reed-Solomon RS(15,11) over GF(16): two nibble errors corrected; one triple error shown flagged
    _banner("3. RS(15,11) over GF(16)")
    msg11 = [1, 4, 9, 2, 15, 7, 0, 12, 5, 11, 3]
    cw15 = GF16ZeroByteECC.encode_11_into_15_nibbles(msg11)
    bad2 = list(cw15)
    bad2[2] ^= 0xA
    bad2[13] ^= 0x5
    dec2 = GF16ZeroByteECC.decode_15(bad2)
    _check(dec2["status"] == "CORRECTED_2" and list(dec2["data"]) == msg11, "GF16 2-error recovery failed")
    bad3 = list(bad2)
    bad3[7] ^= 0x9
    dec3 = GF16ZeroByteECC.decode_15(bad3)
    _check(dec3["status"] == "UNCORRECTABLE", "this triple error should be flagged")
    print(f"2-nibble fault decode : {dec2['status']} -> exact payload match={list(dec2['data']) == msg11}")
    print(f"3-nibble error (beyond the radius; this one is flagged) : {dec3['status']}")

    # 4. Monotone GapNotSpace Codec & Mersenne61 Associative Tamper Localizer
    _banner("4. GapNotSpace Codec & Mersenne-61 Associative Localizer")
    offsets = (10, 11, 15, 22, 30)
    pkt_gap = GapNotSpaceCodec.encode(offsets)
    _check(GapNotSpaceCodec.decode(pkt_gap) == offsets, "GapNotSpace roundtrip failed")
    raw_msg = b"RELATIVE_PERSPECTIVES_THE_ONE_2026"
    tampered = bytearray(raw_msg)
    tampered[5] ^= 0x04
    tampered[24] ^= 0x10
    loc = MersenneTessLocalizer.localize_tamper(raw_msg, bytes(tampered))
    _check(loc["tamper_indices"] == (5, 24), "Mersenne-61 tamper localization mismatch")
    print(f"GapNotSpace : anchor={pkt_gap['anchor']}, gaps={pkt_gap['gaps']}, excluded_voids={pkt_gap['excluded_void_count']}")
    print(f"Mersenne-61 : given the clean copy, changed byte indices {loc['tamper_indices']}")

    # 5. ExactDotF40 exact dot + signed tail trit & certified early exit
    _banner("5. ExactDotF40 Tail Trit & Certified Early Exit")
    dot = ExactDotF40.dot_exact([1, 2, 3], [Fraction(1, 2), Fraction(1, 3), Fraction(1, 4)], quantum=Fraction(1, 8))
    ee_yes = ExactDotF40.certified_early_exit([1, 1, 1, 1], [1, 1, 0, 0], threshold=5, prefix_len=2)
    ee_no = ExactDotF40.certified_early_exit([1, 1, 10, 10], [1, 1, 1, 1], threshold=5, prefix_len=2)
    _check(dot["exact"] == Fraction(23, 12) and dot["tail_trit"] == 1, "ExactDotF40 mismatch")
    _check(ee_yes["pruned"] and ee_yes["certificate_sound"], "Certified early exit should prune")
    _check((not ee_no["pruned"]) and ee_no["certificate_sound"], "Tight envelope must not prune")
    print(f"Dot exact={dot['exact']}, approx={dot['approx_quantum']}, residual={dot['tail_residual']} (trit={dot['tail_trit']})")
    print(f"Early-exit soundness  : pruned={ee_yes['pruned']} | tight_kept={not ee_no['pruned']}")

    # 6. Four-Face bounded-context illustrations (hand-chosen values)
    _banner("6. Four-Face Bounded Context Illustrations")
    bce = BoundedContextEngine.audit_end_to_end()
    _check(bce["all_exact"], "BoundedContextEngine audit failed")
    print(
        f"Face I Ambient contrast : hub={bce['face1_ambient_contrast']['contrast_hub_score']} "
        f"vs. needle={bce['face1_ambient_contrast']['contrast_needle_score']}"
    )
    print(f"Face II EpochInverse    : ratio={bce['face2_epoch_inverse']['byte_overhead_ratio']} (lossless={bce['face2_epoch_inverse']['lossless_roundtrip']})")
    print(
        f"Face III WAY-RoPE       : with_chi={bce['face3_way_rope_chirality']['with_chi_score']} "
        f"vs. failing_twin={bce['face3_way_rope_chirality']['failing_twin_no_chi_score']}"
    )
    print(
        f"Face IV Mean-shift D_j  : evicted_slot={bce['face4_mean_shift_eviction']['evicted_slot']} "
        f"(needle_preserved={bce['face4_mean_shift_eviction']['needle_preserved']})"
    )

    # 7. Collatz Operators Dissolved (Zero SymPy) + PRCTWhole.unfold + Unified analyze()
    _banner("7. Collatz Operators Dissolved & Unified ONE Analyzer")
    col = dissolve_collatz_operators(modulus=24)
    _check(col["all_exact"] and col["zero_external_deps"], "Collatz dissolution failed")
    for payload_label, payload in (
        ("equation", "x + 1/7*x = 19"),
        ("graph", [(0, 1, 3), (1, 3, 7), (0, 2, 7), (2, 3, 8), (1, 2, 4)]),
        ("collatz", "collatz"),
    ):
        res = analyze(payload)
        _check(res["packet"]["double_entry_verified"], f"analyze({payload_label}) double entry failed")
        print(
            f"analyze({payload_label:<8s}) -> modality={res['modality']:<18s} "
            f"carrier={res['carrier_kind']:<7s} persistence={res['persistence']}"
        )

    unfold_res = PRCTWhole.unfold("x + 1/7*x = 19")
    _check(unfold_res["fixpoint_reached"], "PRCTWhole.unfold failed")
    print(f"PRCTWhole.unfold        : rounds={unfold_res['rounds_executed']}, fixpoint={unfold_res['fixpoint_reached']}")

    # 8. Full Showcase Gate
    _banner("8. Unified Showcase")
    sc = showcase()
    _check(sc["all_exact"], "showcase() failed")
    print(f"ALL_EXACT={sc['all_exact']} | Unified modalities={len(sc['unified_analyze_samples'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
