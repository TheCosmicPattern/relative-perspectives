"""Zero-dependency stdlib unit test suite for unified Relative Perspectives (`THE ONE`)."""
from __future__ import annotations

from fractions import Fraction
import sys
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import PRCT_TOOL_a1  # noqa: E402
import relative_perspectives as rp  # noqa: E402
from relative_perspectives import (  # noqa: E402
    BoundedContextEngine,
    CarrierKind,
    ExactDotF40,
    GF16ZeroByteECC,
    GapNotSpaceCodec,
    MersenneTessLocalizer,
    ObservationPacket,
    Persistence,
    Wind13Codec,
    analyze,
    audit_carrier_bias,
    dissolve_collatz_operators,
    mod_not_field,
    showcase,
)


class TestRelativePerspectivesUnified(unittest.TestCase):
    """Verify the 74-suite engine, the number-format engines, THE ONE packet invariants, and the shim."""

    def test_full_74_suites(self) -> None:
        res = rp.verify_all()
        self.assertEqual(res["status"], "ALL_PASS")
        self.assertEqual(res["suite_count"], 74)
        self.assertGreaterEqual(res["total_checks"], 17200)

    def test_backward_compatibility_shim(self) -> None:
        self.assertEqual(len(rp.PRCTSwissMultitool.aspects()), 21)
        self.assertIn("21 FOLD-OUT BLADES", rp.PRCTSwissMultitool.format_aspects_text())
        self.assertEqual(rp.glossary()["count"], 47)
        self.assertIs(PRCT_TOOL_a1.analyze, rp.analyze)
        self.assertIs(PRCT_TOOL_a1.run_self_test, rp.verify_all)
        self.assertEqual(PRCT_TOOL_a1.main(["self-test", "--summary"]), 0)

    def test_carrier_bias_and_wind13(self) -> None:
        bias = audit_carrier_bias()
        self.assertTrue(bias["all_exact"])
        self.assertEqual(bias["recommended_carrier"], CarrierKind.ORDERED)
        self.assertEqual(bias["cliff_jump_0x7F_to_0x80_hamming_bits"], 8)
        self.assertLess(bias["max_wind13_rel_error"], bias["max_hamming_snap_rel_error"])
        # Exact exponent preservation across boundary
        tok = Wind13Codec.encode_u16(0x3F80)
        self.assertEqual(tok, (0, 127, 0))
        self.assertEqual(Wind13Codec.decode_to_fraction(tok), Fraction(1))

    def test_gap_not_space_with_failing_twin(self) -> None:
        pkt = GapNotSpaceCodec.encode([10, 11, 15, 22])
        self.assertEqual(GapNotSpaceCodec.decode(pkt), (10, 11, 15, 22))
        with self.assertRaises(rp.PRCTInputError):
            GapNotSpaceCodec.encode([10, 10, 15])

    def test_gf16_zero_byte_ecc(self) -> None:
        msg = [1, 4, 9, 2, 15, 7, 0, 12, 5, 11, 3]
        cw = GF16ZeroByteECC.encode_11_into_15_nibbles(msg)
        self.assertEqual(GF16ZeroByteECC.syndromes(cw), (0, 0, 0, 0))
        corrupt = list(cw)
        corrupt[1] ^= 0x3
        corrupt[14] ^= 0xD
        dec = GF16ZeroByteECC.decode_15(corrupt)
        self.assertEqual(dec["status"], "CORRECTED_2")
        self.assertEqual(list(dec["data"]), msg)
        # Beyond the radius: this particular triple error is flagged (some other triples miscorrect; see suite 69)
        corrupt[5] ^= 0x8
        dec3 = GF16ZeroByteECC.decode_15(corrupt)
        self.assertEqual(dec3["status"], "UNCORRECTABLE")

    def test_exact_dot_f40_and_mersenne_tess(self) -> None:
        dot = ExactDotF40.dot_exact([1, 2, 3], [Fraction(1, 2), Fraction(1, 3), Fraction(1, 4)], quantum=Fraction(1, 8))
        self.assertEqual(dot["exact"], Fraction(23, 12))
        self.assertEqual(dot["tail_trit"], 1)
        ee_prune = ExactDotF40.certified_early_exit([1, 1, 1, 1], [1, 1, 0, 0], threshold=5, prefix_len=2)
        ee_keep = ExactDotF40.certified_early_exit([1, 1, 10, 10], [1, 1, 1, 1], threshold=5, prefix_len=2)
        self.assertTrue(ee_prune["pruned"] and ee_prune["certificate_sound"])
        self.assertTrue((not ee_keep["pruned"]) and ee_keep["certificate_sound"])

        raw = b"RELATIONAL_M61_CHECK"
        tampered = bytearray(raw)
        tampered[2] ^= 1
        tampered[15] ^= 8
        loc = MersenneTessLocalizer.localize_tamper(raw, bytes(tampered))
        self.assertEqual(loc["tamper_indices"], (2, 15))

    def test_bounded_context_engine_and_collatz_zero_sympy(self) -> None:
        bce = BoundedContextEngine.audit_end_to_end()
        self.assertTrue(bce["all_exact"])
        col = dissolve_collatz_operators(modulus=24)
        self.assertTrue(col["all_exact"] and col["zero_external_deps"])
        self.assertEqual(mod_not_field(0, 24), 23)

    def test_unified_analyze_and_showcase(self) -> None:
        pkt = ObservationPacket(
            whole=Fraction(10),
            view_for=Fraction(7),
            lift_aft=Fraction(2),
            residual_un=Fraction(1),
            carrier_kind=CarrierKind.ORDERED,
            persistence=Persistence.DISPLACEABLE,
            recomposed_exact=True,
            minimal_discriminator="exact split",
            provenance="unit_test",
        )
        self.assertTrue(pkt.verify_double_entry())
        self.assertEqual(analyze("collatz")["persistence"], Persistence.CLOSED)
        self.assertTrue(showcase()["all_exact"])


if __name__ == "__main__":
    unittest.main()
