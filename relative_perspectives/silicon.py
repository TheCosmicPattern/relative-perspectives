"""Zero-dependency number-format, storage and bounded-context engines for PRCT.

Exact integer / rational Python 3.9+ forms of findings from the author's separate work on hardware number
formats and bounded-context retrieval:

  1. Carrier-bias law (`audit_carrier_bias`): an unordered parity carrier ([7,4,3] nearest-codeword snapping)
     must not be put on an ordered magnitude carrier (a BF16 word), where one snapped bit can move the exponent.
  2. `Wind13Codec`: a 13-step mantissa lattice that keeps sign and exponent untouched.
  3. `GapNotSpaceCodec`: lossless gap encoding `y_x = y_0 + x + sum_{k<x} gaps[k]` of an increasing sequence.
  4. `GF16ZeroByteECC`: Reed-Solomon RS(15,11) over GF(16) on 4-bit symbols (corrects any 1 or 2 symbol errors).
  5. `ExactDotF40`: exact rational dot product with a signed tail trit and a certified early-exit bound.
  6. `MersenneTessLocalizer`: polynomial hashing modulo M61 = 2^61 - 1 and range bisection between two copies.
  7. `BoundedContextEngine`: four hand-chosen illustrations, one per Face, of ambient-mean contrast,
     the 1.000x EpochInverse journal, a reflected rotation with chirality chi = (k1^k2)&1, and exact
     leave-one-out mean-shift eviction D_j = (b_j/(B-b_j))*(mu - V_j). They illustrate; they are not benchmarks.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Any, Mapping, Sequence

from ._core import (
    PRCTInputError,
    exact_int,
    permissive_rational,
    popcount,
    positive_int,
)
from .discrete import (
    CODEWORDS_16_LIST,
    epoch_inverse_844_decode,
    epoch_inverse_844_encode,
    hamming7_canon_syn,
    nearest_basin16,
)

M61: int = (1 << 61) - 1
_WIND13_EXACT_RATIOS: tuple[Fraction, ...] = (
    Fraction(0, 1),
    Fraction(1, 16),
    Fraction(1, 8),
    Fraction(3, 16),
    Fraction(1, 4),
    Fraction(5, 16),
    Fraction(3, 8),
    Fraction(7, 16),
    Fraction(1, 2),
    Fraction(5, 8),
    Fraction(3, 4),
    Fraction(7, 8),
    Fraction(15, 16),
)


def _bf16_to_exact_fraction(u16: int) -> Fraction:
    """Convert an integer-encoded BF16 value (no NaN/Inf) into an exact rational Fraction."""
    val = exact_int(u16, "u16") & 0xFFFF
    sign = -1 if ((val >> 15) & 1) else 1
    exp = (val >> 7) & 0xFF
    mant = val & 0x7F
    if exp == 0xFF:
        raise PRCTInputError("BF16 exponent 0xFF (Inf/NaN) is out of finite ordered carrier")
    if exp == 0:
        if mant == 0:
            return Fraction(0)
        # Subnormal: (-1)^s * (mant / 128) * 2^-126
        return sign * Fraction(mant, 1 << 133)
    # Normal: (-1)^s * (1 + mant / 128) * 2^(exp - 127)
    sig = Fraction(128 + mant, 128)
    shift = exp - 127
    if shift >= 0:
        return sign * sig * (1 << shift)
    return sign * sig / (1 << (-shift))


def _fraction_to_bf16_high_byte(val: Fraction) -> int:
    """Encode non-subnormal normal positive/negative Fraction magnitude's canonical BF16 word."""
    q = permissive_rational(val)
    if q == 0:
        return 0
    sign_bit = 0x8000 if q < 0 else 0
    a = abs(q)
    # Find floor(log2(a)) exactly via integer arithmetic
    num, den = a.numerator, a.denominator
    e = num.bit_length() - den.bit_length()
    if (num << max(0, -e)) < (den << max(0, e)):
        e -= 1
    exp = max(1, min(254, 127 + e))
    if exp >= 127:
        scaled = (a / (1 << (exp - 127))) - 1
    else:
        scaled = (a * (1 << (127 - exp))) - 1
    mant = min(127, max(0, round(scaled * 128)))
    return sign_bit | (exp << 7) | mant


def audit_carrier_bias(sample_bytes: Sequence[int] | None = None) -> dict[str, Any]:
    """Measure the carrier-bias law on BF16 words: unordered [7,4,3] parity against ordered magnitudes.

    Why [7,4,3] snapping fails on ordered data (from the author's hardware notes):
      1. In a BF16 mantissa byte, bit 6 weighs 64 times bit 0, whereas Hamming snapping counts every bit as 1.
      2. In the high byte (sign in bit 7, the exponent's upper seven bits in bits 0..6), snapping a byte to its
         nearest [7,4,3] codeword changes exponent bits, so the value moves by powers of two. On the default
         sample the largest relative change is 2^128 - 1; the Wind13 lattice, which never touches the exponent,
         stays within 1/17.
    """
    bytes_in = (
        [exact_int(b, "sample_byte") & 0xFF for b in sample_bytes]
        if sample_bytes is not None
        else [0x3F, 0x7E, 0x7F, 0x80, 0x81, 0xBE, 0x40, 0x3C]
    )
    if not bytes_in:
        raise PRCTInputError("sample_bytes cannot be empty")

    # Measure BF16 low-byte 0x7F->0x80 exponent-LSB carry cliff & Hamming snapping blow-up:
    # A 1-ULP increment on low byte 0x3F7F -> 0x3F80 flips all 8 bits (Hamming distance 8),
    # while unweighted Hamming snapping on high bytes corrupts exponent bits exponentially.
    cliff_low_ratio = _bf16_to_exact_fraction(0x3F80) / _bf16_to_exact_fraction(0x3F7F)
    cliff_uint8_hamming_dist = popcount(0x7F ^ 0x80)
    snapped_words: list[int] = []
    hamming_rel_errors: list[Fraction] = []
    ordered_cliff_hits = 0

    for hi in bytes_in:
        low7 = hi & 0x7F
        _, snapped7 = nearest_basin16(low7)
        snapped_hi = (hi & 0x80) | snapped7
        snapped_words.append(snapped_hi)
        # Interpret byte as BF16 high byte paired with midpoint mantissa low byte 0x40
        orig_w = (hi << 8) | 0x40
        snap_w = (snapped_hi << 8) | 0x40
        orig_exp = (orig_w >> 7) & 0xFF
        snap_exp = (snap_w >> 7) & 0xFF
        if orig_exp != 0xFF and snap_exp != 0xFF and orig_exp != 0 and snap_exp != 0:
            v_orig = _bf16_to_exact_fraction(orig_w)
            v_snap = _bf16_to_exact_fraction(snap_w)
            if v_orig != 0:
                hamming_rel_errors.append(abs(v_snap - v_orig) / abs(v_orig))
        if ((hi ^ snapped_hi) & 0x01) != 0 or ((hi ^ snapped_hi) & 0x80) != 0:
            ordered_cliff_hits += 1

    # Compare 7-bit unordered parity carrier invariance under all 16 [7,4,3] codewords
    codeword_syndromes = [hamming7_canon_syn(cw) for cw in CODEWORDS_16_LIST]
    max_hamming_rel = max(hamming_rel_errors) if hamming_rel_errors else Fraction(0)

    # Compare ordered Wind13 error on exact BF16 test words around 0x3F7F..0x4080
    wind = Wind13Codec()
    test_u16s = [((b if (b & 0x7F) < 126 else 0x3F) << 8) | 0x55 for b in bytes_in]
    wind_errs = [wind.relative_error(w) for w in test_u16s]
    max_wind_rel = max(wind_errs)

    return {
        "sample_count": len(bytes_in),
        "recommended_carrier": "ORDERED" if ordered_cliff_hits > 0 or max_hamming_rel > Fraction(1, 2) else "MIXED",
        "forbidden_on_ordered": "hamming743_unweighted_snap",
        "bit6_to_bit0_weight_ratio": 64,
        "cliff_jump_0x7F_to_0x80_hamming_bits": cliff_uint8_hamming_dist,
        "cliff_jump_0x3F7F_to_0x3F80_factor": cliff_low_ratio,
        "max_hamming_snap_rel_error": max_hamming_rel,
        "max_wind13_rel_error": max_wind_rel,
        "wind13_beats_hamming_on_ordered": max_wind_rel < max_hamming_rel,
        "parity_carrier_zero_syndrome_codewords": sum(1 for s in codeword_syndromes if s == 0),
        "all_exact": (
            max_wind_rel < max_hamming_rel
            and cliff_uint8_hamming_dist == 8
            and cliff_low_ratio == Fraction(256, 255)
            and sum(1 for s in codeword_syndromes if s == 0) == 16
        ),
    }


@dataclass(frozen=True)
class Wind13Codec:
    """Exponent-preserving 13-step BF16 lattice (never crosses exponent seams).

    Packs a 16-bit BF16 word into `(sign: 1 bit, exp: 8 bits, idx: 0..12)` using
    strictly monotone exact dyadic steps in `[0, 15/16]`, keeping exponent and sign
    100% lossless (`0x7F <-> 0x80` cliff never occurs).
    """

    @staticmethod
    def encode_u16(u16: int) -> tuple[int, int, int]:
        """Encode BF16 `u16` into `(sign_bit, exp8, wind_idx_0_to_12)`."""
        w = exact_int(u16, "u16") & 0xFFFF
        sign_bit = (w >> 15) & 1
        exp = (w >> 7) & 0xFF
        mant = w & 0x7F
        frac = Fraction(mant, 128)
        best_idx = min(
            range(len(_WIND13_EXACT_RATIOS)),
            key=lambda i: (abs(_WIND13_EXACT_RATIOS[i] - frac), i),
        )
        return (sign_bit, exp, best_idx)

    @staticmethod
    def decode_to_fraction(token: tuple[int, int, int]) -> Fraction:
        """Reconstruct exact rational value of `(sign_bit, exp8, wind_idx)`."""
        if len(token) != 3:
            raise PRCTInputError("Wind13 token must be (sign, exp, idx)")
        sign_bit, exp, idx = token
        if sign_bit not in (0, 1) or not (0 <= exp < 255) or not (0 <= idx < len(_WIND13_EXACT_RATIOS)):
            raise PRCTInputError(f"invalid Wind13 token {token!r}")
        step_f = _WIND13_EXACT_RATIOS[idx]
        sign = -1 if sign_bit else 1
        if exp == 0:
            return Fraction(0) if step_f == 0 else sign * step_f / (1 << 126)
        sig = 1 + step_f
        shift = exp - 127
        return sign * sig * (1 << shift) if shift >= 0 else sign * sig / (1 << (-shift))

    @classmethod
    def relative_error(cls, u16: int) -> Fraction:
        """Exact rational relative error of Wind13 round-trip on finite nonzero BF16 `u16`."""
        orig = _bf16_to_exact_fraction(u16)
        rec = cls.decode_to_fraction(cls.encode_u16(u16))
        if orig == 0:
            return Fraction(0) if rec == 0 else Fraction(1)
        return abs(rec - orig) / abs(orig)


class GapNotSpaceCodec:
    """Lossless void/gap representation `y_x = y_0 + x + sum_{k=0}^{x-1} gaps[k]`.

    Represents any strictly increasing integer sequence solely by its anchor `y_0`
    and non-negative excluded gap counts between occupied positions (`not-space`),
    enabling exact O(1) differential deltas and instant detection of monotonicity tampering.
    """

    @staticmethod
    def encode(seq: Sequence[int]) -> dict[str, Any]:
        """Encode strictly increasing integer sequence into `(anchor, length, gaps)`."""
        if not seq:
            return {"anchor": None, "length": 0, "gaps": ()}
        vals = [exact_int(v, f"seq[{i}]") for i, v in enumerate(seq)]
        gaps: list[int] = []
        for i in range(len(vals) - 1):
            delta = vals[i + 1] - vals[i]
            if delta <= 0:
                raise PRCTInputError(
                    f"GapNotSpace requires strictly increasing sequence; failed at index {i}: {vals[i]} -> {vals[i + 1]}"
                )
            gaps.append(delta - 1)
        return {
            "anchor": vals[0],
            "length": len(vals),
            "gaps": tuple(gaps),
            "span": vals[-1] - vals[0] + 1,
            "excluded_void_count": sum(gaps),
        }

    @staticmethod
    def decode(packet: Mapping[str, Any]) -> tuple[int, ...]:
        """Reconstruct strictly increasing sequence from `anchor` + `gaps`."""
        length = exact_int(packet["length"], "length")
        if length == 0:
            return ()
        anchor = exact_int(packet["anchor"], "anchor")
        gaps = tuple(exact_int(g, f"gaps[{i}]") for i, g in enumerate(packet["gaps"]))
        if len(gaps) != length - 1:
            raise PRCTInputError(f"expected {length - 1} gaps, got {len(gaps)}")
        out = [anchor]
        acc = anchor
        for idx, g in enumerate(gaps):
            if g < 0:
                raise PRCTInputError(f"negative gap {g} at index {idx} breaks ordering invariant")
            acc += 1 + g
            out.append(acc)
        return tuple(out)


class GF16ZeroByteECC:
    """Reed-Solomon RS(15, 11) over GF(16) on 4-bit symbols (nibbles), minimum distance 5.

    11 data nibbles are followed by 4 parity nibbles (positions 11..14). Any 1 or 2 corrupted nibbles are
    corrected (checked exhaustively in suite 69: 225 single and 23,625 double errors). Three or more corrupted
    nibbles are beyond the code's radius: most are flagged UNCORRECTABLE, but some decode to a different codeword
    (about 29% of random triple errors), which no code of distance 5 can prevent.

    Storage note from the author's hardware work: when 11 weights share an exponent window, 4 bits of each
    exponent field are free and could hold the parity nibbles, so the code would need no extra bytes. This module
    implements the code only; it does not implement or test that layout.
    Field: GF(16) with primitive polynomial x^4 + x + 1 (0x13).
    """

    PRIM_POLY: int = 0x13
    # Build exact GF(16) multiplication and log/exp tables from generator alpha = 2.
    _EXP: tuple[int, ...] = ()
    _LOG: tuple[int, ...] = ()

    @classmethod
    def _ensure_tables(cls) -> None:
        if cls._EXP:
            return
        exp = [0] * 30
        log = [-1] * 16
        x = 1
        for i in range(15):
            exp[i] = x
            exp[i + 15] = x
            log[x] = i
            x <<= 1
            if x & 0x10:
                x ^= cls.PRIM_POLY
        cls._EXP = tuple(exp)
        cls._LOG = tuple(log)

    @classmethod
    def gf16_mul(cls, a: int, b: int) -> int:
        cls._ensure_tables()
        aa, bb = a & 0xF, b & 0xF
        if aa == 0 or bb == 0:
            return 0
        return cls._EXP[cls._LOG[aa] + cls._LOG[bb]]

    @classmethod
    def gf16_div(cls, a: int, b: int) -> int:
        cls._ensure_tables()
        aa, bb = a & 0xF, b & 0xF
        if bb == 0:
            raise PRCTInputError("GF(16) division by zero")
        if aa == 0:
            return 0
        return cls._EXP[(cls._LOG[aa] - cls._LOG[bb]) % 15]

    @classmethod
    def encode_11_into_15_nibbles(cls, data_nibbles: Sequence[int]) -> tuple[int, ...]:
        """Systematic RS(15, 11) encoding: the 11 data nibbles, then the 4 parity nibbles (indices 11..14)."""
        if len(data_nibbles) != 11:
            raise PRCTInputError(f"RS(15,11) expects 11 data nibbles, got {len(data_nibbles)}")
        vals = [exact_int(v, f"d[{i}]") & 0xF for i, v in enumerate(data_nibbles)]
        # Generator g(x) = prod_{k=1}^{4} (x - alpha^k); parity = remainder of message * x^4 mod g(x).
        cls._ensure_tables()
        gen = [1]
        for k in range(1, 5):
            ak = cls._EXP[k]
            nxt = [0] * (len(gen) + 1)
            for idx, c in enumerate(gen):
                nxt[idx + 1] ^= c
                nxt[idx] ^= cls.gf16_mul(c, ak)
            gen = nxt
        # Systematic encoding: shift message by x^4 and take remainder mod g(x)
        # Place highest degree first cleanly over indices 0..14
        reg = [0] * 4
        for sym in vals:
            fb = sym ^ reg[0]
            reg = [reg[1], reg[2], reg[3], 0]
            if fb != 0:
                # gen = [g0, g1, g2, g3, 1] where x^4 + g3 x^3 + ... + g0
                reg[0] ^= cls.gf16_mul(fb, gen[3])
                reg[1] ^= cls.gf16_mul(fb, gen[2])
                reg[2] ^= cls.gf16_mul(fb, gen[1])
                reg[3] ^= cls.gf16_mul(fb, gen[0])
        return tuple(vals) + tuple(reg)

    @classmethod
    def syndromes(cls, codeword15: Sequence[int]) -> tuple[int, int, int, int]:
        """Compute exact RS(15,11) syndromes S_1..S_4 over GF(16)."""
        if len(codeword15) != 15:
            raise PRCTInputError(f"RS(15,11) expects 15 nibbles, got {len(codeword15)}")
        cls._ensure_tables()
        cw = [exact_int(v, f"c[{i}]") & 0xF for i, v in enumerate(codeword15)]
        syns: list[int] = []
        for k in range(1, 5):
            ak = cls._EXP[k]
            acc = 0
            for sym in cw:
                acc = cls.gf16_mul(acc, ak) ^ sym
            syns.append(acc)
        return (syns[0], syns[1], syns[2], syns[3])

    @classmethod
    def decode_15(cls, received15: Sequence[int]) -> dict[str, Any]:
        """Decode RS(15,11) over GF(16): 0 errors clean, 1-2 nibble errors corrected; 3+ errors are flagged UNCORRECTABLE or decode to another codeword."""
        cls._ensure_tables()
        cw = [exact_int(v, f"r[{i}]") & 0xF for i, v in enumerate(received15)]
        s1, s2, s3, s4 = cls.syndromes(cw)
        if s1 == 0 and s2 == 0 and s3 == 0 and s4 == 0:
            return {
                "status": "CLEAN",
                "data": tuple(cw[:11]),
                "corrected": tuple(cw),
                "errors_corrected": 0,
                "syndromes": (0, 0, 0, 0),
            }
        # Test single-error model directly (exact Peterson / direct solve):
        # Under 1 error at degree pos p from end (0..14 -> power X = alpha^{14-i}):
        # S_k = e * X^k => S_2 / S_1 == X, S_3 == S_2 * X, S_4 == S_3 * X
        if s1 != 0:
            x1 = cls.gf16_div(s2, s1)
            if cls.gf16_mul(s2, x1) == s3 and cls.gf16_mul(s3, x1) == s4 and x1 != 0:
                deg = cls._LOG[x1]
                idx = 14 - deg
                if 0 <= idx < 15:
                    # S_1 = e * X, so e = S_1 / X
                    err = cls.gf16_div(s1, x1)
                    fixed = list(cw)
                    fixed[idx] ^= err
                    if cls.syndromes(fixed) == (0, 0, 0, 0):
                        return {
                            "status": "CORRECTED_1",
                            "data": tuple(fixed[:11]),
                            "corrected": tuple(fixed),
                            "errors_corrected": 1,
                            "error_positions": (idx,),
                            "syndromes": (s1, s2, s3, s4),
                        }
        # Test exact 2-error model: [S2 S1; S3 S2] [sigma1; sigma2] = [S3; S4]
        det = cls.gf16_mul(s2, s2) ^ cls.gf16_mul(s1, s3)
        if det != 0:
            sig1 = cls.gf16_div(cls.gf16_mul(s1, s4) ^ cls.gf16_mul(s2, s3), det)
            sig2 = cls.gf16_div(cls.gf16_mul(s2, s4) ^ cls.gf16_mul(s3, s3), det)
            if sig2 != 0:
                roots: list[int] = []
                for deg in range(15):
                    x_inv = cls._EXP[(15 - deg) % 15]
                    # Lambda(x_inv) = 1 + sig1 * x_inv + sig2 * x_inv^2 == 0
                    val = 1 ^ cls.gf16_mul(sig1, x_inv) ^ cls.gf16_mul(sig2, cls.gf16_mul(x_inv, x_inv))
                    if val == 0:
                        roots.append(deg)
                if len(roots) == 2:
                    d1, d2 = roots
                    x1, x2 = cls._EXP[d1], cls._EXP[d2]
                    # Solve x1*e1 + x2*e2 = S1, x1^2*e1 + x2^2*e2 = S2 by Cramer's rule: det = x1*x2*(x1 + x2)
                    cram_det = cls.gf16_mul(cls.gf16_mul(x1, x2), x1 ^ x2)
                    if cram_det != 0:
                        e1 = cls.gf16_div(cls.gf16_mul(s1, cls.gf16_mul(x2, x2)) ^ cls.gf16_mul(s2, x2), cram_det)
                        e2 = cls.gf16_div(cls.gf16_mul(x1, s2) ^ cls.gf16_mul(cls.gf16_mul(x1, x1), s1), cram_det)
                        i1, i2 = 14 - d1, 14 - d2
                        fixed = list(cw)
                        fixed[i1] ^= e1
                        fixed[i2] ^= e2
                        if cls.syndromes(fixed) == (0, 0, 0, 0):
                            return {
                                "status": "CORRECTED_2",
                                "data": tuple(fixed[:11]),
                                "corrected": tuple(fixed),
                                "errors_corrected": 2,
                                "error_positions": tuple(sorted((i1, i2))),
                                "syndromes": (s1, s2, s3, s4),
                            }
        return {
            "status": "UNCORRECTABLE",
            "data": None,
            "corrected": None,
            "errors_corrected": -1,
            "syndromes": (s1, s2, s3, s4),
        }


class ExactDotF40:
    """Exact rational dot product (Fraction sum), its truncation toward zero to a quantum with the signed
    tail trit of what was cut, and a certified early-exit bound (Hoelder: remaining L1 norm times max |key|)."""

    @staticmethod
    def dot_exact(a: Sequence[Any], b: Sequence[Any], *, quantum: Fraction = Fraction(1, 16)) -> dict[str, Any]:
        """Compute exact dot product `(a . b)`, truncated base, and signed tail trit `(-1, 0, +1)`."""
        if len(a) != len(b):
            raise PRCTInputError(f"dot_exact vector lengths mismatch: {len(a)} != {len(b)}")
        q_a = [permissive_rational(v) for v in a]
        q_b = [permissive_rational(v) for v in b]
        total = sum((x * y for x, y in zip(q_a, q_b)), Fraction(0))
        q_unit = permissive_rational(quantum)
        if q_unit <= 0:
            raise PRCTInputError("quantum must be > 0")
        steps = int(total / q_unit)
        approx = steps * q_unit
        rem = total - approx
        trit = 1 if rem > 0 else (-1 if rem < 0 else 0)
        return {
            "exact": total,
            "approx_quantum": approx,
            "tail_residual": rem,
            "tail_trit": trit,
        }

    @staticmethod
    def certified_early_exit(
        query: Sequence[Any],
        key: Sequence[Any],
        threshold: Any,
        prefix_len: int,
    ) -> dict[str, Any]:
        """Certify whether partial dot sum plus worst-case remaining L1*max bound can reach threshold."""
        if len(query) != len(key):
            raise PRCTInputError("query and key dimensions must match")
        n = len(query)
        m = exact_int(prefix_len, "prefix_len")
        if not (0 <= m <= n):
            raise PRCTInputError(f"prefix_len {m} out of [0, {n}]")
        q_vec = [permissive_rational(v) for v in query]
        k_vec = [permissive_rational(v) for v in key]
        thresh = permissive_rational(threshold)
        partial = sum((q_vec[i] * k_vec[i] for i in range(m)), Fraction(0))
        # Exact Cauchy/Holder upper envelope on remaining coordinates using exact terms or uniform peak bound
        rem_l1_q = sum((abs(q_vec[i]) for i in range(m, n)), Fraction(0))
        rem_max_k = max((abs(k_vec[i]) for i in range(m, n)), default=Fraction(0))
        rem_bound = rem_l1_q * rem_max_k
        upper_bound = partial + rem_bound
        lower_bound = partial - rem_bound
        pruned = upper_bound < thresh
        exact_full = partial + sum((q_vec[i] * k_vec[i] for i in range(m, n)), Fraction(0))
        return {
            "prefix_len": m,
            "dim": n,
            "partial": partial,
            "remaining_envelope": rem_bound,
            "upper_bound": upper_bound,
            "lower_bound": lower_bound,
            "threshold": thresh,
            "pruned": pruned,
            "exact_full": exact_full,
            "certificate_sound": (not pruned) or (exact_full < thresh),
        }


class MersenneTessLocalizer:
    """Polynomial hash modulo M61 = 2^61 - 1 with an associative concatenation rule, and range bisection.

    `combine` and `build_tree` give the associative tree of hashes. `localize_tamper` compares a clean copy and a
    suspect copy by bisecting ranges whose hashes differ; it needs the clean copy (with which a byte comparison finds
    the same indices) and rehashes each range from its bytes. Two different equal-length ranges collide with
    probability about len/2^61 per comparison, so a reported index set can, with that probability, miss a change.
    """

    BASE: int = 1315423911

    @classmethod
    def hash_bytes(cls, data: bytes) -> int:
        """Compute exact M61 polynomial rolling fingerprint."""
        acc = 0
        for b in data:
            acc = (acc * cls.BASE + b + 1) % M61
        return acc

    @classmethod
    def combine(cls, left_hash: int, right_hash: int, right_len: int) -> int:
        """Exact associative concatenation rule `(left * BASE^right_len + right) mod M61`."""
        return (left_hash * pow(cls.BASE, right_len, M61) + right_hash) % M61

    @classmethod
    def build_tree(cls, data: bytes, leaf_size: int = 1) -> tuple[int, list[int]]:
        """Return `(root_hash, per_leaf_hashes)` for associative tree verification."""
        if not data:
            return (0, [])
        l_sz = positive_int(leaf_size, "leaf_size")
        leaves = [cls.hash_bytes(data[i : i + l_sz]) for i in range(0, len(data), l_sz)]

        def _fold(lo: int, hi: int) -> int:
            if hi - lo == 1:
                return leaves[lo]
            mid = (lo + hi) // 2
            r_bytes = min(len(data), hi * l_sz) - mid * l_sz
            return cls.combine(_fold(lo, mid), _fold(mid, hi), r_bytes)

        return (_fold(0, len(leaves)), leaves)

    @classmethod
    def localize_tamper(cls, clean_data: bytes, suspect_data: bytes) -> dict[str, Any]:
        """Return every index where the two equal-length copies differ, by bisecting ranges with differing hashes."""
        if len(clean_data) != len(suspect_data):
            raise PRCTInputError("clean_data and suspect_data must have identical length for localization")
        n = len(clean_data)
        if n == 0:
            return {"tamper_indices": (), "root_match": True}
        diffs: list[int] = []

        def _walk(lo: int, hi: int) -> None:
            if cls.hash_bytes(clean_data[lo:hi]) == cls.hash_bytes(suspect_data[lo:hi]):
                return
            if hi - lo == 1:
                diffs.append(lo)
                return
            mid = (lo + hi) // 2
            _walk(lo, mid)
            _walk(mid, hi)

        _walk(0, n)
        return {
            "length": n,
            "root_match": len(diffs) == 0,
            "tamper_indices": tuple(diffs),
        }


class BoundedContextEngine:
    """Four hand-chosen illustrations, one per PRCT Face, of the author's bounded-context retrieval findings:

      - Face I  (Multi-View Contrast): subtracts corpus ambient mean `q . (k_i - w_bar)`
        so background hubs do not drown true needle keys.
      - Face II (`EpochInverse` 1.000x Memory): lossless zero-expansion byte framing and
        exact reinstatement of evicted segments.
      - Face III (Reflected `WAY`-RoPE + Chirality 1-Cocycle `chi = (k1 ^ k2) & 1`):
        exact rational boundary phase reflection preserving cross-wall sign orientation.
      - Face IV (Exact Mean-Shift Eviction `D_j = (b_j / (B - b_j)) * (mu - V_j)`):
        exact rational leave-one-out context eviction preserving global anchor `mu`.
    """

    @staticmethod
    def mean_shift_eviction_scores(values: Sequence[Any], masses: Sequence[Any]) -> list[Fraction]:
        """Exact rational mean-shift `D_j = (b_j / (B - b_j)) * (mu - V_j)` on remaining total mass."""
        if len(values) != len(masses):
            raise PRCTInputError("values and masses must have identical length")
        if len(values) < 2:
            raise PRCTInputError("mean_shift_eviction_scores needs at least 2 entries so B - b_j > 0")
        vs = [permissive_rational(v) for v in values]
        bs = [permissive_rational(b) for b in masses]
        B = sum(bs, Fraction(0))
        if B == 0:
            raise PRCTInputError("total mass B must be nonzero")
        mu = sum((b * v for b, v in zip(bs, vs)), Fraction(0)) / B
        out: list[Fraction] = []
        for idx, (v_j, b_j) in enumerate(zip(vs, bs)):
            rem = B - b_j
            if rem == 0:
                raise PRCTInputError(f"entry {idx} consumes 100% of mass B")
            out.append((b_j / rem) * (mu - v_j))
        return out

    @staticmethod
    def way_rope_score(
        q_pair: tuple[Any, Any],
        k_pair: tuple[Any, Any],
        k1: int,
        k2: int,
        *,
        apply_chirality: bool = True,
    ) -> Fraction:
        """Reflected rational `(3/5, 4/5)` Pythagorean frame rotation with chirality `chi = (k1 ^ k2) & 1`."""
        q0, q1 = permissive_rational(q_pair[0]), permissive_rational(q_pair[1])
        x0, x1 = permissive_rational(k_pair[0]), permissive_rational(k_pair[1])
        # Exact Pythagorean cos = 3/5, sin = 4/5 reflection across hop (k1, k2)
        chi = ((exact_int(k1, "k1") ^ exact_int(k2, "k2")) & 1) if apply_chirality else 0
        # Reflection flips determinant to -1 when chi == 1 (preserving orientation cocycle across hops)
        sign_y = Fraction(-1) if chi == 1 else Fraction(1)
        rk0 = Fraction(3, 5) * x0 - sign_y * Fraction(4, 5) * x1
        rk1 = Fraction(4, 5) * x0 + sign_y * Fraction(3, 5) * x1
        return q0 * rk0 + q1 * rk1

    @classmethod
    def audit_end_to_end(cls) -> dict[str, Any]:
        """Run the four illustrations. Each value is chosen to show the effect (the hub is placed on the mean direction;
    the Face III comparison only shows that the reflected and unreflected formulas give different scores); they are
    not tests that a wrong method could fail on unseen data."""
        # Face I: Ambient-mode contrast (projecting orthogonal to corpus mean hub direction u_bar)
        # Hub lies purely along shared direction u_bar=(10,10) with larger amplitude (12,12),
        # so raw dot product q.(hub) = 36 > q.(needle) = 35 for query=(2,1) (raw hijacked by hub).
        # Removing the projection along u_bar eliminates common-mode bias: needle=2 > hub=0!
        trap_query = (Fraction(2), Fraction(1))
        u_bar = (Fraction(10), Fraction(10))
        trap_hub = (Fraction(12), Fraction(12))     # raw = 36 (wins raw dot!)
        trap_needle = (Fraction(13), Fraction(9))   # raw = 35 (loses raw dot!)
        u_norm2 = u_bar[0] * u_bar[0] + u_bar[1] * u_bar[1]

        def _orth_contrast(k: tuple[Fraction, Fraction]) -> Fraction:
            alpha = (k[0] * u_bar[0] + k[1] * u_bar[1]) / u_norm2
            k_res = (k[0] - alpha * u_bar[0], k[1] - alpha * u_bar[1])
            return trap_query[0] * k_res[0] + trap_query[1] * k_res[1]

        c_hub = _orth_contrast(trap_hub)
        c_needle = _orth_contrast(trap_needle)
        face1_raw_hijacked = (trap_query[0] * trap_hub[0] + trap_query[1] * trap_hub[1]) > (trap_query[0] * trap_needle[0] + trap_query[1] * trap_needle[1])
        face1_contrast_recovers_needle = c_needle > c_hub

        # Face II: EpochInverse 1.000x lossless byte journal + O(1) random-access reinstatement
        payload = b"PRCT_NEEDLE_CONTEXT_1000X"
        enc_info = epoch_inverse_844_encode(payload)
        enc = enc_info["encoded"]
        dec = epoch_inverse_844_decode(enc)
        from .discrete import epoch_inverse_844_random_access
        ra_ok = all(epoch_inverse_844_random_access(enc, idx) == payload[idx] for idx in (0, 5, len(payload) - 1))
        face2_lossless = (enc_info["size_ratio"] == Fraction(1, 1)) and (len(enc) == len(payload)) and (dec == payload) and ra_ok

        # Face III: WAY-RoPE chirality 1-cocycle chi = (k1 ^ k2) & 1 across reflected wall
        # Target key lies at rotated match under reflected hop (chi=1)
        q_rot = (Fraction(1), Fraction(7))
        k_match = (Fraction(5), Fraction(5))
        score_with_chi = cls.way_rope_score(q_rot, k_match, k1=2, k2=3, apply_chirality=True)
        score_no_chi_twin = cls.way_rope_score(q_rot, k_match, k1=2, k2=3, apply_chirality=False)
        face3_chirality_separates = score_with_chi != score_no_chi_twin

        # Face IV: exact rational mean-shift eviction removes redundant low-drift filler (|D_j| min)
        # Slots: 0 = near-mean hub (small |D_0|), 1 = outlier needle (large |D_1|)
        shifts = cls.mean_shift_eviction_scores(
            values=[Fraction(10), Fraction(100), Fraction(10)],
            masses=[Fraction(1), Fraction(1), Fraction(1)],
        )
        # Confirm removing outlier shift sum identity: (B - b_j) * D_j = b_j * (mu - V_j)
        evict_idx = min(range(len(shifts)), key=lambda idx: abs(shifts[idx]))
        face4_preserves_needle = evict_idx != 1 and abs(shifts[1]) > abs(shifts[0])

        return {
            "face1_ambient_contrast": {
                "raw_dot_hijacked_by_hub": face1_raw_hijacked,
                "contrast_hub_score": c_hub,
                "contrast_needle_score": c_needle,
                "recovers_needle": face1_contrast_recovers_needle,
            },
            "face2_epoch_inverse": {
                "byte_overhead_ratio": Fraction(len(enc), len(payload)),
                "lossless_roundtrip": face2_lossless,
            },
            "face3_way_rope_chirality": {
                "with_chi_score": score_with_chi,
                "failing_twin_no_chi_score": score_no_chi_twin,
                "chirality_separated": face3_chirality_separates,
            },
            "face4_mean_shift_eviction": {
                "shifts": shifts,
                "evicted_slot": evict_idx,
                "needle_preserved": face4_preserves_needle,
            },
            "all_exact": (
                face1_raw_hijacked
                and face1_contrast_recovers_needle
                and face2_lossless
                and face3_chirality_separates
                and face4_preserves_needle
            ),
        }


def run_one_maximum_potential_showcase() -> dict[str, Any]:
    """Run every engine of this module once on fixed inputs and report each result."""
    bias = audit_carrier_bias()

    # Wind13 vs Hamming on ordered magnitude
    wind = Wind13Codec()
    u16_sample = 0x3F95
    w_tok = wind.encode_u16(u16_sample)
    w_err = wind.relative_error(u16_sample)

    # GapNotSpace round-trip + negative gap failing twin
    seq = (100, 101, 107, 120, 121)
    g_pkt = GapNotSpaceCodec.encode(seq)
    g_rec = GapNotSpaceCodec.decode(g_pkt)
    g_fail_caught = False
    try:
        GapNotSpaceCodec.encode((100, 99, 105))
    except PRCTInputError:
        g_fail_caught = True

    # RS(15,11) over GF(16): a 2-error correction, then one triple error that this decoder flags
    msg11 = [1, 4, 9, 2, 15, 7, 0, 12, 5, 11, 3]
    cw15 = GF16ZeroByteECC.encode_11_into_15_nibbles(msg11)
    corrupt2 = list(cw15)
    corrupt2[2] ^= 0xA
    corrupt2[13] ^= 0x6
    dec2 = GF16ZeroByteECC.decode_15(corrupt2)
    corrupt3 = list(corrupt2)
    corrupt3[7] ^= 0x3
    dec3 = GF16ZeroByteECC.decode_15(corrupt3)

    # ExactDotF40 exact dot + tail trit + certified early exit
    dot = ExactDotF40.dot_exact([1, 2, 3], [Fraction(1, 2), Fraction(1, 3), Fraction(1, 4)], quantum=Fraction(1, 8))
    ee_pass = ExactDotF40.certified_early_exit([1, 1, 1, 1], [1, 1, 0, 0], threshold=5, prefix_len=2)
    ee_twin_keep = ExactDotF40.certified_early_exit([1, 1, 10, 10], [1, 1, 1, 1], threshold=5, prefix_len=2)

    # Mersenne Tess M61 tamper localization
    clean_b = b"FOUR_FACES_AS_ONE_RELATION"
    bad_b = bytearray(clean_b)
    bad_b[5] ^= 0x20
    bad_b[19] ^= 0x04
    tess = MersenneTessLocalizer.localize_tamper(clean_b, bytes(bad_b))

    # End-to-end 4-face bounded context retrieval
    bce = BoundedContextEngine.audit_end_to_end()

    return {
        "carrier_bias": bias,
        "wind13": {"input_hex": hex(u16_sample), "token": w_tok, "rel_err": w_err},
        "gap_not_space": {"packet": g_pkt, "roundtrip_exact": g_rec == seq, "non_monotone_twin_caught": g_fail_caught},
        "gf16_zero_byte_ecc": {
            "2_nibble_corrected": dec2["status"] == "CORRECTED_2" and list(dec2["data"]) == msg11,
            "3_nibble_uncorrectable_flagged": dec3["status"] == "UNCORRECTABLE",
        },
        "exact_dot_f40": {
            "exact": dot["exact"],
            "tail_trit": dot["tail_trit"],
            "early_exit_pruned": ee_pass["pruned"] and ee_pass["certificate_sound"],
            "tight_envelope_not_pruned": (not ee_twin_keep["pruned"]) and ee_twin_keep["certificate_sound"],
        },
        "mersenne_tess": tess,
        "bounded_context_4face": bce,
        "all_exact": (
            bias["all_exact"]
            and g_rec == seq
            and g_fail_caught
            and dec2["status"] == "CORRECTED_2"
            and list(dec2["data"]) == msg11
            and dec3["status"] == "UNCORRECTABLE"
            and dot["tail_trit"] != 0
            and ee_pass["pruned"]
            and not ee_twin_keep["pruned"]
            and tess["tamper_indices"] == (5, 19)
            and bce["all_exact"]
        ),
    }


__all__ = [
    "BoundedContextEngine",
    "ExactDotF40",
    "GF16ZeroByteECC",
    "GapNotSpaceCodec",
    "M61",
    "MersenneTessLocalizer",
    "Wind13Codec",
    "audit_carrier_bias",
    "run_one_maximum_potential_showcase",
]
