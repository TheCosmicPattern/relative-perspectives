#!/usr/bin/env python3
r"""The arithmetic and bitwise operators dissolved into their native place in the 3x+q / correlary structure,
combined with PRCT (negative rendition + dispersed whole) and the Operators atlas, and the mod NOT field defined.
Zero floats and no third-party package.

Each operator is shown where it shows up on its own (not a tool imposed), the same dissolution as the carriers:

  +  (OP_03)  the offset q / the accumulated C ; via the atlas bridge x+y = (x^y) + 2(x&y) = (x|y)+(x&y)
  -  (OP_02)  the correlary negation x -> -x : F_{3,1}(-x) = -F_{3,-1}(x)  (couples 3x+1 <-> 3x-1 across sign)
  *  (OP_04)  the odd-step multiplier 3 ; M = 3^k is k odd steps
  /  (OP_05)  the halving ; W = 2^L is L halvings, floor quotient x//2
  %  (OP_08)  the residue class x mod 2^L (the block determinant) ; kernel = winding x//2^L (dropped quotient)
  &  (OP_06)  the carry fiber in x+y (the 2(x&y) term) ; the bit overlap of the 2^e-1 runs
  ^  (OP_07)  the carry-free sum (x^y) ; the literal bit pattern (1,101,10001), De Morgan dual of &
  !  (OP_09)  the carrier-relative complement K\H = NOT(x) = -1-x ; the mod NOT field; commutes with the odd step iff q=1

MOD NOT FIELD (OP_08 % + OP_09 !): on K = Z/mZ (a field when m is prime), NOT(x) = (m-1) - x == -1 - x (mod m) is the
carrier-relative complement (K\H), an involution (double complement returns), equal to the reflected remainder
(m-1) - (n mod m). Its one fixed point, for odd m, is the centre (m-1)/2.

THE EMERGENT UNIQUENESS (operator level): 3*NOT(x) + q = NOT(3x+q) + 2(q-1). The odd step commutes with the mod NOT
exactly at q = 1; q != 1 leaves the defect 2(q-1), the + operator's residue. 3x+1 is the one system whose odd step is
NOT-equivariant, and its correlary carries its cycles cleanly: the cycles of 3x+1 on the negatives (-1, -5, -17) are
the negated cycles of 3x-1 on the positives (1, 5, 17).

Type: D1-D6 derived (exact identities over all x / all residues, or exhaustive over the stated range). The control CT
can fail; its failing twin is q != 1 in D4. Not a proof of the Collatz conjecture: the classical question is open.
"""
from __future__ import annotations

import json
import random
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from relative_perspectives.discrete import dissolve_collatz_operators, mod_not_field  # noqa: E402


def run_collatz_dissolution_checks() -> dict[str, object]:
    """Run D1..D6, D4b, D5b and the control CT; every check raises if it does not hold."""
    passed = 0

    def check(tag: str, cond: bool, msg: str) -> None:
        nonlocal passed
        print(f"[{'PASS' if cond else 'FAIL'}] {tag}: {msg}")
        if not cond:
            raise AssertionError(f"{tag} failed: {msg}")
        passed += 1

    core = dissolve_collatz_operators(modulus=24, q_values=(1, 3, 5, 7))

    # D1: + dissolved into ^ and &: x+y = (x^y) + 2(x&y) = (x|y) + (x&y), on 2,000 seeded pairs below 2^20
    rng = random.Random(20261126)
    pairs = [(rng.randrange(1 << 20), rng.randrange(1 << 20)) for _ in range(2000)]
    check("D1", all((a + b) == (a ^ b) + 2 * (a & b) == (a | b) + (a & b) for a, b in pairs),
          "+ (OP_03) is the carry-free sum ^ (OP_07) plus twice the carry fiber & (OP_06), on 2,000 pairs")

    # D2: the ledger 2^L v = 3^k v + C is *, / and + in place; for the cycle of 3x+5 through 19, mu = 2^L - 3^k = q
    led = core["ledger_3x_plus_5_through_19"]
    check("D2", core["ledger_19_mu_equals_q_exact"],
          f"W = 2^L = {led['W']} (/), M = 3^k = {led['M']} (*), C = {led['C']} (+): {led['W']}*19 = {led['M']}*19 + {led['C']}, "
          f"and mu = {led['mu']} = q, so v = C/mu = 19")

    # D3: the mod NOT field NOT(x) = (m-1) - x == -1 - x (mod m): an involution, the reflected remainder, centre fixed
    inv = all(mod_not_field(mod_not_field(a, m), m) == a for m in range(2, 60) for a in range(m))
    eqv = all(mod_not_field(a, m) == (m - 1 - (a % m)) % m for m in range(2, 60) for a in range(2 * m))
    fixed = all(mod_not_field((m - 1) // 2, m) == (m - 1) // 2 for m in range(3, 60, 2))
    check("D3", inv and eqv and fixed,
          "NOT(x) = (m-1)-x == -1-x (mod m) is an involution (OP_09), equals the reflected remainder (OP_08), and fixes (m-1)/2")

    # D4: 3*NOT(x) + q = NOT(3x+q) + 2(q-1), computed over Z[x, q] from the two operators
    check("D4", core["symbolic_identity_exact"],
          f"the difference 3*NOT(x)+q - NOT(3x+q) has coefficients (x, q, 1) = {core['d2_polynomial_diff_coeffs_x_q_1']}: "
          "2(q-1), with no x term")

    # D4b: witness at x = 7: q = 1 has defect 0, q = 5 has defect 8 = 2(5-1)
    d1 = (3 * (-1 - 7) + 1) - (-1 - (3 * 7 + 1))
    d5 = (3 * (-1 - 7) + 5) - (-1 - (3 * 7 + 5))
    check("D4b", d1 == 0 and d5 == 2 * (5 - 1), f"at x = 7: q = 1 defect {d1}, q = 5 defect {d5} = 2(q-1), the +q offset placed")

    # D5: minus conjugates 3x+1 and 3x-1 across sign: F_{3,1}(-x) = -F_{3,-1}(x)
    def fr(xx: int, qq: int) -> Fraction:
        return Fraction(xx, 2) if xx % 2 == 0 else Fraction(3 * xx + qq, 2)

    check("D5", all(fr(-n, 1) == -fr(n, -1) for n in range(1, 500)),
          "F_{3,1}(-x) = -F_{3,-1}(x) for x = 1..499: '-' (OP_02) is the positive <-> negative coupling")

    # D5b: the cycles the correlary carries, from every start up to 2000 in size
    cm = core["correlary_cycle_minima"]
    check("D5b", core["correlary_cycles_exact"],
          f"3x-1 on 1..2000 reaches the cycles through {cm['3x-1 from 1..2000']}; 3x+1 on -2000..-1 reaches "
          f"{cm['3x+1 from -2000..-1']}: the same cycles negated")

    # D6: % in place: x = (x // 2^k) 2^k + (x mod 2^k), the residue kept and the winding as kernel
    r, w = 27 % 16, 27 // 16
    check("D6", 27 == w * 16 + r, f"27 = {w}*16 + {r}: the block residue (kept) and the winding (the kernel)")

    # CT: the claim 'the odd step commutes with NOT for every q' is rejected; only q = 1 commutes
    checks_q = core["q_commutativity_checks"]
    commute_all = all(c["commutes_on_z"] for c in checks_q)
    check("CT", (not commute_all) and core["failing_twin_q3_breaks_commutativity"]
          and [c["q"] for c in checks_q if c["commutes_on_z"]] == [1],
          "control: commuting for all q is rejected; of q = 1, 3, 5, 7 only q = 1 commutes, q = 3 leaves +4")

    print(f"\n{passed} checks pass, with no third-party package. The classical Collatz question stays open.")
    return {"checks_passed": passed, "core": core}


if __name__ == "__main__":
    if "--json" in sys.argv:
        print(json.dumps(dissolve_collatz_operators(), indent=2, default=str))
    else:
        run_collatz_dissolution_checks()
