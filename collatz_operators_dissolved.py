#!/usr/bin/env python3
"""Zero-dependency Collatz Operator Dissolution & mod NOT Field Verifier.

Replaces the legacy `sympy` script with exact Z[x, q] polynomial arithmetic and
delegates to `relative_perspectives.discrete.dissolve_collatz_operators`.

Identities verified:
  - D1 (+ dissolved): x + y == (x ^ y) + 2*(x & y) == (x | y) + (x & y)
  - D2 (ledger 2^L * v == 3^k * v + C) from native operators *, /, +
  - D3 (mod NOT field): NOT_m(x) = (-1 - x) mod m is an involution with fixed point (m-1)/2
  - D4 (uniqueness of 3x+1): 3*NOT(x) + q == NOT(3x+q) + 2*(q - 1) identically over Z[x, q]
  - D5 (correlary sign conjugation): F_{3,1}(-x) == -F_{3,-1}(x)
  - D6 (Euclidean block/winding split): x == (x // m)*m + (x % m)
  - CT (adversarial failing twin): odd step commutes with NOT for all q is REJECTED (only q=1)
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from relative_perspectives.discrete import (  # noqa: E402
    collatz_shortcut_ledger,
    dissolve_collatz_operators,
    mod_not_field,
)


def run_collatz_dissolution_checks() -> dict[str, object]:
    """Run all standalone Collatz operator-dissolution checks D1..D6 + CT without sympy."""
    passed = 0

    def check(tag: str, cond: bool, msg: str) -> None:
        nonlocal passed
        print(f"[{'PASS' if cond else 'FAIL'}] {tag}: {msg}")
        if not cond:
            raise AssertionError(f"{tag} failed: {msg}")
        passed += 1

    # D1: + = ^ + 2*& = | + &
    d1_ok = all(
        (a + b) == ((a ^ b) + 2 * (a & b)) == ((a | b) + (a & b))
        for a in range(0, 96, 3)
        for b in range(0, 96, 5)
    )
    check("D1", d1_ok, "+ dissolved into ^ + 2& and | + & across exact integer grid")

    # D2: 2^L * v = 3^k * v + C on returning 3x+5 cycle starting at v=19
    W, M, C, xx = 1, 1, 0, 19
    for _ in range(400):
        if xx % 2 == 0:
            W, M, C, xx = 2 * W, M, C, xx // 2
        else:
            W, M, C, xx = 2 * W, 3 * M, 3 * C + 5 * W, (3 * xx + 5) // 2
        if xx == 19:
            break
    check("D2", W * 19 == M * 19 + C and (W & (W - 1)) == 0 and M == 27, f"2^L*19 == 3^k*19 + C ({W}*19 = {M}*19 + {C})")

    # D3: mod NOT field involution & fixed point (m-1)/2
    inv_ok = all(mod_not_field(mod_not_field(a, m), m) == a for m in range(2, 60) for a in range(m))
    fix_ok = all(mod_not_field((m - 1) // 2, m) == (m - 1) // 2 for m in range(3, 60, 2))
    check("D3", inv_ok and fix_ok, "mod NOT field (-1 - x) mod m is an exact involution with center (m-1)/2")

    # D4 + CT: exact polynomial identity 3*(-1-x)+q - (-1-(3*x+q)) == 2*(q-1)
    core = dissolve_collatz_operators(modulus=24, q_values=(1, 3, 5, 7))
    check("D4", core["symbolic_identity_exact"], f"Z[x,q] identity residual coeffs (x,q,1)={core['d2_polynomial_diff_coeffs_x_q_1']} == [0,2,-2]")

    # D5: F_{3,1}(-x) == -F_{3,-1}(x) over Q
    def fr(xx: int, qq: int) -> Fraction:
        return Fraction(xx, 2) if xx % 2 == 0 else Fraction(3 * xx + qq, 2)

    d5_ok = all(fr(-n, 1) == -fr(n, -1) for n in range(1, 500))
    check("D5", d5_ok, "minus conjugates F_{3,1}(-x) == -F_{3,-1}(x) for n=1..499")

    # D6: % split x == (x // 2^k)*2^k + (x % 2^k)
    check("D6", (27 // 16) * 16 + (27 % 16) == 27, "mod block residue + dropped winding split")

    # CT: q=1 unique NOT-equivariant constant; failing twin q!=1 rejected
    check("CT", core["all_exact"] and core["failing_twin_q3_breaks_commutativity"], "Control CT: q=1 commutes, q!=1 fails by 2(q-1)")

    l27 = collatz_shortcut_ledger(27, q=1, max_steps=160)
    print(f"\n{passed} checks pass (zero sympy / zero external dependencies); q=1 trajectory from 27 closed={l27['reached_one']}.")
    return {"checks_passed": passed, "core": core}


if __name__ == "__main__":
    if "--json" in sys.argv:
        print(json.dumps(dissolve_collatz_operators(), indent=2))
    else:
        run_collatz_dissolution_checks()
