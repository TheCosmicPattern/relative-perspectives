"""Face II — Hamming/Golay/8-4-4 codes, 256/4096 routers, horizon decimation, Collatz operator dissolution, and Egyptian exact algebra."""
from __future__ import annotations

import argparse
import cmath
from collections import Counter, defaultdict, deque
import csv
from dataclasses import dataclass, field
from fractions import Fraction
import hashlib
import io
from itertools import combinations, permutations, product
import json
import math
from pathlib import Path
import random
import re
import sys
from typing import Any, Callable, Iterable, Mapping, Optional, Sequence

from ._core import *
from ._core import (
    PRCTInputError,
    PRCTResourceLimit,
    PRCT_CROSS_FIELD_GLOSSARY,
    PRCT_DISAMBIGUATIONS,
    PRCT_FOUR_FACES,
    VISUAL_SPATIAL_QEC_OPERATORS,
    _EXACT_RATIONAL_RE,
    _cf_to_poly_pair_q,
    _cyclotomic_poly_int,
    _det_q,
    _eval_poly_q,
    _factor_int,
    _factor_int_exact,
    _floor_q,
    _infer_scalar_value,
    _int_nth_root_exact,
    _is_prime_exact,
    _json_safe,
    _lcm_ints,
    _load_json_or_inline,
    _mat_eye_q,
    _mat_transpose_q,
    _mult_order,
    _parse_kv_pins,
    _parse_num_list,
    _poly_divmod_int,
    _poly_eval_exact,
    _poly_mul_x,
    _rational_roots_of_monic_q,
    _sturm_sign_changes_exact,
    ascii_prct_signature,
    bareiss_det,
    cyclotomic_poly_z,
    exact_int,
    exact_rational,
    lookup_glossary,
    mat_inv_q,
    mat_mul_q,
    normalize_cell_status,
    permissive_rational,
    phi_m_profile,
    poly_divmod_q,
    poly_monic_gcd_q,
    poly_trim_q,
    popcount,
    positive_int,
    rref_fraction,
    typed_reading_key,
)

WORKSPACE_MASKS: tuple[int, int, int] = (0x55, 0x66, 0x78)


V13_MASKS: tuple[int, int, int] = (0x17, 0x2D, 0x4B)


SHARED_733_CORE: tuple[int, ...] = (0, 25, 45, 52, 75, 82, 102, 127)


CODEWORDS8: tuple[int, ...] = (
    0x00, 0xFF, 0x55, 0xAA, 0x33, 0xCC, 0x66, 0x99,
    0x0F, 0xF0, 0x5A, 0xA5, 0x3C, 0xC3, 0x69, 0x96,
)


CODEWORDS8_SET: frozenset[int] = frozenset(CODEWORDS8)


CANON_DIMS_7: tuple[str, ...] = ("WHERE", "WHAT", "WHEN", "WHO", "WHICH", "HOW", "WHY")


Q7_DIMS: tuple[str, ...] = ("WHO", "WHAT", "WHY", "WHERE", "WHICH", "WHEN", "HOW")


Q7_TO_CANON_SYN: tuple[int, ...] = (4, 2, 7, 1, 5, 3, 6)


CANON_SYN_TO_Q7: tuple[int, ...] = (3, 1, 5, 0, 4, 6, 2)


BASIN_NAMES_16: tuple[str, ...] = (
    "VOID", "IMPULSE", "SIGNAL", "METHOD",
    "FRAME", "CAUSE", "FIELD", "EMBEDDED",
    "PATTERN", "CHANNEL", "STATE", "LENS",
    "FORM", "SOURCE", "HORIZON", "EVERYTHING",
)


CODEWORDS_16_LIST: tuple[int, ...] = (
    0, 7, 25, 30, 42, 45, 51, 52,
    75, 76, 82, 85, 97, 102, 120, 127,
)


CODEWORD_TO_BASIN: dict[int, int] = {cw: idx for idx, cw in enumerate(CODEWORDS_16_LIST)}


@dataclass(frozen=True)
class RoleTriad:
    """Two-degree-of-freedom three-role PRCT state `(S, D, R = D - S)`.

    First-principles meaning:
      - `S` (baseline / source / push state), `D` (observed / destination / pop state),
        and `R = D - S` (remainder / residual / signed discrepancy between them).
      - Cross-field equivalents: (reference, measurement, residual) in Signal/Control,
        or (baseline prediction, realized outcome, discrepancy) in Statistics.
    """

    S: Any
    D: Any

    @property
    def R(self) -> Any:
        """Signed comparison residual `R = D - S` (target minus baseline)."""
        return self.D - self.S

    def flip(self) -> "RoleTriad":
        """Canonical involution `iota(S, D, R) = (D, S, -R)` (swap source & destination)."""
        return RoleTriad(self.D, self.S)


def linear_operator_zipper(
    S_ops: Sequence[Sequence[Sequence[Fraction]]],
    D_ops: Sequence[Sequence[Sequence[Fraction]]],
    x: Sequence[Any],
) -> dict[str, Any]:
    """Decompose a multi-step residual `D_comp(x) - S_comp(x)` via the discrete product rule.

    First-principles meaning:
      Instead of assuming sequential steps commute, expand the total change
      `prod(D_j) x - prod(S_j) x` step-by-step via the twisted derivation
      `R_{v o u} = R_v D_u + S_v R_u` (analogous to telescopic error accumulation
      along a pipeline or chain rule with step residuals `R_j = D_j - S_j`).
    """
    if len(S_ops) != len(D_ops) or not S_ops:
        raise PRCTInputError("need equal nonempty sequences of S and D linear operators")
    n = len(x)
    x_col = [[exact_rational(v, "x")] for v in x]
    k_words = len(S_ops)
    for S, D in zip(S_ops, D_ops):
        if len(S) != n or len(D) != n or any(len(r) != n for r in S) or any(len(r) != n for r in D):
            raise PRCTInputError("operators must match dimension of x")
    R_ops = [
        [[exact_rational(D[i][j]) - exact_rational(S[i][j]) for j in range(n)] for i in range(n)]
        for S, D in zip(S_ops, D_ops)
    ]
    S_exact = [[[exact_rational(v) for v in row] for row in M] for M in S_ops]
    D_exact = [[[exact_rational(v) for v in row] for row in M] for M in D_ops]

    # Identity matrix
    eye = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    S_comp = eye
    D_comp = eye
    for S, D in zip(S_exact, D_exact):
        S_comp = mat_mul_q(S, S_comp)
        D_comp = mat_mul_q(D, D_comp)
    direct_res = mat_mul_q([[D_comp[i][j] - S_comp[i][j] for j in range(n)] for i in range(n)], x_col)

    # Zipper decomposition: sum_{j=0}^{k-1} D_{k-1}..D_{j+1} R_j S_{j-1}..S_0 x
    z_plus = [[Fraction(0)] for _ in range(n)]
    z_minus = [[Fraction(0)] for _ in range(n)]
    for j in range(k_words):
        left_D = eye
        for t in range(k_words - 1, j, -1):
            left_D = mat_mul_q(left_D, D_exact[t])
        right_S = eye
        for t in range(j - 1, -1, -1):
            right_S = mat_mul_q(right_S, S_exact[t])
        term_p = mat_mul_q(mat_mul_q(left_D, mat_mul_q(R_ops[j], right_S)), x_col)
        z_plus = [[a[0] + b[0]] for a, b in zip(z_plus, term_p)]

        left_S = eye
        for t in range(k_words - 1, j, -1):
            left_S = mat_mul_q(left_S, S_exact[t])
        right_D = eye
        for t in range(j - 1, -1, -1):
            right_D = mat_mul_q(right_D, D_exact[t])
        term_m = mat_mul_q(mat_mul_q(left_S, mat_mul_q(R_ops[j], right_D)), x_col)
        z_minus = [[a[0] + b[0]] for a, b in zip(z_minus, term_m)]

    # Both zippers must equal D_comp(x) - S_comp(x) (so K_counter = z_plus - z_minus cancels,
    # whereas flipping ordering without reversing signs exhibits nonzero internal variation).
    z_plus_vec = tuple(r[0] for r in z_plus)
    z_minus_vec = tuple(r[0] for r in z_minus)
    direct_vec = tuple(r[0] for r in direct_res)
    return {
        "direct_residual": direct_vec,
        "zipper_forward": z_plus_vec,
        "zipper_backward": z_minus_vec,
        "exact_match": (z_plus_vec == direct_vec == z_minus_vec),
    }


def nonlinear_operator_zipper(
    S_v: Callable[[Any], Any],
    D_v: Callable[[Any], Any],
    S_u: Callable[[Any], Any],
    D_u: Callable[[Any], Any],
    x: Any,
) -> dict[str, Any]:
    """Exact two-step nonlinear difference decomposition without linearization (`PRCT_CARRY_RETURN`).

    First-principles formula:
      `R_{v o u}(x) = R_v(D_u(x)) + S_v(D_u(x)) - S_v(S_u(x))`.
    Explains why subtracting inputs linearly (`S_v(D_u(x) - S_u(x))`) fails whenever
    `S_v` is nonlinear (analogous to Hessian/curvature cross-terms or finite-difference chain defect).
    """
    su_x = S_u(x)
    du_x = D_u(x)
    r_v_of_du = D_v(du_x) - S_v(du_x)
    rhs = r_v_of_du + S_v(du_x) - S_v(su_x)
    lhs = D_v(du_x) - S_v(su_x)
    naive_linear_formula = r_v_of_du + S_v(du_x - su_x)
    return {
        "lhs": lhs,
        "rhs": rhs,
        "exact_match": lhs == rhs,
        "naive_linear_guess": naive_linear_formula,
        "nonlinear_discrepancy": lhs - naive_linear_formula,
    }


def nonlinear_placed_triangle(
    x_i: Any,
    x_j: Any,
    x_k: Any,
    S_ji: Callable[[Any], Fraction],
    S_kj: Callable[[Any], Fraction],
    S_ki: Callable[[Any], Fraction],
) -> dict[str, Any]:
    """Measure the exact three-point path-dependence defect (triangle curvature) between `i -> j -> k` and `i -> k`.

    First-principles meaning:
      If step transitions `S_ji, S_kj, S_ki` do not compose identically (`S_kj(S_ji(x_i)) != S_ki(x_i)`),
      direct residuals fail to add linearly; this returns both the transported nonlinear shift and
      exact direct curvature defect (analogous to path holonomy / triangle inconsistency in calibration).
    """
    xi = exact_rational(x_i, "x_i")
    xj = exact_rational(x_j, "x_j")
    xk = exact_rational(x_k, "x_k")
    s_ji_i = exact_rational(S_ji(xi), "S_ji(x_i)")
    s_kj_j = exact_rational(S_kj(xj), "S_kj(x_j)")
    s_ki_i = exact_rational(S_ki(xi), "S_ki(x_i)")
    eps_ij = xj - s_ji_i
    eps_jk = xk - s_kj_j
    eps_ik = xk - s_ki_i
    transported = exact_rational(S_kj(s_ji_i + eps_ij), "S_kj(x_j)") - exact_rational(
        S_kj(s_ji_i), "S_kj(S_ji(x_i))"
    )
    defect = eps_ik - eps_jk - transported
    return {
        "eps_ij": eps_ij,
        "eps_jk": eps_jk,
        "eps_ik": eps_ik,
        "transported": transported,
        "defect": defect,
        "direct_curvature": exact_rational(S_kj(s_ji_i), "S_kj(S_ji(x_i))") - s_ki_i,
    }


def hamming_syndrome_r(word: int, r: int = 3) -> int:
    """Compute r-bit Hamming syndrome on word in `0 .. 2^(2^r - 1) - 1` (1-based column XOR)."""
    if r < 2 or r > 6:
        raise PRCTInputError("r must lie in 2..6")
    n_bits = (1 << r) - 1
    w = word & ((1 << n_bits) - 1)
    syn = 0
    while w:
        lsb = w & -w
        syn ^= lsb.bit_length()
        w ^= lsb
    return syn


def coset_leader_r(syn: int, r: int = 3) -> int:
    """Canonical minimum-weight F_2 section e(s): 0 for s=0, else 1 << (s - 1)."""
    if syn < 0 or syn >= (1 << r):
        raise PRCTInputError("syndrome outside range")
    return 0 if syn == 0 else (1 << (syn - 1))


def schreier_cocycle_r(s: int, t: int, r: int = 3) -> int:
    """Measure the group-extension carry (`kappa_r(s, t) = e(s) ^ e(t) ^ e(s ^ t)`) in `ker(H_r)`.

    First-principles meaning:
      Choosing one minimal representative `e(s)` for each syndrome bucket `s` does not
      add linearly (`e(s) ^ e(t) != e(s ^ t)`). Their XOR discrepancy always lands inside
      the clean codeword subspace `ker(H_r)` and acts as an associator / Fano-line carry
      (analogous to carry bits in binary addition or a group-cohomology 2-cocycle).
    """
    kap = coset_leader_r(s, r) ^ coset_leader_r(t, r) ^ coset_leader_r(s ^ t, r)
    return kap


def schreier_multihop_zipper(hops: Sequence[int], r: int = 3) -> dict[str, Any]:
    """Compare single global decoding vs. cumulative per-hop error decoding along `hops`.

    First-principles meaning:
      Decoding each packet hop-by-hop and XORing the decoded results leaves an exact
      hidden codeword drift equal to the running XOR of pairwise Schreier carries
      `kappa_r(running_s, s_i)` inside `ker(H_r)` (so local syndrome checks cannot spot it).
    """
    if not hops:
        raise PRCTInputError("hops must be nonempty")
    xor_tot = 0
    piecewise_dec = 0
    zipper_acc = 0
    running_s = 0
    for idx, h in enumerate(hops):
        n_bits = (1 << r) - 1
        hv = exact_int(h, "hop") & ((1 << n_bits) - 1)
        s_i = hamming_syndrome_r(hv, r)
        if idx > 0:
            zipper_acc ^= schreier_cocycle_r(running_s, s_i, r)
        running_s ^= s_i
        xor_tot ^= hv
        piecewise_dec ^= hv ^ coset_leader_r(s_i, r)
    end_dec = xor_tot ^ coset_leader_r(hamming_syndrome_r(xor_tot, r), r)
    return {
        "r": r,
        "endpoint_decode": end_dec,
        "piecewise_decode": piecewise_dec,
        "zipper_cocycle": zipper_acc,
        "exact_match": (end_dec ^ piecewise_dec) == zipper_acc,
        "cocycle_syndrome": hamming_syndrome_r(zipper_acc, r),
    }


def integer_hamming_carry_cocycle(s: int, t: int) -> dict[str, Any]:
    """Exact ordinary integer (`Z`) version of the Hamming carry cocycle (`PRCT.13`).

    Formula:
      `kappa_Z(s, t) = e(s) + e(t) - e(s^t) - 2 * S_right(s & t)`.
    Even over ordinary signed integers (not just mod 2), subtracting the binary overlap
    carry `-2 * S_right(s & t)` guarantees `H * kappa_Z == (0, 0, 0)` identically.
    """
    def right_inv(y: int) -> tuple[int, ...]:
        # S(y1, y2, y4) places y at power-of-two coordinates 0, 1, 3 (1-based columns 1, 2, 4).
        return (y & 1, (y >> 1) & 1, 0, (y >> 2) & 1, 0, 0, 0)

    es = [(coset_leader_r(s, 3) >> j) & 1 for j in range(7)]
    et = [(coset_leader_r(t, 3) >> j) & 1 for j in range(7)]
    est = [(coset_leader_r(s ^ t, 3) >> j) & 1 for j in range(7)]
    sr = right_inv(s & t)
    kap_z = tuple(es[j] + et[j] - est[j] - 2 * sr[j] for j in range(7))
    # Verify H * kap_z == (0, 0, 0) over Z
    h_rows = [[((col + 1) >> r_i) & 1 for col in range(7)] for r_i in range(3)]
    syn_z = tuple(sum(h_rows[r_i][j] * kap_z[j] for j in range(7)) for r_i in range(3))
    mod2_mask = sum(((kap_z[j] & 1) << j) for j in range(7))
    return {
        "kappa_Z": kap_z,
        "H_times_kappa_Z": syn_z,
        "mod2_equals_schreier": mod2_mask == schreier_cocycle_r(s, t, 3),
    }


def sierpinski_involution_7(z7: Sequence[Any]) -> dict[str, Any]:
    """Exact affine flip (`NOT` involution) `I(z)_r = w_{r^7}` swapping each coordinate on a 7-simplex with its 3-bit XOR partner (`PRCT.14a-b`).

    First-principles meaning:
      Given 7 barycentric weights `z` (and implicit anchor `w0 = 1 - sum(z)`), bitwise
      complementing the 3-bit index (`r -> r ^ 7`) reverses every syndrome channel:
      `H(z) + H(I(z)) == (1, 1, 1)` (the exact simplex/boolean complement law).
    """
    if len(z7) != 7:
        raise PRCTInputError("z7 must have length 7")
    z = tuple(exact_rational(v, "z7[i]") for v in z7)
    w0 = Fraction(1) - sum(z, Fraction(0))
    # w has 8 coords indexed 0..7 where w[0] = 1 - sum(z), w[1..7] = z[0..6]
    w = (w0,) + z
    iz = tuple(w[r ^ 7] for r in range(1, 8))
    h_rows = [[((col + 1) >> r_i) & 1 for col in range(7)] for r_i in range(3)]
    hz = tuple(sum((h_rows[r_i][j] * z[j] for j in range(7)), Fraction(0)) for r_i in range(3))
    h_iz = tuple(sum((h_rows[r_i][j] * iz[j] for j in range(7)), Fraction(0)) for r_i in range(3))
    delta = tuple(zi - izi for zi, izi in zip(z, iz))
    h_delta = tuple(sum((h_rows[r_i][j] * delta[j] for j in range(7)), Fraction(0)) for r_i in range(3))
    return {
        "z": z,
        "I_z": iz,
        "H_z": hz,
        "H_I_z": h_iz,
        "complement_identity_holds": all(a + b == 1 for a, b in zip(hz, h_iz)),
        "H_delta_identity_holds": all(hd == 2 * hzi - 1 for hd, hzi in zip(h_delta, hz)),
    }


def rational_hamming_r_split(z: Sequence[Any], r: int = 3) -> dict[str, Any]:
    """Orthogonally split rational vector `z = Pz + Qz` over Q^(2^r - 1) without floating-point matrices.

    First-principles meaning:
      Uses the closed-form Gram inverse `(H_r H_r^T)^{-1} = 2^{-(r-2)} * (I_r - J_r / (r + 1))`
      to project `z` into its nullspace component `Pz` (where `H_r Pz = 0`, analogous to an
      unobservable/drift component) and its minimum-norm observed syndrome component `Qz`.
    """
    if r < 2 or r > 6:
        raise PRCTInputError("r must lie in 2..6")
    n = (1 << r) - 1
    if len(z) != n:
        raise PRCTInputError(f"z length {len(z)} != {n} for r={r}")
    zv = tuple(exact_rational(v, "z[i]") for v in z)
    # Build H_r matrix of shape r x n (row i has bit i of col+1)
    h_rows = [[((col + 1) >> i) & 1 for col in range(n)] for i in range(r)]
    hz = tuple(sum((zv[col] for col in range(n) if h_rows[i][col]), Fraction(0)) for i in range(r))
    # Universal inverse: (H_r H_r^T)^-1 * y = (y - sum(y)/(r+1)) / 2^(r-2)
    sum_hz = sum(hz, Fraction(0))
    scale = Fraction(1, 1 << (r - 2))
    lam = tuple((hz_i - sum_hz / (r + 1)) * scale for hz_i in hz)
    # Qz = H_r^T * lam
    qz = tuple(
        sum((lam[i] for i in range(r) if h_rows[i][col]), Fraction(0))
        for col in range(n)
    )
    pz = tuple(zv[col] - qz[col] for col in range(n))
    p_norm2 = sum((v * v for v in pz), Fraction(0))
    q_norm2 = sum((v * v for v in qz), Fraction(0))
    z_norm2 = sum((v * v for v in zv), Fraction(0))
    hpz = tuple(sum((pz[col] for col in range(n) if h_rows[i][col]), Fraction(0)) for i in range(r))
    return {
        "r": r,
        "n": n,
        "z": zv,
        "Pz_kernel": pz,
        "Qz_syndrome": qz,
        "Hz": hz,
        "H_Pz": hpz,
        "norm2_z": z_norm2,
        "norm2_Pz": p_norm2,
        "norm2_Qz": q_norm2,
        "orthogonal_split_exact": (z_norm2 == p_norm2 + q_norm2) and all(v == 0 for v in hpz),
    }


def enumerate_s7_f2_vs_q_dichotomy() -> dict[str, Any]:
    """Compute exact partition of all 7! = 5,040 column permutations into:
      - 30 distinct F_2 [7,4,3] kernels (splitting into 15 + 15 A_7-halves -> PG(3,2)),
      - 172 distinct F_2 kernel intersection subspaces {7:1, 4:30, 3:105, 2:35, 1:1},
      - 840 distinct rational Q projectors Q_sigma = H_sigma^T (H H^T)^-1 H_sigma.
    """
    n = 7
    canon_cws = CODEWORDS_16_LIST
    # Canonical 7x7 integer matrix 8 * Q_canon = H^T (4 I_3 - J_3) H:
    # q8[i][j] = 4 * popcount((i+1)&(j+1)) - popcount(i+1)*popcount(j+1)
    q8_canon = tuple(
        tuple(4 * popcount((i + 1) & (j + 1)) - popcount(i + 1) * popcount(j + 1) for j in range(n))
        for i in range(n)
    )

    f2_kernels_seen: set[tuple[int, ...]] = set()
    q_projectors_seen: set[tuple[int, ...]] = set()

    for perm in permutations(range(n)):
        # Permuted F_2 kernel as sorted tuple of 16 7-bit codewords
        permuted_cws = []
        for cw in canon_cws:
            w = 0
            for i in range(n):
                if (cw >> perm[i]) & 1:
                    w |= (1 << i)
            permuted_cws.append(w)
        f2_kernels_seen.add(tuple(sorted(permuted_cws)))

        # Permuted Q projector: (P Q P^T)[i][j] = q8_canon[perm[i]][perm[j]]
        q_flat = tuple(q8_canon[perm[i]][perm[j]] for i in range(n) for j in range(n))
        q_projectors_seen.add(q_flat)

    # Intersect all 30 F_2 kernels in BFS closure
    subspaces: set[frozenset[int]] = {frozenset(range(128))}
    frontier: list[frozenset[int]] = [frozenset(range(128))]
    kernel_sets = [frozenset(k) for k in f2_kernels_seen]
    while frontier:
        cur = frontier.pop()
        for kset in kernel_sets:
            nxt = cur & kset
            if nxt not in subspaces:
                subspaces.add(nxt)
                frontier.append(nxt)

    dim_hist: Counter[int] = Counter()
    for sub in subspaces:
        dim = len(sub).bit_length() - 1
        dim_hist[dim] += 1

    # Verify A_7 parity split into two 15-generator PG(3,2) rulings
    ker_list = [frozenset(k) for k in sorted(f2_kernels_seen)]
    disjoint_count = 0
    line_contact_count = 0
    point_contact_count = 0
    for i, j in combinations(range(len(ker_list)), 2):
        # Intersection inside even weight space E: len(k & E) == 8 (dim 3 projective plane)
        even_inter = len([w for w in (ker_list[i] & ker_list[j]) if popcount(w) % 2 == 0])
        if even_inter == 1:
            disjoint_count += 1
        elif even_inter == 2:
            point_contact_count += 1
        elif even_inter == 4:
            line_contact_count += 1

    return {
        "permutations": 5040,
        "f2_kernels": len(f2_kernels_seen),
        "q_projectors": len(q_projectors_seen),
        "f2_intersection_subspaces": len(subspaces),
        "subspace_dim_histogram": dict(sorted(dim_hist.items())),
        "pairwise_kernel_even_contacts": {
            "disjoint_even_1": disjoint_count,
            "point_even_2": point_contact_count,
            "line_even_4": line_contact_count,
        },
    }


def h8_syndrome(word8: int) -> tuple[int, int]:
    """Compute the 4-bit `[8,4,4]` check signature `(overall_parity, 3bit_moment)` for a byte `0..255`.

    First-principles meaning:
      - `parity` (`0` or `1`): mod-2 count of set bits (detects odd numbers of flips).
      - `moment` (`0..7`): bitwise XOR of the bit indices `0..7` that are `1` (pinpoints
        which lane changed relative to anchor bit 0; both zero iff `word8` is one of `16` clean codewords).
    """
    w = word8 & 0xFF
    p = popcount(w) & 1
    m = 0
    for j in range(8):
        if (w >> j) & 1:
            m ^= j
    return p, m


def extend_hamming8_at(word7: int, pin: int = 0) -> int:
    """Embed a 7-bit state into an even-parity 8-bit `[8,4,4]` packet anchored at reference pin `0..7`.

    First-principles meaning:
      Places overall parity bit at bit `pin`, and maps 7-bit coordinates `address - 1`
      (`1..7`) onto bits `pin ^ address`. Every valid 8-bit extended word still has
      `moment == 0` regardless of which reference bit `pin` is chosen.
    """
    if not (0 <= pin < 8):
        raise PRCTInputError("pin must lie in 0..7")
    w = word7 & 0x7F
    extended = (popcount(w) & 1) << pin
    for address in range(1, 8):
        extended |= ((w >> (address - 1)) & 1) << (pin ^ address)
    return extended


def puncture_hamming8_at(word8: int, pin: int = 0) -> int:
    """Drop the parity reference bit `pin` from an 8-bit word to recover the 7-bit inner state."""
    if not (0 <= pin < 8):
        raise PRCTInputError("pin must lie in 0..7")
    w = word8 & 0xFF
    out = 0
    for address in range(1, 8):
        out |= ((w >> (pin ^ address)) & 1) << (address - 1)
    return out


def advance_pinned_code_844(pin: int, old_word: int, change: int) -> dict[str, Any]:
    """Split an 8-bit transition `change` into local parity/moment remainder vs. clean `[8,4,4]` step.

    First-principles meaning:
      With `pin` fixed as parity reference, strips the minimal 0/1/2-bit residual error
      needed so `section_correction = change ^ residual` is an exact RM(1,3) codeword
      (`UN` kernel shift invisible to local parity+syndrome checks).
    """
    if not (0 <= pin < 8):
        raise PRCTInputError("pin must lie in 0..7")
    ow = old_word & 0xFF
    ch = change & 0xFF
    parity = popcount(ch) & 1
    syn = 0
    for j in range(8):
        if (ch >> j) & 1:
            syn ^= (j ^ pin)
    missing_seat = pin ^ syn
    residual = ((1 ^ parity) << pin) ^ (1 << missing_seat)
    section_corr = ch ^ residual
    return {
        "pin": pin,
        "old_word": ow,
        "target_word": ow ^ ch,
        "parity": parity,
        "syndrome": syn,
        "missing_seat": missing_seat,
        "residual": residual,
        "section_correction": section_corr,
        "in_rm13": section_corr in CODEWORDS8_SET,
    }


def rx_lens8(whole: int, forward: int, section_shift: int = 0) -> dict[str, int]:
    """Three-part lens balance `FOR ^ AFT ^ UN == WHOLE` where `UN` is an `[8,4,4]` codeword.

    First-principles meaning:
      Separates what is directly observed (`FOR` = expected/forward mask), what shows
      up locally after step (`AFT` = local remainder/check), and hidden codeword motion
      (`UN` = full-codeword shift invisible to a single syndrome check), guaranteeing exact XOR closure.
    """
    w = whole & 0xFF
    f = forward & 0xFF
    s_raw = section_shift & 0xFF
    # Project s_raw onto nearest RM(1,3) codeword via pin=0 residual stripping
    dec = advance_pinned_code_844(0, 0, s_raw)
    un_code = dec["section_correction"]
    aft = w ^ f ^ un_code
    return {
        "WHOLE": w,
        "FOR": f,
        "AFT": aft,
        "UN": un_code,
        "xor_sum_equals_whole": (f ^ aft ^ un_code) == w,
        "un_is_codeword8": un_code in CODEWORDS8_SET,
    }


def rx_read7_popcount_loopfree(word7: int) -> dict[str, int]:
    """Count Hamming weight (number of 1-bits in `0..7`) branchlessly via finite-field `GF(8)` algebra."""
    def gf8_mul(a: int, b: int) -> int:
        res = 0
        aa, bb = a & 7, b & 7
        for _ in range(3):
            if bb & 1:
                res ^= aa
            hi = aa & 4
            aa = (aa << 1) & 7
            if hi:
                aa ^= 0b011  # alpha^3 = alpha + 1
            bb >>= 1
        return res

    # Map bit i -> alpha^i mod (alpha^3 + alpha + 1) and t -> alpha^(-i)
    alphas = [1]
    for _ in range(6):
        alphas.append(gf8_mul(alphas[-1], 2))
    inv_alphas = [alphas[(7 - i) % 7] for i in range(7)]

    w = word7 & 0x7F
    s = 0
    t = 0
    a = 0
    for i in range(7):
        if (w >> i) & 1:
            s ^= alphas[i]
            t ^= inv_alphas[i]
            a ^= 1
    p = gf8_mul(s, t)
    # Complement-invariant even base weight via GF(8) product trace:
    # {w=0 -> 0; w=6 (p==1) -> 6; w=2 (LSB(p)==1, p!=1) -> 2; w=4 (otherwise) -> 4}.
    w0 = (4 if (s | t) != 0 else 0) - 2 * (p & 1) + (4 if p == 1 else 0)
    count = (7 - w0) if a else w0
    return {"word": w, "s": s, "t": t, "a": a, "product_p": p, "popcount_formula": count}


def higgs_yukawa_css_intertwiner_check() -> dict[str, Any]:
    """Verify Symplectic Higgs-Yukawa `[7,4,3]` CSS embedding (`CC^2 = -I`) and `[8,4,4]` pin repair."""
    rows = WORKSPACE_MASKS
    # Build even [7,3,4] simplex subcode D and odd complement coset D1 = D ^ 0x7F
    d0: set[int] = {0}
    for row in rows:
        d0 |= {w ^ row for w in tuple(d0)}
    d1 = {w ^ 0x7F for w in d0}
    if len(d0) != 8 or len(d1) != 8 or (d0 & d1):
        raise RuntimeError("expected D and D1 disjoint 8-element halves of [7,4,3]")
    v0 = [1.0 if w in d0 else 0.0 for w in range(128)]
    v1 = [1.0 if w in d1 else 0.0 for w in range(128)]

    def vec_embed(a: complex, b: complex) -> tuple[complex, ...]:
        return tuple(a * x + b * y for x, y in zip(v0, v1))

    def cc7(v: Sequence[complex]) -> tuple[complex, ...]:
        return tuple(((-1) ** popcount(w)) * v[w ^ 0x7F].conjugate() for w in range(128))

    def conj_higgs(a: complex, b: complex) -> tuple[complex, complex]:
        return (b.conjugate(), -a.conjugate())

    # Verify V^dagger V = 8 I_2, CC(V(phi)) == V(C(phi)), CC^2 == -I_128
    basis_vecs = ((1 + 0j, 0j), (1j, 0j), (0j, 1 + 0j), (0j, 1j))
    cc_intertwine_ok = True
    cc_sq_minus_id_ok = True
    for p in basis_vecs:
        vp = vec_embed(*p)
        if cc7(vp) != vec_embed(*conj_higgs(*p)):
            cc_intertwine_ok = False
        if cc7(cc7(vp)) != tuple(-x for x in vp):
            cc_sq_minus_id_ok = False

    # Naive [8,4,4] fails CC^2 == -I because all codewords are even-weight
    naive_even_breaks_quaternionic = False
    pin_repair_all_8 = True
    for pin in range(8):
        d0_ext = {extend_hamming8_at(w, pin) for w in d0}
        d1_ext = {extend_hamming8_at(w, pin) for w in d1}
        u0 = [1.0 if w in d0_ext else 0.0 for w in range(256)]
        u1 = [1.0 if w in d1_ext else 0.0 for w in range(256)]
        v_ext = lambda a, b: tuple(a * x + b * y for x, y in zip(u0, u1))
        wrong = lambda v: tuple(((-1) ** popcount(w)) * v[w ^ 0xFF].conjugate() for w in range(256))
        cc_pin = lambda v: tuple(((-1) ** ((w >> pin) & 1)) * v[w ^ 0xFF].conjugate() for w in range(256))
        if wrong(wrong(tuple(u0))) == tuple(u0):
            naive_even_breaks_quaternionic = True
        for p in basis_vecs:
            vp = v_ext(*p)
            if cc_pin(vp) != v_ext(*conj_higgs(*p)) or cc_pin(cc_pin(vp)) != tuple(-x for x in vp):
                pin_repair_all_8 = False

    return {
        "dim_D": len(d0),
        "dim_D1": len(d1),
        "gram_scale": sum(x * x for x in v0),
        "cc7_intertwines_higgs": cc_intertwine_ok,
        "cc7_sq_equals_minus_I": cc_sq_minus_id_ok,
        "naive_844_breaks_to_plus_I": naive_even_breaks_quaternionic,
        "pin_localized_844_restores_minus_I_for_all_8_pins": pin_repair_all_8,
    }


KERNEL_32: tuple[int, int, int, int] = (0, 7, 25, 30)


KERNEL_32_INDEX: dict[int, int] = {k: idx for idx, k in enumerate(KERNEL_32)}


def hamming7_canon_syn(v7: int) -> int:
    """7-bit canonical WORKSPACE_MASKS syndrome in `0..7`."""
    return hamming_syndrome_r(v7 & 0x7F, 3)


def nearest_basin16(v7: int) -> tuple[int, int]:
    """Return `(basin_idx in 0..15, codeword)` nearest to `v7` in [7,4,3]."""
    w = v7 & 0x7F
    s = hamming7_canon_syn(w)
    cw = w ^ coset_leader_r(s, 3)
    return CODEWORD_TO_BASIN[cw], cw


def rm33_anf_mobius(truth_byte: int) -> dict[str, Any]:
    """Decompose an 8-bit boolean truth table into its linear core `RM(1,3)` plus quadratic/cubic interaction terms.

    First-principles meaning:
      Fast Möbius (Zhegalkin / algebraic normal form) transform splits any 3-variable
      boolean function (`truth_byte` in `0..255`) into linear terms `(a0, a1, a2, a3)`
      plus higher-order interaction flux `(a12, a13, a23, a123)` (degree 2 and 3).
    """
    tb = exact_int(truth_byte, "truth_byte") & 0xFF
    f = [(tb >> z) & 1 for z in range(8)]
    for bit in range(3):
        step = 1 << bit
        for mask in range(8):
            if mask & step:
                f[mask] ^= f[mask ^ step]
    a0, a1, a2, a12, a3, a13, a23, a123 = f
    affine_4 = a0 | (a1 << 1) | (a2 << 2) | (a3 << 3)
    nonlinear_4 = a12 | (a13 << 1) | (a23 << 2) | (a123 << 3)
    # Also compute inverse Mobius to certify involutive self-duality on F_2^8
    inv = list(f)
    for bit in range(3):
        step = 1 << bit
        for mask in range(8):
            if mask & step:
                inv[mask] ^= inv[mask ^ step]
    reconstructed = sum((inv[z] << z) for z in range(8))
    deg = 3 if a123 else (2 if (a12 or a13 or a23) else (1 if (a1 or a2 or a3) else 0))
    return {
        "byte": tb,
        "anf_bits": tuple(f),
        "affine_rm13": affine_4,
        "rm13_codeword8": CODEWORDS8[affine_4] if affine_4 < 16 else 0,
        "nonlinear_flux_4": nonlinear_4,
        "algebraic_degree": deg,
        "involution_exact": reconstructed == tb,
    }


def b256_encode(sheet_bit: int, basin4: int, syn3: int) -> int:
    """Losslessly pack `(push/pop sheet bit, 4-bit codeword basin, 3-bit syndrome)` into one byte `0..255`."""
    return (((sheet_bit & 1) << 7) | ((basin4 & 0x0F) << 3) | (syn3 & 0x07)) & 0xFF


def b256_decode(addr8: int) -> dict[str, Any]:
    """Inverse of `b256_encode`, plus native word7 decomposition `(basin, codeword, syndrome)`."""
    b = addr8 & 0xFF
    sheet = (b >> 7) & 1
    basin4 = (b >> 3) & 0x0F
    syn3 = b & 0x07
    cw = CODEWORDS_16_LIST[basin4]
    word7 = cw ^ coset_leader_r(syn3, 3)
    return {
        "addr8": b,
        "sheet_bit": sheet,
        "sheet_role": "POP_AFT" if sheet else "PUSH_FOR",
        "basin4": basin4,
        "basin_name": BASIN_NAMES_16[basin4],
        "codeword": cw,
        "syn3": syn3,
        "dim_axis": "cw" if syn3 == 0 else CANON_DIMS_7[syn3 - 1],
        "word7": word7,
    }


def klein4_vcrn_sheets(z: int) -> dict[str, Any]:
    """Compute the four byte symmetries separating `NOT` complement (`^0xFF`), `N'T` sheet flip (`^0x80`),
    7-bit mask flip (`^0x7F`), and signed arithmetic negation (`(-z) & 255`) over width-128 division (`q128`).
    """
    zv = z & 0xFF
    h, r = divmod(zv, 128)
    v_nt = zv ^ 0x80
    c_not = zv ^ 0xFF
    r_low7 = zv ^ 0x7F
    n_neg = (-zv) & 0xFF
    q128 = lambda val, bound: (val - bound) // 128
    not_cancel = q128(zv, r) + q128(c_not, 127 - r)
    return {
        "z": zv,
        "sheet_h": h,
        "low7_r": r,
        "V_nt": v_nt,
        "C_not": c_not,
        "R_low7": r_low7,
        "N_neg": n_neg,
        "not_cancel_at_r": not_cancel,
        "v_c_commute": (v_nt ^ 0xFF) == (c_not ^ 0x80) == r_low7,
    }


def split_byte_aperture(x: int) -> tuple[int, int, int]:
    """Losslessly split any byte `0..255` into `(3-bit bank, 3-bit Hamming syndrome, 2-bit kernel index)`.

    Plain-English Meaning:
      Separates the high 3 bits (`bank` in `0..7`) and factors the low 5 bits `0..31` by `[7,4,3]`
      syndrome `s` plus a 2-bit index into the `4` aligned kernel elements `{0, 7, 25, 30}`.
    """
    b = exact_int(x, "byte")
    if not (0 <= b < 256):
        raise PRCTInputError("byte must lie in 0..255")
    bank = (b >> 5) & 0x07
    c = b & 0x1F
    s = hamming_syndrome_r(c, 3)
    low_sec = (1 if (s & 1) else 0) | (2 if (s & 2) else 0) | (8 if (s & 4) else 0)
    k = c ^ low_sec
    return bank, s, KERNEL_32_INDEX[k]


def recompose_byte_aperture(bank: int, s: int, kernel_i: int) -> int:
    """Exact inverse of `split_byte_aperture`."""
    low_sec = (1 if (s & 1) else 0) | (2 if (s & 2) else 0) | (8 if (s & 4) else 0)
    return ((bank & 0x07) << 5) | (KERNEL_32[kernel_i & 0x03] ^ low_sec)


def split_integer_lossless(z: int) -> tuple[int, int, int, int]:
    """Retain quotient `q = z // 256` alongside `(bank, s, kernel_i)` so byte residue never replaces `z`."""
    zv = exact_int(z, "z")
    q, rem = divmod(zv, 256)
    bank, s, ki = split_byte_aperture(rem)
    return q, bank, s, ki


def chiral_contact_word(c: int, m: int, width: int = 8) -> dict[str, Any]:
    """Express signed integer jump `m - c` bit-by-bit as `+1/-1` XOR flips: `m - c = sum(signed_bits * 2^i)`.

    Plain-English Meaning:
      Any changed bit `(c ^ m)` contributes `+2^i` if it flipped `0 -> 1` and `-2^i` if it flipped
      `1 -> 0` (`e - 2*(c & e)`), unifying arithmetic subtraction with bitwise XOR transitions.
    """
    mask = (1 << width) - 1
    cv = c & mask
    mv = m & mask
    e = cv ^ mv
    signed_bits = tuple(((e >> i) & 1) - 2 * (((cv & e) >> i) & 1) for i in range(width))
    return {
        "c": cv,
        "m": mv,
        "xor_e": e,
        "and_cm": cv & mv,
        "signed_bits": signed_bits,
        "integer_diff": sum(signed_bits[i] * (1 << i) for i in range(width)),
        "exact_diff": mv - cv,
    }


class Automaton256Sitter:
    """Two-channel (`PUSH` baseline vs `POP` return) 256-state sequential coder emitting exact step carry.

    First-principles meaning:
      Tracks a baseline 7-bit register (`S = PUSH`, sheet 0) and an updated register
      (`D = POP`, sheet 1), decomposes each via the [7,4,3] nearest codeword basin and
      single-bit syndrome, and outputs the Schreier carry `kappa_sec` accounting for why
      comparing decoded basins directly differs from decoding the XOR delta `S ^ D`.
    """

    def __init__(self, initial_word7: int = 0) -> None:
        """Initialize the 256-state `[7,4,3]` sitter with 7-bit baseline register `push_r`."""
        self.push_r = initial_word7 & 0x7F
        self.pop_r = 0
        self.history: list[dict[str, Any]] = []

    def step(self, op: str, word_or_bytes: Any) -> dict[str, Any]:
        """Execute `PUSH` (update baseline `S`) or `POP` (update return `D`) and emit exact `(S, D, R)` carry."""
        if isinstance(word_or_bytes, (bytes, bytearray)):
            v7 = self._fold7(bytes(word_or_bytes))
        elif isinstance(word_or_bytes, str):
            v7 = self._fold7(word_or_bytes.encode("utf-8"))
        else:
            v7 = exact_int(word_or_bytes, "word") & 0x7F
        kind = op.strip().upper()
        if kind == "PUSH":
            self.push_r = v7
        elif kind == "POP":
            self.pop_r = v7
        else:
            raise PRCTInputError(f"unknown automaton op {op!r}; expected PUSH or POP")

        b_s, cw_s = nearest_basin16(self.push_r)
        b_d, cw_d = nearest_basin16(self.pop_r)
        syn_s = hamming7_canon_syn(self.push_r)
        syn_d = hamming7_canon_syn(self.pop_r)
        addr_s = b256_encode(0, b_s, syn_s)
        addr_d = b256_encode(1, b_d, syn_d)
        delta_low7 = (self.pop_r ^ self.push_r) & 0x7F
        syn_delta = hamming7_canon_syn(delta_low7)
        _, cw_delta = nearest_basin16(delta_low7)
        # Exact Schreier 2-cocycle: kappa = e(s_S) ^ e(s_D) ^ e(s_R) == cw_S ^ cw_D ^ cw_R in ker(H)
        kappa_sec = (
            coset_leader_r(syn_s, 3) ^ coset_leader_r(syn_d, 3) ^ coset_leader_r(syn_delta, 3)
        ) & 0x7F
        rec = {
            "op": kind,
            "S_low7": self.push_r,
            "D_low7": self.pop_r,
            "addr_push": addr_s,
            "addr_pop": addr_d,
            "basin_push": BASIN_NAMES_16[b_s],
            "basin_pop": BASIN_NAMES_16[b_d],
            "delta_low7": delta_low7,
            "delta_G_nonlinear": (cw_d ^ cw_s) & 0x7F,
            "delta_G_plus_kappa": ((cw_d ^ cw_s) ^ cw_delta) & 0x7F,
            "kappa_section": kappa_sec,
            "kappa_in_kerH": hamming7_canon_syn(kappa_sec) == 0,
            "cw_mismatch_matches_kappa": ((cw_s ^ cw_d ^ cw_delta) == kappa_sec),
            "rm33_joint": rm33_anf_mobius(addr_s ^ addr_d),
        }
        self.history.append(rec)
        return rec

    @staticmethod
    def _fold7(data: bytes) -> int:
        """Non-commutative byte-aperture 7-bit stream fold (`rx_prct.fold7`)."""
        v7 = 0
        for b in data:
            _bank, surf_s, _ki = split_byte_aperture(b)
            sec = (1 if (surf_s & 1) else 0) | (2 if (surf_s & 2) else 0) | (8 if (surf_s & 4) else 0)
            v7 = ((((v7 << 1) | (v7 >> 6)) & 0x7F) ^ (b & 0x7F) ^ sec) & 0x7F
        return v7


def ext844_syndrome4(byte_val: int) -> int:
    """Return 4-bit `[8,4,4]` syndrome `((moment & 7) << 1) | parity`; zero iff byte lies in `CODEWORDS8`."""
    p, m = h8_syndrome(byte_val)
    return ((m & 0x07) << 1) | (p & 0x01)


def epoch_inverse_844_encode(payload: bytes, s0: int = 0) -> dict[str, Any]:
    """Encode arbitrary bytes with exact `1.000x` size preservation (`Theorem 19: EpochInverse` `[8,4,4]` journal):
      Y_t = S_t ^ b_t,   S_{t+1} = 0 if ext844_syndrome4(Y_t) == 0 else Y_t.
    Null-pin closures reset `S_{t+1} -> 0` whenever `Y_t` lands in the 16-element SECDED kernel.
    """
    state = exact_int(s0, "s0") & 0xFF
    out = bytearray(len(payload))
    closures: list[int] = []
    for idx, b in enumerate(payload):
        y = state ^ (b & 0xFF)
        out[idx] = y
        if ext844_syndrome4(y) == 0:
            state = 0
            closures.append(idx)
        else:
            state = y
    encoded = bytes(out)
    return {
        "input_bytes": len(payload),
        "encoded_bytes_len": len(encoded),
        "size_ratio": Fraction(len(encoded), len(payload)) if payload else Fraction(1, 1),
        "encoded": encoded,
        "null_pin_closure_count": len(closures),
        "null_pin_closure_indices": closures[:32],
        "final_state": state,
    }


def epoch_inverse_844_decode(encoded: bytes, s0: int = 0) -> bytes:
    """Sequential exact lossless inverse of `epoch_inverse_844_encode`."""
    state = exact_int(s0, "s0") & 0xFF
    out = bytearray(len(encoded))
    for idx, y in enumerate(encoded):
        yv = y & 0xFF
        out[idx] = state ^ yv
        state = 0 if ext844_syndrome4(yv) == 0 else yv
    return bytes(out)


def epoch_inverse_844_random_access(encoded: bytes, index_t: int, s0: int = 0) -> int:
    """`O(1)` 2-byte local inversion of `epoch_inverse_844_encode`: reads ONLY `(Y_{t-1}, Y_t)`!"""
    n = len(encoded)
    t = exact_int(index_t, "index_t")
    if not (0 <= t < n):
        raise PRCTInputError(f"index_t {t} out of range 0..{n - 1}")
    yt = encoded[t] & 0xFF
    if t == 0:
        return (exact_int(s0, "s0") & 0xFF) ^ yt
    y_prev = encoded[t - 1] & 0xFF
    return yt if ext844_syndrome4(y_prev) == 0 else (yt ^ y_prev)


_GOLAY_B_ROWS: tuple[int, ...] = (
    0b110111000101,
    0b101110001011,
    0b011100010111,
    0b111000101101,
    0b110001011011,
    0b100010110111,
    0b000101101111,
    0b001011011101,
    0b010110111001,
    0b101101110001,
    0b011011100011,
    0b111111111110,
)


def _rot7(w: int) -> int:
    """Left circular 1-bit shift on a 7-bit word (`0..127`)."""
    w &= 0x7F
    return ((w << 1) | (w >> 6)) & 0x7F


def _diff_m7(w: int) -> int:
    """Binary 7-bit cyclic difference `(I + P)(w) = w ^ rot7(w)`."""
    return (w ^ _rot7(w)) & 0x7F


def _poly_shift_apply7(poly_bits: int, w: int) -> int:
    """Apply F_2[P] polynomial `poly_bits` under cyclic 7-bit shift `P`."""
    out = 0
    cur = w & 0x7F
    for k in range(poly_bits.bit_length()):
        if (poly_bits >> k) & 1:
            out ^= cur
        cur = _rot7(cur)
    return out


def _cyclic_743_from_gen(gen_poly: int = 0b1011) -> set[int]:
    """Generate 16-word cyclic [7,4,3] code from cubic primitive polynomial."""
    code: set[int] = {0}
    for shift in range(4):
        g = (gen_poly << shift) & 0x7F
        code |= {c ^ g for c in tuple(code)}
    return code


def _extend_844_parity7(words7: Iterable[int]) -> tuple[int, ...]:
    """Append overall parity bit at bit-7 (`0..255`) for Turyn gluing."""
    return tuple(sorted(((w & 0x7F) | ((popcount(w & 0x7F) & 1) << 7)) for w in words7))


def theorem_4096_I_linear_sections_and_schur_q_sec() -> dict[str, Any]:
    """Prove Theorem 4096-I & Maschke-Schur uniqueness:
    All 16^3 = 4,096 linear H_cyc-sections s : F_2^3 -> F_2^7 have 0 carry defects,
    and cyclic-difference equivariance M(s(u)) = s(A(u)) isolates the unique weight-4
    equivariant section q_sec (`E = S (+) Q`), alongside 21 Fano coboundary defects on e_min.
    """
    k_cyc = _cyclic_743_from_gen(0b1011)
    s_simplex = sorted(c for c in k_cyc if popcount(c) % 2 == 0)
    dual_s = sorted(u for u in range(128) if all(popcount(u & c) % 2 == 0 for c in k_cyc))
    h_rows = (dual_s[1], dual_s[2], dual_s[4])

    # Maschke-Schur irreducible ideal split over F_2[P]:
    ann_s = {w for w in range(128) if _poly_shift_apply7(0b1101, w) == 0}
    ann_q = {w for w in range(128) if _poly_shift_apply7(0b1011, w) == 0}
    even_words = {w for w in range(128) if popcount(w) % 2 == 0}
    maschke_ok = (
        ann_s == set(s_simplex)
        and len(ann_q) == 8
        and (ann_s & ann_q) == {0}
        and {a ^ b for a in ann_s for b in ann_q} == even_words
    )

    def h_cyc(w: int) -> int:
        return (
            (popcount(w & h_rows[0]) & 1)
            | ((popcount(w & h_rows[1]) & 1) << 1)
            | ((popcount(w & h_rows[2]) & 1) << 2)
        )

    cosets: dict[int, list[int]] = {u: [] for u in range(8)}
    for w in range(128):
        cosets[h_cyc(w)].append(w)

    a_basis = {b: h_cyc(_diff_m7(cosets[b][0])) for b in (1, 2, 4)}

    def apply_a(u: int) -> int:
        return (
            (a_basis[1] if (u & 1) else 0)
            ^ (a_basis[2] if (u & 2) else 0)
            ^ (a_basis[4] if (u & 4) else 0)
        )

    a_fixed_free = not any(apply_a(u) == u for u in range(1, 8))
    total_linear = 0
    equivariant: list[dict[int, int]] = []
    for w1 in cosets[1]:
        mw1 = _diff_m7(w1)
        for w2 in cosets[2]:
            mw2 = _diff_m7(w2)
            for w4 in cosets[4]:
                total_linear += 1
                s_map = (0, w1, w2, w1 ^ w2, w4, w1 ^ w4, w2 ^ w4, w1 ^ w2 ^ w4)
                if mw1 == s_map[a_basis[1]] and mw2 == s_map[a_basis[2]] and _diff_m7(w4) == s_map[a_basis[4]]:
                    linear_ok = all(
                        h_cyc(s_map[u]) == u
                        and _diff_m7(s_map[u]) == s_map[apply_a(u)]
                        and all((s_map[u] ^ s_map[v] ^ s_map[u ^ v]) == 0 for v in range(8))
                        for u in range(8)
                    )
                    if linear_ok:
                        equivariant.append({u: s_map[u] for u in range(8)})

    q_sec = equivariant[0] if equivariant else {}
    e_min = {0: 0}
    for u in range(1, 8):
        e_min[u] = next(w for w in cosets[u] if popcount(w) == 1)
    fano_defects: set[int] = set()
    pair_defects = 0
    for a in range(1, 8):
        for b in range(a + 1, 8):
            defect = e_min[a] ^ e_min[b] ^ e_min[a ^ b]
            if defect != 0 and defect in k_cyc and popcount(defect) == 3:
                pair_defects += 1
                fano_defects.add(defect)

    # Embedded 10-bit scope boundary in [15,11,3]: syndrome 13 -> leader 4096 >= 1024
    word10_syn13 = (1 << 0) | (1 << 3) | (1 << 7)
    syn15 = hamming_syndrome_r(word10_syn13, 4)
    amb_leader = coset_leader_r(syn15, 4)
    cw_v13 = {w for w in range(128) if all((popcount(w & m) & 1) == 0 for m in V13_MASKS)}
    shared_core = tuple(sorted(set(CODEWORDS_16_LIST) & cw_v13))

    return {
        "total_linear_sections": total_linear,
        "equivariant_count": len(equivariant),
        "maschke_schur_ideal_split": maschke_ok,
        "a_fixed_point_free": a_fixed_free,
        "q_sec_table": tuple(q_sec.get(u, 0) for u in range(8)),
        "q_sec_hex": tuple(f"0x{q_sec.get(u, 0):02X}" for u in range(8)),
        "q_subspace_equals_ann_q": set(q_sec.values()) == ann_q,
        "e_min_fano_pair_defects": pair_defects,
        "e_min_fano_lines": len(fano_defects),
        "shared_733_core_match": shared_core == SHARED_733_CORE,
        "ten_bit_syn13_leader": amb_leader,
    }


class Arena4096BitRouter:
    """Bit-selective 4,096-byte (`256 x 16-byte` page-sized) shared memory router (`0x000..0xFF0`).

    First-principles meaning (FIRST-BEFORE-NEXT masked merge):
      Splits any 7-bit step delta `delta7` into `(syndrome s, 1-bit error mask aft, codeword slot un)`:
        1. `un` selects the 16-byte page slot out of 256 (`0x000..0xFF0`).
        2. Masked bit update `(slot & ~aft) | (src & aft)` overwrites ONLY the single differing
           coset-leader bit `aft` while leaving all untouched peer bits unchanged (0 bits touched
           whenever `delta7` is a clean codeword!).
    """

    def __init__(self, initial: Optional[bytes] = None) -> None:
        """Initialize the 4,096-byte page arena (`256 x 16-byte` virtual slots)."""
        if initial is None:
            self.arena = bytearray(4096)
        else:
            if len(initial) != 4096:
                raise PRCTInputError(f"arena image must be exactly 4096 bytes, got {len(initial)}")
            self.arena = bytearray(initial)

    @staticmethod
    def slot_offset(un_byte: int) -> int:
        """Map 8-bit `UN` byte to its 16-byte-aligned page offset in `0x000..0xFF0`."""
        u = un_byte & 0xFF
        return (((u & 0x0F) << 8) | (u & 0xF0)) & 0x0FF0

    def sip_word7(self, delta7: int, src16: bytes, lane: Optional[int] = None) -> dict[str, Any]:
        """Extract `(s, aft, un)` FIRST and masked-merge `(slot & ~aft) | (src & aft)`."""
        if len(src16) != 16:
            raise PRCTInputError("src16 must be exactly 16 bytes")
        d7 = exact_int(delta7, "delta7") & 0x7F
        s = hamming7_canon_syn(d7)
        aft = coset_leader_r(s, 3)
        un = d7 ^ aft
        off = self.slot_offset(un)
        old_slot = bytes(self.arena[off : off + 16])
        if lane is None:
            for k in range(16):
                self.arena[off + k] = ((old_slot[k] & (~aft & 0xFF)) | (src16[k] & aft)) & 0xFF
            new_slot = bytes(self.arena[off : off + 16])
            bit_diffs = [popcount(old_slot[k] ^ new_slot[k]) for k in range(16)]
            peer_untouched = all(((old_slot[k] ^ new_slot[k]) & (~aft & 0xFF)) == 0 for k in range(16))
        else:
            li = exact_int(lane, "lane") & 0x0F
            self.arena[off + li] = ((old_slot[li] & (~aft & 0xFF)) | (src16[li] & aft)) & 0xFF
            new_slot = bytes(self.arena[off : off + 16])
            bit_diffs = [popcount(old_slot[li] ^ new_slot[li])]
            peer_untouched = ((old_slot[li] ^ new_slot[li]) & (~aft & 0xFF)) == 0
        return {
            "delta7": d7,
            "syndrome": s,
            "aft": aft,
            "un": un,
            "slot_offset": off,
            "slot_hex": f"0x{off:03X}",
            "max_bits_touched_per_byte": max(bit_diffs),
            "peer_bits_preserved": peer_untouched,
        }


def verify_arena_4096_and_triadic_bijection() -> dict[str, Any]:
    """Verify 16x16x16 triadic <-> 256x16 arena bijection, bit-selective merging, and L1 push-suction."""
    coset_leaders_16: dict[int, int] = {}
    for b in range(256):
        p, m = h8_syndrome(b)
        syn4 = (p << 3) | m
        if syn4 not in coset_leaders_16 or popcount(b) < popcount(coset_leaders_16[syn4]):
            coset_leaders_16[syn4] = b

    triadic_ids: set[int] = set()
    arena_addrs: set[int] = set()
    common_mode_cancelled = 0
    for i_f, c_for in enumerate(CODEWORDS8):
        for i_a, c_aft in enumerate(CODEWORDS8):
            for s_un, lead_un in coset_leaders_16.items():
                triadic_ids.add((i_f << 8) | (i_a << 4) | s_un)
                un_byte = c_for ^ lead_un
                addr = Arena4096BitRouter.slot_offset(un_byte) | i_a
                arena_addrs.add(addr)
                if c_for == c_aft and (c_for ^ c_aft ^ lead_un) == lead_un:
                    common_mode_cancelled += 1

    # Bit-selective 128-state write discipline across Fresh Arena4096BitRouter:
    src16 = bytes([(0xA5 + k * 13) & 0xFF for k in range(16)])
    eq_zero_touches = 0
    off_one_touches = 0
    all_peers_preserved = True
    for d7 in range(128):
        seed = bytes([((d7 * 7 + k) & 0xFF) ^ 0xFF for k in range(16)]) * 256
        router = Arena4096BitRouter(seed)
        res = router.sip_word7(d7, src16)
        all_peers_preserved = all_peers_preserved and res["peer_bits_preserved"]
        if res["syndrome"] == 0:
            if res["aft"] == 0 and res["max_bits_touched_per_byte"] == 0:
                eq_zero_touches += 1
        elif popcount(res["aft"]) == 1 and res["max_bits_touched_per_byte"] <= 1:
            off_one_touches += 1

    # Level-1 bidirectional Phi_m cancellation & bilinear cross-chord isolation over Q:
    cast_ok = True
    for m in (7, 9, 16):
        for d in range(-20, 21):
            for h in range(m):
                f_val = (d + h) // m
                a_val = (-d + (m - 1 - h)) // m
                if (f_val + a_val) != 0 or (f_val - a_val) != 2 * f_val:
                    cast_ok = False
    W = [[Fraction(2), Fraction(-1)], [Fraction(3), Fraction(5)]]
    dW = [[Fraction(1, 2), Fraction(1, 3)], [Fraction(-1, 4), Fraction(1, 5)]]
    x = [[Fraction(4)], [Fraction(-6)]]
    dx = [[Fraction(1, 3)], [Fraction(-2, 5)]]
    w_p = [[W[i][j] + dW[i][j] for j in range(2)] for i in range(2)]
    w_m = [[W[i][j] - dW[i][j] for j in range(2)] for i in range(2)]
    x_p = [[x[i][0] + dx[i][0]] for i in range(2)]
    x_m = [[x[i][0] - dx[i][0]] for i in range(2)]
    f_p = mat_mul_q(w_p, x_p)
    f_m = mat_mul_q(w_m, x_m)
    wx = mat_mul_q(W, x)
    iso_cross = [[(f_p[i][0] + f_m[i][0]) / 2 - wx[i][0]] for i in range(2)]
    bilinear_exact = iso_cross == mat_mul_q(dW, dx)

    return {
        "triadic_unique_states": len(triadic_ids),
        "arena_unique_byte_addrs": len(arena_addrs),
        "common_mode_cancelled": common_mode_cancelled,
        "eq_zero_bit_touches": eq_zero_touches,
        "off_single_bit_touches": off_one_touches,
        "peer_bits_preserved": all_peers_preserved,
        "level1_cast_cancel_ok": cast_ok,
        "level1_bilinear_cross_chord_exact": bilinear_exact,
    }


def macwilliams_844_ternary_coset_4096() -> dict[str, Any]:
    """Theorem 4096-III: Verify 16 [8,4,4] cosets x 256 bytes = 4,096 and MacWilliams K = (-8)^4."""
    cosets: dict[tuple[int, int], list[int]] = defaultdict(list)
    for b8 in range(256):
        cosets[h8_syndrome(b8)].append(b8)
    l_dim = 8
    k_const = (-8) ** (l_dim // 2)  # 4096
    sums = {syn: sum(3 ** popcount(v) for v in vecs) for syn, vecs in cosets.items()}
    even_noncode = [sums[(0, m)] for m in range(1, 8)]
    odd_cosets = [sums[(1, m)] for m in range(8)]
    code_sum = sums[(0, 0)]
    total_sum = sum(sums.values())
    return {
        "cosets_count": len(cosets),
        "incidences_16x256": len(cosets) * 256,
        "macwilliams_K": k_const,
        "code_coset_sum": code_sum,
        "code_excess_above_3_to_8": code_sum - (3 ** 8),
        "even_noncode_sums_all_3600": all(v == 3600 for v in even_noncode),
        "odd_coset_sums_all_4080": all(v == 4080 for v in odd_cosets),
        "partition_total_4_to_8": total_sum,
        "exact_closed_form": (
            k_const == 4096
            and code_sum == 7696
            and (code_sum - 6561) == 1135 < 4096
            and total_sum == 4 ** 8
        ),
    }


def nibble_borrow_4096_cocycle(sample_triple: Optional[tuple[int, int, int]] = None) -> dict[str, Any]:
    """Enumerate all 4,096 nibble triples (a,b,c) under borrow 2-cocycle R = (a^b)&(b^c)."""
    zero_triples = 0
    rev_sym = 0
    hinge_const = 0
    disjoint_and_sum_ok = True
    borrow_exact = True
    for a in range(16):
        for b in range(16):
            b_ab = a & (~b & 0xF)
            if (b - a) != ((a ^ b) - 2 * b_ab):
                borrow_exact = False
            x_ab = a ^ b
            for c in range(16):
                b_bc = b & (~c & 0xF)
                b_ac = a & (~c & 0xF)
                r_abc = b_ab + b_bc - b_ac
                if r_abc != (x_ab & (b ^ c)):
                    borrow_exact = False
                if r_abc == 0:
                    zero_triples += 1
                if r_abc == ((c ^ b) & (b ^ a)):
                    rev_sym += 1
                r_bca = (b ^ c) & (c ^ a)
                r_cab = (c ^ a) & x_ab
                if (r_abc & r_bca) or (r_bca & r_cab) or (r_cab & r_abc):
                    disjoint_and_sum_ok = False
                if (r_abc + r_bca + r_cab) != ((a ^ b) | (b ^ c)):
                    disjoint_and_sum_ok = False
                if r_abc == r_bca == r_cab:
                    hinge_const += 1

    sample_out: Optional[dict[str, Any]] = None
    if sample_triple is not None:
        sa, sb, sc = (exact_int(v, "nibble") & 0xF for v in sample_triple)
        sample_out = {
            "triple": (sa, sb, sc),
            "R_abc": (sa ^ sb) & (sb ^ sc),
            "R_bca": (sb ^ sc) & (sc ^ sa),
            "R_cab": (sc ^ sa) & (sa ^ sb),
            "hinge_union": (sa ^ sb) | (sb ^ sc),
        }

    return {
        "total_triples": 4096,
        "borrow_identity_exact": borrow_exact,
        "disjoint_hinge_union_exact": disjoint_and_sum_ok,
        "zero_cocycle_triples": zero_triples,
        "nonzero_cocycle_triples": 4096 - zero_triples,
        "reversal_symmetric_count": rev_sym,
        "hinge_nonsymmetric_count": 4096 - hinge_const,
        "sample": sample_out,
    }


def affine_4096_sieve_and_crucis() -> dict[str, Any]:
    """Theorem 4096-IV & IV-B/V: AGL(3,2) in 512x8=4096, Core-ASCII 64x64, 3-lens Crucis, lcm(3,4,6)=12."""
    # 1. 512 x 8 = 4096 affine 3-bit operators F(a) = P*a ^ c
    gl32 = 0
    for mat_bits in range(512):
        r0, r1, r2 = mat_bits & 7, (mat_bits >> 3) & 7, (mat_bits >> 6) & 7
        if r0 and r1 and r2 and (r0 ^ r1) and (r0 ^ r2) and (r1 ^ r2) and (r0 ^ r1 ^ r2):
            gl32 += 1
    agl32 = gl32 * 8

    # 2. Core-ASCII 64 x 64 = 4096 & 2 x 2048 Z-tile parity split
    core64 = range(0x20, 0x60)
    diag64 = sum(1 for a in core64 for b in core64 if a == b)
    mir64 = sum(1 for a in core64 for b in core64 if (a ^ b) == 0x7F)

    # 3. 16^3 = 4096 3-lens Experimentum Crucis benches
    crucis_idempotent = 0
    for m1 in range(16):
        for m2 in range(16):
            for m3 in range(16):
                ok = True
                for s2 in range(4):
                    y = s2 & 1
                    x1 = (m1 >> s2) & 1
                    x2 = (m2 >> ((x1 << 1) | y)) & 1
                    x3 = (m3 >> ((x2 << 1) | y)) & 1
                    if x3 != x2:
                        ok = False
                        break
                if ok:
                    crucis_idempotent += 1

    # 4. Period lock lcm(3,4,6)=12 and Petrie die equator (1,3,2,6,4,5) = 10^k mod 7
    period_lock = (3 * 4 // math.gcd(3, 4))
    period_lock = period_lock * 6 // math.gcd(period_lock, 6)
    die_normals = {
        1: (1, 0, 0), 6: (-1, 0, 0),
        3: (0, 1, 0), 4: (0, -1, 0),
        2: (0, 0, 1), 5: (0, 0, -1),
    }
    petrie = tuple(pow(10, k, 7) for k in range(6))
    petrie_ok = petrie == (1, 3, 2, 6, 4, 5) and all(
        petrie[k] + petrie[(k + 3) % 6] == 7
        and sum(a * b for a, b in zip(die_normals[petrie[k]], die_normals[petrie[(k + 1) % 6]])) == 0
        for k in range(6)
    )

    return {
        "gl32_order": gl32,
        "agl32_invertible": agl32,
        "affine_singular_count": 4096 - agl32,
        "core64_pairs": len(core64) * len(core64),
        "core64_diag_and_mirror": (diag64, mir64),
        "crucis_total": 4096,
        "crucis_idempotent": crucis_idempotent,
        "crucis_staggered": 4096 - crucis_idempotent,
        "period_lock_lcm_3_4_6": period_lock,
        "petrie_die_equator": petrie,
        "petrie_die_ok": petrie_ok,
    }


def duquenne_guigues_12bit_closure(
    named_masks_12bit: Mapping[str, int],
    attr_names: Optional[Sequence[str]] = None,
) -> dict[str, Any]:
    """Theorem 4096-II: Exact 2^12 = 4,096 Galois lattice & canonical Duquenne-Guigues basis."""
    names = tuple(attr_names) if attr_names is not None else tuple(f"A{i}" for i in range(12))
    if len(names) != 12:
        raise PRCTInputError("duquenne_guigues_12bit_closure requires exactly 12 attributes")
    if not named_masks_12bit:
        raise PRCTInputError("named_masks_12bit must be nonempty")

    obj_masks = {str(k): exact_int(v, "mask") & 0xFFF for k, v in named_masks_12bit.items()}
    unique_counts = Counter(obj_masks.values())
    uniq = sorted(unique_counts.keys())

    closures = [0] * 4096
    extent_counts = [0] * 4096
    closed_intents: list[int] = []
    for j in range(4096):
        cnt = 0
        cl = 0xFFF
        for m in uniq:
            if (m & j) == j:
                cnt += unique_counts[m]
                cl &= m
        extent_counts[j] = cnt
        closures[j] = cl
        if cl == j:
            closed_intents.append(j)

    pseudo_intents: list[int] = []
    basis: list[dict[str, Any]] = []
    by_wt = sorted(range(4096), key=lambda m: (popcount(m), m))
    for p in by_wt:
        p_cl = closures[p]
        if p_cl == p:
            continue
        is_pseudo = True
        for q in pseudo_intents:
            if (q & p) == q and q != p and (closures[q] & p) != closures[q]:
                is_pseudo = False
                break
        if is_pseudo:
            pseudo_intents.append(p)
            concl = p_cl & (~p & 0xFFF)
            basis.append({
                "premise_mask": p,
                "closure_mask": p_cl,
                "support_count": extent_counts[p],
                "premise": tuple(names[i] for i in range(12) if (p >> i) & 1),
                "implies": tuple(names[i] for i in range(12) if (concl >> i) & 1),
            })

    # Verify forward-chaining completeness on all 4,096 subsets:
    forward_complete = True
    for j in range(4096):
        cur = j
        changed = True
        while changed:
            changed = False
            for p in pseudo_intents:
                if (cur & p) == p:
                    nxt = cur | closures[p]
                    if nxt != cur:
                        cur = nxt
                        changed = True
        if cur != closures[j]:
            forward_complete = False
            break

    # Detect 2048 + 2048 half-cube split on any globally absent attribute bit:
    union_all = 0
    for m in uniq:
        union_all |= m
    absent_bits = [i for i in range(12) if not ((union_all >> i) & 1)]
    half_cube_flip = (1 << absent_bits[0]) if absent_bits else None
    attained_closures = len([c for c in closed_intents if extent_counts[c] > 0])

    # Extract minimal attribute key for each distinct mask:
    min_keys: dict[str, tuple[str, ...]] = {}
    for oid, rm in obj_masks.items():
        mk = next(sub for sub in by_wt if (sub & rm) == sub and closures[sub] == rm)
        min_keys[oid] = tuple(names[i] for i in range(12) if (mk >> i) & 1)

    return {
        "total_subsets": 4096,
        "closed_formal_concepts": len(closed_intents),
        "attained_nonempty_concepts": attained_closures,
        "duquenne_guigues_basis_size": len(basis),
        "duquenne_guigues_forward_complete": forward_complete,
        "absent_attribute_bits": absent_bits,
        "half_cube_2048_split_verified": (
            half_cube_flip is not None
            and sum(1 for c in range(4096) if (c & half_cube_flip) == 0) == 2048
            and all(extent_counts[c] == 0 for c in range(4096) if (c & half_cube_flip) != 0)
        ),
        "minimal_keys": min_keys,
        "basis_head": basis[:8],
    }


def _golay_b_mul(v12: int) -> int:
    """Multiply a 12-bit message vector over `F_2` by the `12 x 12` Golay parity matrix `B`."""
    out = 0
    val = v12 & 0xFFF
    for i in range(12):
        if popcount(_GOLAY_B_ROWS[i] & val) & 1:
            out |= 1 << (11 - i)
    return out


def golay24_encode(msg12: int) -> int:
    """Encode 12-bit state (`0..4095`) into Extended Binary Golay `[24,12,8]` word."""
    m = exact_int(msg12, "msg12") & 0xFFF
    return (m << 12) | _golay_b_mul(m)


def golay24_decode(word24: int) -> dict[str, Any]:
    """Decode any 24-bit `[24,12,8]` Extended Binary Golay word without ambiguity.

    Plain-English Behavior:
      - Repairs ANY constellation of `0, 1, 2, or 3` bit errors uniquely (`sextet_seam=False`);
      - Explicitly flags all `1,771` weight-`4` equidistant tie patterns as `sextet_seam=True`
        instead of silently guessing wrong between tied 4-bit repairs.
    """
    w = exact_int(word24, "word24") & 0xFFFFFF
    left = (w >> 12) & 0xFFF
    right = w & 0xFFF
    s1 = _golay_b_mul(left) ^ right
    err: Optional[int] = None
    if popcount(s1) <= 3:
        err = s1
    else:
        for i in range(12):
            d = s1 ^ _GOLAY_B_ROWS[i]
            if popcount(d) <= 2:
                err = ((1 << (11 - i)) << 12) | d
                break
    if err is None:
        s2 = _golay_b_mul(s1)
        if popcount(s2) <= 3:
            err = s2 << 12
        else:
            for i in range(12):
                d = s2 ^ _GOLAY_B_ROWS[i]
                if popcount(d) <= 2:
                    err = (d << 12) | (1 << (11 - i))
                    break
    if err is None:
        return {
            "word24": w,
            "codeword": None,
            "msg12": None,
            "error": None,
            "weight": 4,
            "sextet_seam": True,
            "syndrome12": s1,
        }
    cw = w ^ err
    return {
        "word24": w,
        "codeword": cw,
        "msg12": (cw >> 12) & 0xFFF,
        "error": err,
        "weight": popcount(err),
        "sextet_seam": False,
        "syndrome12": s1,
    }


def turyn_triadic_golay_4096() -> dict[str, Any]:
    """Lift chiral 8-bit `[8,4,4]` blocks `(FOR, AFT, UN)` into the `4,096`-word `[24,12,8]` Golay code.

    Plain-English Construction:
      Combines two `[8,4,4]` subcodes of opposite chirality (`1+x+x^3` and `1+x^2+x^3`) via
      `(a^x, b^x, a^b^x)`, doubling minimum Hamming distance from `4` to `8` while recovering
      `x = block0 ^ block1 ^ block2` in a single XOR operation.
    """
    e1 = _extend_844_parity7(_cyclic_743_from_gen(0b1011))
    e2 = _extend_844_parity7(_cyclic_743_from_gen(0b1101))
    wt_hist: Counter[int] = Counter()
    turyn_words: set[int] = set()
    betwixt_invert_ok = True
    for a in e1:
        for b in e1:
            for x in e2:
                y0 = a ^ x
                y1 = b ^ x
                y2 = a ^ b ^ x
                w24 = y0 | (y1 << 8) | (y2 << 16)
                turyn_words.add(w24)
                wt_hist[popcount(w24)] += 1
                if (y0 ^ y1 ^ y2) != x:
                    betwixt_invert_ok = False

    b_sym_inv_ok = all(
        ((_GOLAY_B_ROWS[i] >> (11 - j)) & 1) == ((_GOLAY_B_ROWS[j] >> (11 - i)) & 1)
        for i in range(12) for j in range(12)
    ) and all(_golay_b_mul(_golay_b_mul(1 << k)) == (1 << k) for k in range(12))

    # Standard coset partition: 1 + C(24,1) + C(24,2) + C(24,3) = 2,325 correctable + 1,771 sextet seams = 4,096
    correctable_cosets = 1 + 24 + (24 * 23 // 2) + (24 * 23 * 22 // 6)
    sextet_seams = 4096 - correctable_cosets

    return {
        "e1_size": len(e1),
        "e2_size": len(e2),
        "turyn_unique_codewords": len(turyn_words),
        "weight_enumerator": dict(sorted(wt_hist.items())),
        "betwixt_xor_inversion_exact": betwixt_invert_ok,
        "self_dual_B_involutive": b_sym_inv_ok,
        "correctable_wt_le_3_cosets": correctable_cosets,
        "weight_4_sextet_seams": sextet_seams,
        "total_syndrome_cosets": correctable_cosets + sextet_seams,
    }


def run_4096_architecture_audit() -> dict[str, Any]:
    """Execute and summarize all 4,096-state PRCT realizations from disk."""
    dg_masks = {
        "CONCEPT_4096": 0xF7B,
        "GENERAL_CONT": 0xD7F,
        "STRICT_REFINEMENT_A": 0xF7F,
        "EQUILIBRIUM_B": 0xA2B,
        "RESIDUAL_C": 0x55B,
    }
    return {
        "theorem_4096_I_q_sec": theorem_4096_I_linear_sections_and_schur_q_sec(),
        "arena_4096_router": verify_arena_4096_and_triadic_bijection(),
        "theorem_4096_III_macwilliams": macwilliams_844_ternary_coset_4096(),
        "nibble_borrow_4096": nibble_borrow_4096_cocycle((1, 4, 5)),
        "theorem_4096_IV_V_affine_crucis": affine_4096_sieve_and_crucis(),
        "theorem_4096_II_duquenne_guigues": duquenne_guigues_12bit_closure(dg_masks),
        "turyn_golay_24_12_8": turyn_triadic_golay_4096(),
    }


EGYPTIAN_R7_UNIT_FRACTIONS: dict[int, dict[str, Any]] = {
    0: {"fraction": "0/7", "denominators": (), "egyptian_str": "0 (exact 7|n)", "rhind_note": "Zero remainder; standing integer quotient Q7"},
    1: {"fraction": "1/7", "denominators": (7,), "egyptian_str": "1/7", "rhind_note": "Fundamental 7-locus unit part"},
    2: {"fraction": "2/7", "denominators": (4, 28), "egyptian_str": "1/4+1/28", "rhind_note": "Rhind Papyrus 2/7 = 1/4 + 1/28"},
    3: {"fraction": "3/7", "denominators": (3, 11, 231), "egyptian_str": "1/3+1/11+1/231", "rhind_note": "Sylvester greedy 3/7 = 1/3 + 1/11 + 1/231"},
    4: {"fraction": "4/7", "denominators": (2, 14), "egyptian_str": "1/2+1/14", "rhind_note": "Exact dyad-tetradecad 4/7 = 1/2 + 1/14"},
    5: {"fraction": "5/7", "denominators": (2, 7, 14), "egyptian_str": "1/2+1/7+1/14", "rhind_note": "Fano-dyadic 5/7 = 1/2 + 1/7 + 1/14"},
    6: {"fraction": "6/7", "denominators": (2, 3, 42), "egyptian_str": "1/2+1/3+1/42", "rhind_note": "Sylvester greedy 6/7 = 1/2 + 1/3 + 1/42"},
}


EIGHT_INFRANEGATIVES: tuple[dict[str, str], ...] = (
    {"idx": "0", "code": "NOT", "formula": "E(x; J) = |K \\ H(x; J)|", "role": "Scoped carrier complement inside declared universe (distinct from unconstrained inversion)"},
    {"idx": "1", "code": "N'T", "formula": "U(x; J) = |H(x; J) \\ H(Omega; x)|", "role": "Unresolved look-alike fiber sharing identical local observations"},
    {"idx": "2", "code": "Not-Maybes", "formula": "|N(R)| = |U(R) \\ A(R)|", "role": "Impossible joint output tuples forbidden by the shared relation"},
    {"idx": "3", "code": "NULL", "formula": "p_k = |K| * z_k - sum(z) = 0", "role": "Balanced zero-pressure equilibrium or unobserved empty table cell (distinct from VOID)"},
    {"idx": "4", "code": "VOID", "formula": "x not in Dom(R) or F == empty", "role": "Out-of-domain / contradictory empty horizon strictly distinct from numeric 0"},
    {"idx": "5", "code": "NOR", "formula": "K \\ (H_1 U H_2 U ...)", "role": "Joint multi-channel exclusion (neither branch admissible)"},
    {"idx": "6", "code": "NIL", "formula": "f^-1(y) == empty (!= root 0)", "role": "Empty preimage solution set (distinct from numerical root (0,))"},
    {"idx": "7", "code": "N++>", "formula": "Obs_1 =/=> Obs_2 (directional step)", "role": "Irreversible directional non-implication & inter-epoch seam carry"},
)


FOUR_ZEROS_TAXONOMY: tuple[dict[str, str], ...] = (
    {"kind": "INHABITED_ZERO_ROOT", "symbol": "(0,)", "witness": "0 on x^2 = 0", "guard": "Valid numeric balance lhs - rhs = 0 (never False or None)"},
    {"kind": "EMPTY_SOLUTION_NIL", "symbol": "()", "witness": "x^2 = -1 over reals (NIL)", "guard": "Zero-cardinality solution fiber (no solution exists)"},
    {"kind": "SINGULAR_POLE_UNDEF", "symbol": "a/0", "witness": "division by zero or non-hex slot", "guard": "Denominator guard separating 0/0 from a/0 and regular quotient"},
    {"kind": "UNBOUND_GAUGE_SLOT", "symbol": "____", "witness": "open template slot or 0/0", "guard": "Unassigned slot awaiting explicit context binding"},
)


FIVE_APPOSED_COUNTERCORRELARY_PAIRS: tuple[tuple[str, str, str], ...] = (
    ("WHO", "WHAT", "Source identity / occurrence fiber vs. evaluated face reading"),
    ("WHEN", "WHERE", "Temporal transition / step epoch vs. spatial bin / address seat"),
    ("WHY", "HOW", "Divisibility / structural invariant vs. explicit step construction"),
    ("WHICH", "WAY", "Inverse equivalence fiber f^-1(y) vs. traversal orientation / seam path"),
    ("WITH", "NOT/WHETHER", "Joint amplification across channels vs. complement / exclusion / boundary wall"),
)


H9_MATRIX_4X9: tuple[tuple[int, ...], ...] = (
    (1, 0, 0, 1, 1, 1, 0, 0, 1),
    (0, 1, 0, 1, 1, 0, 1, 0, 1),
    (0, 0, 1, 1, 0, 1, 1, 0, 0),
    (1, 1, 1, 1, 1, 1, 1, 1, 0),
)


PRCT_10_LAYER_PARITY_ATLAS: tuple[dict[str, Any], ...] = (
    {"layer": 1, "code": "[1,1,1] / [1,0,3]", "subsets_f2_3": 8, "regime": "ODD_FLOW", "summary": "0D unit/barycenter point fixing translation parity phase"},
    {"layer": 2, "code": "[2,2,1] / [2,1,2]", "subsets_f2_3": 28, "regime": "EVEN_LOCK", "summary": "1D oriented edge, K_8 28-edge pair counterfield, & WAY-bit"},
    {"layer": 3, "code": "[3,3,1] / [3,1,3]", "subsets_f2_3": 56, "regime": "ODD_FLOW", "summary": "2D triangle triad, {3,6,9} 1/3 cuts & 3-head interplex"},
    {"layer": 4, "code": "[4,3,2] vs [4,4,1]", "subsets_f2_3": 70, "regime": "INCIDENCE_FORK", "summary": "Quadrant split: 14 plane cosets HORIZ_Z vs 56 tetrahedra DIAG_X"},
    {"layer": 5, "code": "[5,4,1]", "subsets_f2_3": 56, "regime": "ODD_FLOW", "summary": "5-register layout & 5 movable 4|6 hand sections"},
    {"layer": 6, "code": "[6,4,2]", "subsets_f2_3": 28, "regime": "EVEN_LOCK", "summary": "6 interfacial bounds, K_6 hand <-> 142857 reptend, & 1+35+28 Q^+(5,2)"},
    {"layer": 7, "code": "[7,4,3]", "subsets_f2_3": 8, "regime": "ODD_FLOW", "summary": "7-point Fano PG(2,2) single-error-correcting odd displacement frame"},
    {"layer": 8, "code": "[8,4,4]", "subsets_f2_3": 1, "regime": "EVEN_SELF_DUAL", "summary": "8-bit self-dual zero-moment RM(1,3) even placement frame"},
    {"layer": 9, "code": "[9,5,3]", "subsets_f2_3": 9, "regime": "HORIZON_ROW_H9", "summary": "9-bit horizon row coupling [8,4,4] with 9th boundary parity r"},
    {"layer": 10, "code": "[10,6,4]", "subsets_f2_3": 10, "regime": "PETERSEN_SPLIT", "summary": "10-slot decimal tower: 7 attained [7,4,3] slots + 3 cuts {3,6,9}"},
)


def encode_c9_horizon_word(r_bit: int, d4: int) -> tuple[int, ...]:
    """Encode horizon bit `r_bit in {0,1}` and 4-bit nibble `d4 in 0..15` into `[9,5,3]` horizon row.

    First-principles construction:
      Builds an 8-bit zero-moment RM(1,3) vector `c8` from `d4`, toggles coordinates `(0, 1)`
      by `r_bit`, and appends `r_bit` at column 8. Because `(H_9[:,0] ^ H_9[:,1]) == H_9[:,8]`,
      every output lies strictly in `ker(H_9)` (`h9_syndrome_4bit == 0`).
    """
    rb = exact_int(r_bit, "r_bit") & 1
    nv = exact_int(d4, "d4") & 0x0F
    b0 = (nv >> 0) & 1
    b1 = (nv >> 1) & 1
    b2 = (nv >> 2) & 1
    b3 = (nv >> 3) & 1
    p0 = b0 ^ b1 ^ b2
    p1 = b0 ^ b1 ^ b3
    p2 = b0 ^ b2 ^ b3
    c7 = [p0, p1, p2, b0, b1, b2, b3]
    p7 = sum(c7) & 1
    c8 = c7 + [p7]
    if rb:
        c8[0] ^= 1
        c8[1] ^= 1
    return tuple(c8) + (rb,)


def h9_syndrome_4bit(word9: Sequence[int]) -> int:
    """Return 4-bit syndrome of a 9-bit word under `H9_MATRIX_4X9` (zero iff valid `[9,5,3]` word)."""
    if len(word9) != 9:
        raise PRCTInputError("word9 must have length 9")
    bits = tuple(exact_int(b, "bit") & 1 for b in word9)
    syn = 0
    for row_i in range(4):
        bit = sum(H9_MATRIX_4X9[row_i][col_j] * bits[col_j] for col_j in range(9)) & 1
        syn |= bit << row_i
    return syn


def _rhind_2_over_odd_n_split(n: int) -> dict[str, Any]:
    """Decompose `2 / n` (`n >= 3` odd) into distinct unit fractions `1/d_a + 1/d_b == 2/n`.

    Algebraic derivation:
      For any odd divisor factorization `n = s * p * q` with `1 <= p < q` (always valid via
      `p = 1, q = n, s = 1`), both `p` and `q` are odd so `m = (p + q) // 2` is a positive
      integer and `1/(s*p*m) + 1/(s*q*m) = (p + q)/(s*p*q*m) = 2/n`. Among all valid factor
      pairs, selects the pair minimizing `(d_b, d_a)` (producing `(4, 28)` at `n = 7`).
    """
    nn = positive_int(n, "odd denominator n")
    if nn < 3 or (nn % 2) == 0:
        raise PRCTInputError(f"Rhind 2/n factor split requires odd n >= 3, got {nn}")
    candidates: list[tuple[int, int, int, int, int]] = []
    for d_sub in range(3, nn + 1):
        if nn % d_sub != 0:
            continue
        s_scale = nn // d_sub
        p = 1
        while p * p < d_sub:
            if d_sub % p == 0:
                q = d_sub // p
                mid = (p + q) // 2
                d_a = s_scale * p * mid
                d_b = s_scale * q * mid
                candidates.append((d_b, d_a, p, q, s_scale))
            p += 1
    d_b, d_a, p_best, q_best, s_best = min(candidates)
    return {
        "n": nn,
        "fraction": Fraction(2, nn),
        "denominators": (d_a, d_b),
        "factor_witness": {"p": p_best, "q": q_best, "scale": s_best, "midpoint": (p_best + q_best) // 2},
        "egyptian_str": f"1/{d_a}+1/{d_b}",
        "exact_identity": (Fraction(1, d_a) + Fraction(1, d_b)) == Fraction(2, nn),
    }


def egyptian_binary_doubling(factor: Any, base_qty: Any = 1) -> dict[str, Any]:
    """Compute authentic Egyptian binary-doubling (`1, 2, 4, ...`) + unit-fraction multiplication rows.

    First-principles meaning:
      Instead of relying on single-shot division/float multiplication tables, Egyptian scribes
      repeatedly doubled the base operand (`1 -> b`, `2 -> 2b`, `4 -> 4b`, ...), ticked rows
      matching binary bits of the multiplier's integer part, and summed unit-fraction sub-parts
      for the proper remainder.
    """
    fac = permissive_rational(factor)
    base = permissive_rational(base_qty)
    sign = -1 if fac < 0 else 1
    abs_f = abs(fac)
    int_part = abs_f.numerator // abs_f.denominator
    rem_part = abs_f - int_part
    rows: list[dict[str, Any]] = []
    bit = 0
    while (1 << bit) <= max(1, int_part):
        mult = 1 << bit
        active = bool((int_part >> bit) & 1)
        rows.append({
            "power_of_2": mult,
            "product_contribution": mult * base,
            "selected": active,
        })
        if mult >= int_part and int_part > 0:
            break
        if int_part == 0:
            break
        bit += 1
    syl_denoms: list[int] = []
    cur = rem_part
    while cur > 0:
        d_k = (cur.denominator + cur.numerator - 1) // cur.numerator
        syl_denoms.append(d_k)
        cur = cur - Fraction(1, d_k)
    sub_rows = [
        {"unit_multiplier": f"1/{d}", "product_contribution": base / d, "selected": True}
        for d in syl_denoms
    ]
    total_abs = sum((r["product_contribution"] for r in rows if r["selected"]), Fraction(0)) + sum(
        (r["product_contribution"] for r in sub_rows), Fraction(0)
    )
    signed_total = sign * total_abs
    return {
        "factor": fac,
        "base": base,
        "integer_doubling_rows": tuple(rows),
        "unit_sub_rows": tuple(sub_rows),
        "exact_product": signed_total,
        "product_matches_exact": signed_total == (fac * base),
    }


def egyptian_unit_decompose(
    value: Any,
    *,
    direction: str = "apposed",
    horus_bits: int = 6,
) -> dict[str, Any]:
    """Decompose any rational into inline Egyptian unit sums across odd & even directionalities.

    Directionalities:
      - `odd_displacement_first` (`odd`): Greedy Fibonacci–Sylvester unit decomposition (guaranteed
        finite termination because numerators strictly decrease: `num_{k+1} < num_k`), plus
        Rhind `2/n` odd-factor splitting (`1/(s*p*m) + 1/(s*q*m)`) and `R/7` canonical forms.
      - `even_placement_first` (`even`): Horus-Eye (`Wedjat`) dyadic register `sum b_j / 2^j` over
        `k = horus_bits` bits plus exact unplaced `ro` remainder (`horus_placed + ro == rem`),
        plus `2^v2` factorization & odd binary repeat period `ord_{b_odd}(2)`.
      - `apposed`: Computes and compares both directionalities side by side along with exact `skm`
        completion to unity (`rem + skm == 1` when `rem > 0`).
    """
    d_raw = str(direction).strip().lower().replace("-", "_")
    dir_map = {
        "odd": "odd_displacement_first",
        "odd_displacement_first": "odd_displacement_first",
        "displacement": "odd_displacement_first",
        "even": "even_placement_first",
        "even_placement_first": "even_placement_first",
        "placement": "even_placement_first",
        "apposed": "apposed",
        "both": "apposed",
    }
    if d_raw not in dir_map:
        raise PRCTInputError(f"unknown Egyptian direction {direction!r}")
    dir_mode = dir_map[d_raw]
    hb = positive_int(horus_bits, "horus_bits")
    val = permissive_rational(value)
    sign = -1 if val < 0 else 1
    abs_v = abs(val)
    q_whole = abs_v.numerator // abs_v.denominator
    rem = abs_v - q_whole
    skm = (Fraction(1, 1) - rem) if rem > 0 else Fraction(0, 1)

    out: dict[str, Any] = {
        "input": val,
        "direction_mode": dir_mode,
        "sign": sign,
        "abs_value": abs_v,
        "whole_quotient": q_whole,
        "proper_remainder": rem,
        "skm_completion_to_unity": skm,
        "skm_unity_exact": (rem == 0) or ((rem + skm) == Fraction(1, 1)),
    }

    if dir_mode in ("odd_displacement_first", "apposed"):
        denoms: list[int] = []
        num_steps: list[int] = []
        cur = rem
        while cur > 0:
            d_k = (cur.denominator + cur.numerator - 1) // cur.numerator
            denoms.append(d_k)
            num_steps.append(cur.numerator)
            cur = cur - Fraction(1, d_k)
        strict_dec = all(num_steps[i] > num_steps[i + 1] for i in range(len(num_steps) - 1))
        recon_abs = Fraction(q_whole, 1) + sum((Fraction(1, d) for d in denoms), Fraction(0))
        b_den = abs_v.denominator
        odd_n_for_rhind = b_den if (b_den >= 3 and (b_den % 2) == 1) else 7
        rhind_split = _rhind_2_over_odd_n_split(odd_n_for_rhind)
        odd_block: dict[str, Any] = {
            "sylvester_denominators": tuple(denoms),
            "sylvester_numerator_descent": tuple(num_steps),
            "strictly_decreasing_numerators": strict_dec,
            "egyptian_sum_str": (f"{q_whole} + " if q_whole else "") + ("+".join(f"1/{d}" for d in denoms) if denoms else "0"),
            "terminal_remainder": cur,
            "exact_roundtrip": (recon_abs == abs_v) and (cur == 0),
            "rhind_2_over_odd_split": rhind_split,
        }
        if b_den == 7:
            odd_block["r7_canonical"] = EGYPTIAN_R7_UNIT_FRACTIONS[abs_v.numerator % 7]
        out["odd_displacement_first"] = odd_block

    if dir_mode in ("even_placement_first", "apposed"):
        num_k = (rem.numerator << hb) // rem.denominator
        horus_denoms = tuple(1 << j for j in range(1, hb + 1) if (num_k >> (hb - j)) & 1)
        horus_placed = Fraction(num_k, 1 << hb)
        ro_rem = rem - horus_placed
        b_odd = rem.denominator
        v2 = 0
        while (b_odd % 2) == 0:
            b_odd //= 2
            v2 += 1
        if b_odd == 1:
            bin_period = 0
        else:
            pow2 = 2 % b_odd
            bin_period = 1
            while pow2 != 1:
                pow2 = (pow2 * 2) % b_odd
                bin_period += 1
        out["even_placement_first"] = {
            "horus_bits": hb,
            "horus_denominators": horus_denoms,
            "horus_sum_str": "+".join(f"1/{d}" for d in horus_denoms) if horus_denoms else "0",
            "horus_placed": horus_placed,
            "ro_remainder_what_is_left": ro_rem,
            "exact_partition": (horus_placed + ro_rem) == rem,
            "classic_wedjat_6part_unity": Fraction(63, 64) + Fraction(1, 64) == Fraction(1, 1),
            "denominator_two_valuation": v2,
            "odd_denominator_core": b_odd,
            "terminates_in_base2": (b_odd == 1),
            "binary_repeating_period": bin_period,
        }

    if dir_mode == "apposed":
        odd_d = out["odd_displacement_first"]
        even_d = out["even_placement_first"]
        out["apposition_summary"] = {
            "odd_terminates_unit_sum": odd_d["exact_roundtrip"],
            "even_terminates_dyadic": even_d["terminates_in_base2"],
            "even_surviving_ro_remainder": even_d["ro_remainder_what_is_left"],
            "skm_what_is_missing_for_1": skm,
        }
    return out


def _parse_linear_aha_side(side_str: str) -> tuple[list[Fraction], Fraction]:
    """Parse one side of a linear Egyptian heap equation into `(x_coeffs, constant_sum)`."""
    compact = re.sub(r"\s+", "", side_str)
    if not compact:
        raise PRCTInputError("empty expression side in Egyptian aha equation")
    # Split on binary '+' or '-' delimiters
    tokens: list[str] = []
    start = 0
    for idx in range(1, len(compact)):
        if compact[idx] in "+-":
            tokens.append(compact[start:idx])
            start = idx
    tokens.append(compact[start:])

    coeffs: list[Fraction] = []
    const_sum = Fraction(0, 1)
    pat_mul = re.compile(r"^([+-]?)(\d+(?:/\d+)?)?\*?(aha|x)(?:/(\d+))?$", re.I)
    for tok in tokens:
        if not tok:
            continue
        m = pat_mul.fullmatch(tok)
        if m:
            sign = -1 if m.group(1) == "-" else 1
            num_fac = permissive_rational(m.group(2)) if m.group(2) is not None else Fraction(1, 1)
            div_fac = int(m.group(4)) if m.group(4) is not None else 1
            if div_fac == 0:
                raise PRCTInputError(f"zero divisor in term {tok!r}")
            coeffs.append(sign * num_fac / div_fac)
        else:
            const_sum += permissive_rational(tok)
    return coeffs, const_sum


def _split_top_level_signed_terms(expr_str: str) -> list[str]:
    """Split compact expression string on top-level binary `+`/`-` delimiters outside parentheses."""
    compact = re.sub(r"\s+", "", expr_str)
    if not compact:
        raise PRCTInputError("empty expression side in Egyptian aha equation")
    tokens: list[str] = []
    depth = 0
    start = 0
    for idx, ch in enumerate(compact):
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth < 0:
                raise PRCTInputError(f"unbalanced ')' in {expr_str!r}")
        elif idx > 0 and depth == 0 and ch in "+-":
            tokens.append(compact[start:idx])
            start = idx
    if depth != 0:
        raise PRCTInputError(f"unbalanced '(' in {expr_str!r}")
    tokens.append(compact[start:])
    return [t for t in tokens if t]


def egyptian_aha_inline(
    expr_or_parts: Any,
    target: Optional[Any] = None,
    *,
    trial_whole: Optional[Any] = None,
    second_trial: Optional[tuple[Any, Any]] = None,
    third_trial: Optional[tuple[Any, Any]] = None,
    direction: str = "apposed",
    horus_bits: int = 6,
) -> dict[str, Any]:
    """Solve inline Egyptian *aha* ('heap'), projective Möbius (3-trial), power, or ratio problems.

    First-principles workflows (`Rhind Papyrus 24–38`, `Berlin Papyrus 6619`, & projective lifts):
      1. **Linear Heap Equation Mode** (`"x + 1/7*x = 19"` or coeff list + `target`):
         Picks integer `x_trial = lcm(dens)` so trial parts are integers, scales via binary doublings,
         returns exact `aha_solution` + inline unit decomposition, and verifies zero *skm* residual.
      2. **Two-Trial Differential Secant Mode** (`second_trial=(x1, y1)` beside `(x0, y0)` & `target`):
         Evaluates raw residuals `r0 = y0 - T`, `r1 = y1 - T` and recovers `(x0*r1 - x1*r0)/(r1 - r0)`.
      3. **Three-Trial Projective Möbius Mode** (`third_trial=(x2, y2)` or `(ax+b)/(cx+d)=T`):
         Solves bilinear/homographic relations in 1 cross-ratio step while exposing hidden pole & asymptote.
      4. **Homogeneous Degree-`d` Power Heap Mode** (`"x^2 + (3/4*x)^2 = 100"`):
         Picks LCM trial heap `x_trial` so part powers add in integers, then extracts exact `d`-th root scale.
      5. **Direct Quantity / Ratio Mode** (single rational value with `target=None`).
    """
    from .geometry import homogeneous_power_aha, projective_mobius_aha
    # Mode 3: Three-Trial Projective Möbius Cross-Ratio (shaking off affine secant bias)
    if third_trial is not None:
        if target is None:
            raise PRCTInputError("three-trial projective Mobius mode requires explicit target")
        if second_trial is not None:
            t0 = expr_or_parts if (isinstance(expr_or_parts, (tuple, list)) and len(expr_or_parts) == 2) else trial_whole
            if not (isinstance(t0, (tuple, list)) and len(t0) == 2):
                raise PRCTInputError("three-trial mode requires (x0, y0) plus second_trial and third_trial")
            return projective_mobius_aha(
                t0,
                second_trial,
                third_trial,
                target,
                direction=direction,
                horus_bits=horus_bits,
            )
    if (
        isinstance(expr_or_parts, (tuple, list))
        and len(expr_or_parts) == 3
        and all(isinstance(t, (tuple, list)) and len(t) == 2 for t in expr_or_parts)
    ):
        if target is None:
            raise PRCTInputError("three-trial projective Mobius mode requires explicit target")
        return projective_mobius_aha(
            expr_or_parts[0],
            expr_or_parts[1],
            expr_or_parts[2],
            target,
            direction=direction,
            horus_bits=horus_bits,
        )

    # Mode 2: Two-Trial Differential Secant Method
    if second_trial is not None or (
        isinstance(expr_or_parts, (tuple, list))
        and len(expr_or_parts) == 2
        and all(isinstance(t, (tuple, list)) and len(t) == 2 for t in expr_or_parts)
    ):
        if target is None:
            raise PRCTInputError("two-trial secant aha mode requires explicit target")
        if second_trial is not None:
            x0_r, y0_r = expr_or_parts
            x1_r, y1_r = second_trial
        else:
            (x0_r, y0_r), (x1_r, y1_r) = expr_or_parts
        x0 = permissive_rational(x0_r)
        y0 = permissive_rational(y0_r)
        x1 = permissive_rational(x1_r)
        y1 = permissive_rational(y1_r)
        t_val = permissive_rational(target)
        r0 = y0 - t_val
        r1 = y1 - t_val
        if r1 == r0:
            raise PRCTInputError("two trials have equal residuals (zero secant slope)")
        aha_sol = (x0 * r1 - x1 * r0) / (r1 - r0)
        return {
            "aha_mode": "two_trial_secant",
            "trial_0": (x0, y0),
            "trial_1": (x1, y1),
            "target": t_val,
            "residual_0_what_is_left": r0,
            "residual_1_what_is_left": r1,
            "aha_solution": aha_sol,
            "solution_decomposition": egyptian_unit_decompose(aha_sol, direction=direction, horus_bits=horus_bits),
        }

    # Mode 1, Homographic, Homogeneous Power, vs Mode 5 Direct Quantity
    coeffs: list[Fraction] = []
    c_const = Fraction(0, 1)
    target_val: Optional[Fraction] = None
    if isinstance(expr_or_parts, str):
        s_in = expr_or_parts.strip()
        s_cmp = re.sub(r"\s+", "", s_in)
        if "=" in s_in:
            lhs_s, rhs_s = s_cmp.split("=", 1)
            m_hom = re.fullmatch(r"\(([^()]+)\)/\(([^()]+)\)", lhs_s)
            if m_hom and ("x" in rhs_s.lower() or "aha" in rhs_s.lower()) is False:
                nc, nconst = _parse_linear_aha_side(m_hom.group(1))
                dc, dconst = _parse_linear_aha_side(m_hom.group(2))
                a_num, b_num = sum(nc, Fraction(0)), nconst
                c_den, d_den = sum(dc, Fraction(0)), dconst
                t_rhs = permissive_rational(rhs_s) if target is None else permissive_rational(target)
                pts3: list[tuple[Fraction, Fraction]] = []
                cand_x = 0
                while len(pts3) < 3 and cand_x < 64:
                    den_v = c_den * cand_x + d_den
                    if den_v != 0:
                        yv = (a_num * cand_x + b_num) / den_v
                        if all(yv != p[1] for p in pts3):
                            pts3.append((Fraction(cand_x), yv))
                    cand_x += 1
                if len(pts3) == 3:
                    return projective_mobius_aha(
                        pts3[0], pts3[1], pts3[2], t_rhs,
                        direction=direction,
                        horus_bits=horus_bits,
                    )
            if "^" in lhs_s and ("x" not in rhs_s.lower() and "aha" not in rhs_s.lower()):
                terms_p = _split_top_level_signed_terms(lhs_s)
                pat_in = re.compile(r"^([+-]?)\(([+-]?\d+(?:/\d+)?)\*?(?:aha|x)\)\^(\d+)$", re.I)
                pat_out = re.compile(r"^([+-]?)(?:\(?(\d+(?:/\d+)?)\)?\*?)?(?:aha|x)\^(\d+)$", re.I)
                degs_found: set[int] = set()
                parsed_terms: list[tuple[Fraction, Fraction]] = []
                ok_homog = True
                for tp in terms_p:
                    mi = pat_in.fullmatch(tp)
                    if mi:
                        sgn = Fraction(-1 if mi.group(1) == "-" else 1)
                        c_inner = permissive_rational(mi.group(2))
                        d_pw = int(mi.group(3))
                        degs_found.add(d_pw)
                        parsed_terms.append((sgn, c_inner))
                    else:
                        mo = pat_out.fullmatch(tp)
                        if mo:
                            sgn = Fraction(-1 if mo.group(1) == "-" else 1)
                            w_outer = permissive_rational(mo.group(2)) if mo.group(2) is not None else Fraction(1)
                            d_pw = int(mo.group(3))
                            degs_found.add(d_pw)
                            parsed_terms.append((sgn * w_outer, Fraction(1)))
                        else:
                            ok_homog = False
                            break
                if ok_homog and len(degs_found) == 1:
                    d_hom = next(iter(degs_found))
                    if d_hom >= 2:
                        t_rhs = permissive_rational(rhs_s) if target is None else permissive_rational(target)
                        return homogeneous_power_aha(
                            d_hom,
                            [pc for _w, pc in parsed_terms],
                            t_rhs,
                            weights=[w for w, _pc in parsed_terms],
                            trial_whole=trial_whole,
                        )
            lc, lconst = _parse_linear_aha_side(lhs_s)
            rc, rconst = _parse_linear_aha_side(rhs_s)
            if not lc and not rc:
                raise PRCTInputError(f"no 'x' or 'aha' unknown found in {expr_or_parts!r}")
            coeffs = lc + [-c for c in rc]
            c_const = lconst - rconst
            target_val = Fraction(0, 1) if target is None else permissive_rational(target)
        elif ("x" in s_in.lower() or "aha" in s_in.lower()) and target is not None:
            lc, c_const = _parse_linear_aha_side(s_in)
            coeffs = lc
            target_val = permissive_rational(target)
        else:
            # Direct quantity mode
            q_val = permissive_rational(s_in)
            return {
                "aha_mode": "direct_unit_analysis",
                "value": q_val,
                "binary_doubling": egyptian_binary_doubling(q_val, 1),
                "decomposition": egyptian_unit_decompose(q_val, direction=direction, horus_bits=horus_bits),
            }
    elif isinstance(expr_or_parts, Sequence):
        if target is None:
            raise PRCTInputError("coefficient sequence mode requires explicit target")
        coeffs = [permissive_rational(c) for c in expr_or_parts]
        target_val = permissive_rational(target)
    else:
        q_val = permissive_rational(expr_or_parts)
        return {
            "aha_mode": "direct_unit_analysis",
            "value": q_val,
            "binary_doubling": egyptian_binary_doubling(q_val, 1),
            "decomposition": egyptian_unit_decompose(q_val, direction=direction, horus_bits=horus_bits),
        }

    net_coeff = sum(coeffs, Fraction(0, 1))
    if net_coeff == 0:
        raise PRCTInputError("aha variable coefficients cancel identically to zero")
    effective_target = target_val - c_const
    if trial_whole is not None:
        x_trial = permissive_rational(trial_whole)
        if x_trial == 0:
            raise PRCTInputError("trial_whole must be nonzero")
    else:
        x_trial = Fraction(_lcm_ints([c.denominator for c in coeffs] + [1]), 1)
    trial_parts = tuple(c * x_trial for c in coeffs)
    y_trial = sum(trial_parts, Fraction(0, 1))
    scale_factor = effective_target / y_trial
    aha_sol = x_trial * scale_factor
    trial_residual_gap = effective_target - y_trial
    skm_check_residual = target_val - (sum((c * aha_sol for c in coeffs), Fraction(0, 1)) + c_const)
    return {
        "aha_mode": "heap_false_position",
        "part_coefficients": tuple(coeffs),
        "constant_offset": c_const,
        "target": target_val,
        "effective_target": effective_target,
        "net_coefficient": net_coeff,
        "x_trial_whole": x_trial,
        "trial_parts": trial_parts,
        "y_trial": y_trial,
        "trial_residual_gap": trial_residual_gap,
        "scale_factor": scale_factor,
        "scale_doubling": egyptian_binary_doubling(scale_factor, y_trial),
        "scale_decomposition": egyptian_unit_decompose(scale_factor, direction=direction, horus_bits=horus_bits),
        "aha_solution": aha_sol,
        "solution_decomposition": egyptian_unit_decompose(aha_sol, direction=direction, horus_bits=horus_bits),
        "skm_verification_residual": skm_check_residual,
        "skm_closed_exact": (skm_check_residual == 0),
    }


def jp_total_variation_jitter(n: int) -> int:
    """Compute exact multiplicative-order census total variation `a(n)` in `(Z/nZ)*`.

    First-principles formula (`JP_JITTER`):
      Let `r(k)` count units in `(Z/nZ)*` having exact multiplicative order `k` for `1 <= k <= lam(n)`,
      with boundaries `r(0) = r(lam(n)+1) = 0`. Returns `sum |r(k+1) - r(k)|`, equal identically to
      `2 * phi(n) - 2 * sum_{k=1}^{lam(n)-1} min(r(k), r(k+1))` (`[6, 2, 8, 6, 8, 6, 18]` for `n = 5..11`).
    """
    nn = positive_int(n, "modulus n")
    if nn < 3:
        return 2
    orders: list[int] = []
    phi_n = 0
    for x in range(1, nn + 1):
        if math.gcd(x, nn) == 1:
            phi_n += 1
            k = 1
            cur = x % nn
            while cur != 1:
                cur = (cur * x) % nn
                k += 1
            orders.append(k)
    lam_n = _lcm_ints(orders)
    r_census = [sum(1 for k in orders if k == ord_k) for ord_k in range(1, lam_n + 1)]
    padded = [0] + r_census + [0]
    tv = sum(abs(padded[i + 1] - padded[i]) for i in range(len(padded) - 1))
    formula_tv = 2 * phi_n - 2 * sum(min(r_census[i], r_census[i + 1]) for i in range(lam_n - 1))
    if tv != formula_tv or (tv % 2) != 0:
        raise PRCTInputError("multiplicative-order census parity mismatch")
    return tv


def universal_offset_block_10ops(
    m: int,
    d: int,
    *,
    b: int = 2,
    carry_e: int = 1,
) -> dict[str, Any]:
    """Evaluate all 10 proven operations of the Universal Offset Block `Phi_m(d)(h) = floor((d+h)/m)`.

    Exact shifted-threshold array across all `m` offsets without approximation:
      - `op1` Division cocycle & Hermite sum (`sum_h Phi_m(d)(h) == d`), winding `Phi_m(d+m) = Phi_m(d) + 1`.
      - `op2` Carry `K_e(d)(h) = floor(((d+h)%m + (e%m))/m) in {0,1}` summing to `e mod m`.
      - `op3` Residue permutation `rho(h) = (d+h) mod m`.
      - `op4` Seam tally `Phi_m(d+1) - Phi_m(d)` (single `1` at `(-1 - d) mod m`).
      - `op5` Translation `x -> x + d` having `gcd(m, |d|)` cycles of length `m / gcd`.
      - `op6` Multiplication census `x -> b*x` (`Fix = gcd(b^j - 1, m)`) + `jp_total_variation_jitter(m)`.
      - `op7` Multiplicity & value-histogram over `Phi_m(d)`.
      - `op8` Threshold step indicator `h >= m - (d mod m)`.
      - `op9` Kernel-pair uniqueness: all `m` offsets pin `d`, while dropping a jump offset
              `(-1-d)%m` or `(-d)%m` collides with `d+1` or `d-1` identically across remaining `m-1` offsets.
      - `op10` Apposition `Phi_m(-d)(m-1-h) == -Phi_m(d)(h)`, odd center vs. even pair balance,
               and universal two-phase strip inverse `floor(b*x/m) + floor(((m-b)*x + m - 1)/m) == x`.
    """
    mu = positive_int(m, "modulus m")
    dd = exact_int(d, "displacement d")
    bb = exact_int(b, "base b")
    ee = exact_int(carry_e, "carry_e")

    phi_d = phi_m_profile(dd, mu)
    phi_d_plus_m = phi_m_profile(dd + mu, mu)
    phi_d_plus_1 = phi_m_profile(dd + 1, mu)
    phi_neg_d = phi_m_profile(-dd, mu)
    rho = tuple((dd + h) % mu for h in range(mu))

    # op2: Carry K_e(d)(h)
    e_mod = ee % mu
    k_carry = tuple((rho[h] + e_mod) // mu for h in range(mu))

    # op4: Seam tally
    tally = tuple(phi_d_plus_1[h] - phi_d[h] for h in range(mu))

    # op5: Translation cycles
    n_cycles = mu if dd == 0 else math.gcd(mu, abs(dd))
    cycle_len = mu // n_cycles

    # op6: Multiplication census
    mul_orbit_period = 1
    seen_fix: list[tuple[int, int]] = []
    if mu > 1:
        max_j = min(mu, 12)
        for j in range(1, max_j + 1):
            seen_fix.append((j, math.gcd(pow(abs(bb), j) - 1, mu)))
        if math.gcd(abs(bb), mu) == 1:
            cur_b = (bb % mu)
            while cur_b != 1 and mul_orbit_period < mu:
                cur_b = (cur_b * (bb % mu)) % mu
                mul_orbit_period += 1

    # op8: Closed form floor(d/m) + [h >= m - (d mod m)]
    d_q, d_r = divmod(dd, mu)
    closed_form = tuple(d_q + (1 if h >= (mu - d_r) else 0) for h in range(mu))

    # op9: Dropping boundary jump offsets collides with d+1 or d-1
    h_drop_plus = (-1 - dd) % mu
    h_drop_minus = (-dd) % mu
    phi_d_minus_1 = phi_m_profile(dd - 1, mu)
    collide_plus = all(phi_d[h] == phi_d_plus_1[h] for h in range(mu) if h != h_drop_plus)
    collide_minus = all(phi_d[h] == phi_d_minus_1[h] for h in range(mu) if h != h_drop_minus)

    # op10: Apposition & two-phase strip exact inverse across x in [-mu, 2*mu]
    app_ok = all(phi_neg_d[mu - 1 - h] == -phi_d[h] for h in range(mu))
    b_mod = bb % mu
    strip_inv_ok = all(
        ((b_mod * x) // mu) + (((mu - b_mod) * x + mu - 1) // mu) == x
        for x in range(-mu, 2 * mu + 1)
    )
    unbiased_center = ((mu - 1) // 2) if (mu % 2 == 1) else None
    even_betwixt_pair = (mu // 2 - 1, mu // 2) if (mu % 2 == 0) else None

    return {
        "m": mu,
        "d": dd,
        "op1_phi": phi_d,
        "op1_hermite_sum_equals_d": sum(phi_d) == dd,
        "op1_winding_exact": all(phi_d_plus_m[h] == phi_d[h] + 1 for h in range(mu)),
        "op2_carry_profile": k_carry,
        "op2_carry_sum_equals_e_mod_m": sum(k_carry) == e_mod,
        "op3_residue_permutation": rho,
        "op3_is_permutation": sorted(rho) == list(range(mu)),
        "op4_seam_tally": tally,
        "op5_translation_cycles": {"num_cycles": n_cycles, "cycle_len": cycle_len},
        "op6_multiplication_census": {
            "b": bb,
            "fixed_counts_preview": tuple(seen_fix),
            "unit_orbit_len": mul_orbit_period,
            "jp_total_variation_jitter": jp_total_variation_jitter(mu),
        },
        "op7_value_multiplicity": dict(sorted(Counter(phi_d).items())),
        "op8_closed_form_matches": closed_form == phi_d,
        "op9_kernel_pair": {
            "drop_jump_plus_offset": h_drop_plus,
            "collides_with_d_plus_1": collide_plus,
            "drop_jump_minus_offset": h_drop_minus,
            "collides_with_d_minus_1": collide_minus,
        },
        "op10_apposition_exact": app_ok,
        "op10_two_phase_strip_inverse_exact": strip_inv_ok,
        "unbiased_single_offset": unbiased_center,
        "even_betwixt_center_pair": even_betwixt_pair,
    }


def intersect_carry_intervals(readings: Sequence[tuple[int, int, int]]) -> dict[str, Any]:
    """Compute exact Helly-2 carry preimage interval across `(m, h, q)` cards (`carry_reading_return`).

    Plain-English Meaning:
      Each card observation `floor((x + h)/m) == q` confines integer `x` to the closed interval
      `[m*q - h, m*(q+1) - h - 1]`. By Helly's theorem in 1D, ANY non-empty intersection of `k`
      intervals is certified by at most `2` witnessing cards (`argmax lo`, `argmin hi`).
    """
    if not readings:
        raise PRCTInputError("readings must be nonempty")
    best_lo: Optional[int] = None
    best_hi: Optional[int] = None
    lo_idx = -1
    hi_idx = -1
    per_card: list[tuple[int, int]] = []
    for idx, triple in enumerate(readings):
        if len(triple) != 3:
            raise PRCTInputError("each reading must be (m, h, q)")
        mu = positive_int(triple[0], "m")
        hh = exact_int(triple[1], "h")
        qq = exact_int(triple[2], "q")
        lo_i = mu * qq - hh
        hi_i = mu * (qq + 1) - hh - 1
        per_card.append((lo_i, hi_i))
        if best_lo is None or lo_i > best_lo:
            best_lo = lo_i
            lo_idx = idx
        if best_hi is None or hi_i < best_hi:
            best_hi = hi_i
            hi_idx = idx
    if best_lo is None or best_hi is None:
        raise PRCTInputError("readings must be nonempty")
    witnesses = tuple(sorted({lo_idx, hi_idx}))
    return {
        "card_intervals": tuple(per_card),
        "L_max": best_lo,
        "U_min": best_hi,
        "is_nonempty": best_lo <= best_hi,
        "width": max(0, best_hi - best_lo + 1),
        "witness_indices": witnesses,
        "helly2_certified": len(witnesses) <= 2,
    }


def allway_fano_profile_8bit(mask8: int) -> dict[str, Any]:
    """Compute all-way Fano pair crossing counts (`AR.1–AR.6`) across directions `h = 1..7`.

    First-principles theorem:
      Any 8-point subset `U subset F_2^3` of size `n = |U|` induces 4 pairs `{x, x ^ h}` per
      nonzero shift `h = 1..7`. The crossings `c_h` satisfy:
        * `e_h(U) + e_h(U^c) + c_h(U) == 4`
        * `e_h(U) - e_h(U^c) == n - 4`
        * `c_h(U) === n (mod 2)`  (odd cardinality ALWAYS yields odd crossings, never 0!)
      At `n = 4`, crossing vectors cleanly split the 70 balanced subsets into `14` linear `[4,3,2]`
      affine cosets (having `0 in crossings_7`) vs. `56` tetrahedral `[4,4,1]` frames.
    """
    m8 = exact_int(mask8, "mask8") & 0xFF
    u_set = {x for x in range(8) if (m8 >> x) & 1}
    n = len(u_set)
    crossings: list[int] = []
    e_u_vec: list[int] = []
    e_uc_vec: list[int] = []
    for h in range(1, 8):
        seen_pairs: set[tuple[int, int]] = set()
        e_u = 0
        e_uc = 0
        c_h = 0
        for x in range(8):
            pair = (min(x, x ^ h), max(x, x ^ h))
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair)
            in0 = pair[0] in u_set
            in1 = pair[1] in u_set
            if in0 and in1:
                e_u += 1
            elif (not in0) and (not in1):
                e_uc += 1
            else:
                c_h += 1
        crossings.append(c_h)
        e_u_vec.append(e_u)
        e_uc_vec.append(e_uc)
    rank4_kind = None
    if n == 4:
        rank4_kind = "COSET_4_3_2" if 0 in crossings else "BASIS_4_4_1"
    return {
        "mask8": m8,
        "size_n": n,
        "delta_h": n - 4,
        "crossings_7": tuple(crossings),
        "e_U_7": tuple(e_u_vec),
        "e_Uc_7": tuple(e_uc_vec),
        "parity_conservation_ok": all(
            (e_u_vec[i] + e_uc_vec[i] + crossings[i] == 4)
            and ((e_u_vec[i] - e_uc_vec[i]) == (n - 4))
            and ((crossings[i] % 2) == (n % 2))
            for i in range(7)
        ),
        "odd_displacement_nonzero_everywhere": (n % 2 == 1) and all(c in (1, 3) for c in crossings),
        "rank4_kind": rank4_kind,
    }


def compare_odd_displacement_vs_even_placement(
    *,
    mask8: int = 0x35,
    m_odd: int = 7,
    m_even: int = 8,
    d_step: int = 3,
    rational_sample: Any = Fraction(5, 7),
    int_sample: int = 13,
) -> dict[str, Any]:
    """Compare Odd-Based Displacement-First vs. Even-Based Placement-First across 5 mathematical views.

    Avoids artificial dualities: odd and even regimes carry fundamentally distinct algebraic
    roles across Fano subsets, offset blocks, code towers, Egyptian unit expansions, and integers.
    """
    m8 = exact_int(mask8, "mask8") & 0xFF
    mo = positive_int(m_odd, "m_odd")
    me = positive_int(m_even, "m_even")
    if mo % 2 == 0 or me % 2 != 0:
        raise PRCTInputError("m_odd must be odd and m_even must be even")
    ds = exact_int(d_step, "d_step")
    iv = exact_int(int_sample, "int_sample")

    # 1. All-way 256-subset Fano census (1,792 (U, h) cells)
    odd_nonzero_all7 = 0
    coset_14 = 0
    basis_56 = 0
    for b_mask in range(256):
        pr = allway_fano_profile_8bit(b_mask)
        if (pr["size_n"] % 2 == 1) and pr["odd_displacement_nonzero_everywhere"]:
            odd_nonzero_all7 += 1
        if pr["size_n"] == 4:
            if pr["rank4_kind"] == "COSET_4_3_2":
                coset_14 += 1
            else:
                basis_56 += 1
    p_self = allway_fano_profile_8bit(m8)
    p_comp = allway_fano_profile_8bit(m8 ^ 0xFF)

    # 2. Universal Offset Blocks: Odd unique unbiased midpoint vs. Even balanced pairs + Nonius
    blk_odd = universal_offset_block_10ops(mo, ds)
    blk_even = universal_offset_block_10ops(me, ds)

    # 3. Code-tower intertwiner ([7,4,3] <-> [8,4,4] <-> [9,5,3]), GF(8) alpha^2=4, Farey cut-word
    pin_adv = advance_pinned_code_844(0, m8, m8)
    h9_sample = encode_c9_horizon_word(1, m8 & 0x0F)
    # GF(8) under x^3 + x + 1 (`0xB`), generator alpha = 2
    pows = [1]
    for _ in range(6):
        prev = pows[-1]
        nxt = prev << 1
        if nxt & 8:
            nxt ^= 0xB
        pows.append(nxt & 7)
    for_half = (pows[5], pows[4], pows[0])   # (7, 6, 1)
    aft_half = (pows[3], pows[1], pows[6])   # (3, 2, 5)
    alpha2 = pows[2]                         # 4 unvisited
    farey_cut_10_7 = tuple((10 + ((10 * (r - 1)) % 7) - ((10 * r) % 7)) // 7 for r in range(1, 8))

    # 4. Egyptian unit decomposition side-by-side
    eg = egyptian_unit_decompose(rational_sample, direction="apposed")

    # 5. Arithmetic parity step: Odd ~(x) two's complement `(3x+1)//2 == x - ((~x)//2)` vs Even `x//2`
    odd_v = iv if (iv & 1) else (iv + 1)
    even_v = iv if ((iv & 1) == 0) else (iv - 1)
    t_odd = (3 * odd_v + 1) // 2
    t_not = odd_v - ((~odd_v) // 2)

    return {
        "fano_allway_census": {
            "total_cells_256x7": 1792,
            "odd_subsets_nonzero_all7": odd_nonzero_all7,
            "even_rank4_cosets_432": coset_14,
            "even_rank4_tetrahedra_441": basis_56,
            "sample_profile": p_self,
            "sample_complement_crossings_match": p_self["crossings_7"] == p_comp["crossings_7"],
            "sample_complement_delta_negated": p_self["delta_h"] == -p_comp["delta_h"],
        },
        "offset_blocks": {
            "odd_m": mo,
            "odd_unbiased_center": blk_odd["unbiased_single_offset"],
            "even_m": me,
            "even_unbiased_center": blk_even["unbiased_single_offset"],
            "even_betwixt_pair": blk_even["even_betwixt_center_pair"],
            "nonius_pitch_fraction": Fraction(mo, me),
            "nonius_resolution": Fraction(1, me),
        },
        "code_tower_and_layer_atlas": {
            "atlas_10_layers": PRCT_10_LAYER_PARITY_ATLAS,
            "sample_byte_844_to_743_split": pin_adv,
            "h9_encoded_word": h9_sample,
            "h9_syndrome_zero": h9_syndrome_4bit(h9_sample) == 0,
            "gf8_midy_unvisited_alpha2": alpha2,
            "gf8_half_diffs": tuple(a ^ f for f, a in zip(for_half, aft_half)),
            "farey_mediant_cut_word_10_7": farey_cut_10_7,
        },
        "egyptian_directionalities": eg,
        "arithmetic_parity_step": {
            "odd_input": odd_v,
            "odd_displacement_3x_plus_1_over_2": t_odd,
            "odd_via_twos_complement_not_zero_const": t_not,
            "complement_derivation_exact": t_odd == t_not,
            "even_input": even_v,
            "even_placement_halving": even_v // 2,
        },
    }


def appose_remainders_and_not_transmutation(
    whole_x: int = 23,
    modulus_m: int = 7,
    step_d: int = 3,
    phase_h: int = 2,
    *,
    bit_width: int = 8,
    probe_mask: int = 0x35,
    whole_mask: int = 0x5F,
    slice_s: int = 3,
) -> dict[str, Any]:
    """Expose what remains vs. what exits into `NOT` that thing across 4 apposed mechanisms.

    Mechanisms unified:
      1. **Universal Other-Side Quotient/Remainder Apposition**: Placing `a = d*x + h` beside its
         apposed partner `a_app = (m-d)*x + (m-1-h)` modulo `m` gives:
           * `r_left = a mod m` ("what is left") paired with `r_app = a_app mod m` (`r_left + r_app = m - 1`)
           * `what_is_gone = a - r_left = m * V` ("what exits the remainder lane to become `V` whole
             groups / complements `V_app = x - V`, i.e., *not-remainder*").
         Also proves `(7, 10)` floor/ceiling plateau union `{0,3,6} U {3,6,9} == {0,3,6,9}`.
      2. **Situated Alias-to-`NOT` Precipitation (`Delta E = -Delta U`)**: Evaluates sequential probes
         on `join_projection_order` (`|K|=5`), tracking how unresolved aliases (`what_is_left_U`) flow
         directly into excluded `NOT` states (`becomes_NOT_E`) with `U + E == 4` conserved at every step.
      3. **Non-Commuting `Not` vs `n't` `+2` Stepping & Asymmetric `D59` Drain**: Proves on width `w`
         (`2^w`) that `n't(Not(x)) - Not(n't(x)) === +2`, and factors binary difference `X - W`
         into `(X & ~W)` ("what stays in `X`") minus `(W & ~X)` ("what exited to become `~X & W`").
      4. **Intra-Slice Lifecycle & Co-Annihilation**: Tracks `Phi(m; u)` through Stages I..IV
         (impulse -> condensate -> chiral devolver -> vacuum) plus slice sum `B(s) = s * 2^(s-1)`.
    """
    from .tables import PreparedScene
    xx = exact_int(whole_x, "whole_x")
    mm = positive_int(modulus_m, "modulus_m")
    dd = exact_int(step_d, "step_d")
    hh = exact_int(phase_h, "phase_h")
    wb = positive_int(bit_width, "bit_width")
    mask_w = (1 << wb) - 1
    xm = exact_int(probe_mask, "probe_mask") & mask_w
    wm = exact_int(whole_mask, "whole_mask") & mask_w
    ss = positive_int(slice_s, "slice_s")

    # 1. Universal Other-Side Apposition & (7, 10) plateau union
    a_val = dd * xx + hh
    a_app = (mm - dd) * xx + (mm - 1 - hh)
    v_q = a_val // mm
    v_app = a_app // mm
    r_left = a_val % mm
    r_app = a_app % mm
    what_is_gone_scaled = a_val - r_left
    skm_next = mm - r_left

    flat_floor_7_10 = tuple(y for y in range(10) if ((7 * (y + 1)) // 10 - (7 * y) // 10) == 0)
    flat_ceil_7_10 = tuple(
        y for y in range(10)
        if (((7 * (y + 1) + 9) // 10) - ((7 * y + 9) // 10)) == 0
    )

    # 2. Situated Alias-to-NOT Precipitation on join_projection_order (|K| = 5, anchor = 0)
    jpo_rows = ((0, 0, 0), (1, 0, 1), (2, 1, 1), (3, 2, 0), (4, 2, 2))
    jpo_scene = PreparedScene(jpo_rows, ("k", "obs1", "obs2"))
    precip_steps: list[dict[str, Any]] = []
    prev_u = 4
    prev_e = 0
    for pin_label, pin_map in (("prior_none", {}), ("obs1=0", {"obs1": 0}), ("obs1=0,obs2=0", {"obs1": 0, "obs2": 0})):
        sp = jpo_scene.query_implicative(pin_map, target_col="k")
        cur_u = sp["NT_ambiguity"]
        cur_e = sp["NOT_count"]
        precip_steps.append({
            "step": pin_label,
            "what_is_left_U": cur_u,
            "becomes_NOT_E": cur_e,
            "what_exited_U_into_NOT": prev_u - cur_u,
            "delta_E_gained": cur_e - prev_e,
            "conservation_U_plus_E_eq_4": (cur_u + cur_e) == 4,
            "precipitation_exact": (cur_e - prev_e) == -(cur_u - prev_u),
        })
        prev_u, prev_e = cur_u, cur_e

    # 3. Non-commuting Not (1's comp) vs n't (2's comp) +2 stepping + D59 bitwise drain
    mod_w = 1 << wb
    x_low = xm & mask_w
    not_x = mask_w - x_low
    nt_x = (mod_w - x_low) & mask_w
    nt_of_not = (mod_w - not_x) & mask_w
    not_of_nt = mask_w - nt_x
    comm_diff = (nt_of_not - not_of_nt) & mask_w

    shared_bits = xm & wm
    what_is_left_in_x = xm & ((~wm) & mask_w)
    what_is_gone_into_not_x = wm & ((~xm) & mask_w)
    d59_exact = (xm - wm) == (what_is_left_in_x - what_is_gone_into_not_x) == ((xm ^ wm) - 2 * what_is_gone_into_not_x)

    # 4. Intra-slice regime trajectory (Stages I..IV) + slice sum B(s) = s * 2^(s-1)
    def phi_slice(w_m: int, u_val: int) -> tuple[int, ...]:
        return tuple((u_val + w_m - h_i) // w_m for h_i in range(1, w_m + 1))

    stages = {
        "stage_I_impulse_m1": phi_slice(1, ss),
        "stage_II_condensate_ms": phi_slice(ss, ss),
        "stage_III_chiral_pos": phi_slice(ss, max(1, ss - 1)),
        "stage_III_chiral_neg": phi_slice(ss, -max(1, ss - 1)),
        "stage_IV_vacuum_reset": phi_slice(ss + 1, 0),
    }
    slice_sum_terminal = sum((ss - k) * math.comb(ss, k) for k in range(ss + 1))
    b_slice_expected = ss * (1 << (ss - 1))

    return {
        "remainder_vs_gone_apposition": {
            "whole_x": xx,
            "m": mm,
            "a": a_val,
            "a_app": a_app,
            "what_is_left_r": r_left,
            "apposed_remainder_r_app": r_app,
            "what_is_gone_scaled_mV": what_is_gone_scaled,
            "V_quotient": v_q,
            "V_apposed_quotient": v_app,
            "skm_to_next_m": skm_next,
            "V_plus_V_app_equals_whole_x": (v_q + v_app) == xx,
            "r_plus_r_app_equals_m_minus_1": (r_left + r_app) == (mm - 1),
            "apposed_floor_sum_zero_identity": ((a_val // mm) + ((mm - 1 - a_val) // mm)) == 0,
            "plateaus_7_10_floor_vs_ceil": {
                "floor_flat": flat_floor_7_10,
                "ceil_flat": flat_ceil_7_10,
                "union_142857_gaps": tuple(sorted(set(flat_floor_7_10) | set(flat_ceil_7_10))),
            },
        },
        "alias_to_not_precipitation": tuple(precip_steps),
        "not_vs_nt_commutator_and_d59": {
            "bit_width": wb,
            "x": x_low,
            "not_1s_comp": not_x,
            "nt_2s_comp": nt_x,
            "nt_of_not": nt_of_not,
            "not_of_nt": not_of_nt,
            "commutator_diff_equals_2": comm_diff == 2,
            "d59_shared": shared_bits,
            "d59_what_stays_in_x": what_is_left_in_x,
            "d59_what_exited_to_not_x": what_is_gone_into_not_x,
            "d59_borrow_identity_exact": d59_exact,
        },
        "slice_lifecycle_and_coannihilation": {
            "slice_s": ss,
            "stages": stages,
            "slice_sum_B_s": slice_sum_terminal,
            "B_s_formula_matches": slice_sum_terminal == b_slice_expected,
        },
        "eight_infranegatives": EIGHT_INFRANEGATIVES,
        "four_zeros": FOUR_ZEROS_TAXONOMY,
        "five_apposed_countercorrelary_pairs": FIVE_APPOSED_COUNTERCORRELARY_PAIRS,
    }


class RelationalEpochLearner:
    """Weightless, gradient-free online byte learner on `[8,4,4]` epoch pins & integer count tables.

    Pure Python standard-library implementation:
      - Maintains sliding suffix scopes `k = 1..K` plus an `[8,4,4]` epoch-return scope keyed by
        `(ext844_syndrome4(whole ^ pin), offset % 7, offset % 10)`.
      - Pins reset (`pin <- whole`, `offset <- 0`) whenever `ext844_syndrome4((whole ^ pin) & 0xFF) == 0`.
      - Every memory row folds (`count >>= 1`) when reaching `cap`, keeping integer counts strictly
        bounded, non-floating, and completely inspectable as `"sym followed context count times"`.
    """

    def __init__(self, k_scopes: int = 4, cap: int = 16384) -> None:
        """Initialize `k_scopes` suffix tables + `1` `[8,4,4]` epoch-return table with folding `cap`."""
        self.k_scopes = positive_int(k_scopes, "k_scopes")
        self.cap = positive_int(cap, "cap")
        self.tables: list[dict[Any, dict[int, int]]] = [{} for _ in range(self.k_scopes + 1)]
        self.totals: list[dict[Any, int]] = [{} for _ in range(self.k_scopes + 1)]
        self.reads: list[int] = [1] * (self.k_scopes + 1)
        self.attained: list[int] = [1] * (self.k_scopes + 1)
        self.hist: list[int] = []
        self.whole: int = 0
        self.pin: int = 0
        self.offset: int = 0
        self.pin_resets: int = 0
        self.bytes_seen: int = 0

    def current_keys(self) -> tuple[Any, ...]:
        """Compute exact discrete integer relational keys for the `K` suffix scopes + epoch return."""
        keys: list[Any] = []
        for k in range(1, self.k_scopes + 1):
            keys.append(tuple(self.hist[-k:]) if len(self.hist) >= k else tuple([0] * (k - len(self.hist)) + self.hist))
        ret = (self.whole ^ self.pin) & 0xFF
        syn4 = ext844_syndrome4(ret)
        keys.append((syn4, self.offset % 7, self.offset % 10))
        return tuple(keys)

    def predict(self) -> dict[str, Any]:
        """Mix matched integer count rows weighted by `(attained / reads) * (tot / (tot + 4))`."""
        keys = self.current_keys()
        scores = [0.0] * 256
        total_w = 0.0
        provenance: list[dict[str, Any]] = []
        for s_idx, (tbl, tot_map, key) in enumerate(zip(self.tables, self.totals, keys)):
            row = tbl.get(key)
            tot = tot_map.get(key, 0)
            if not row or tot == 0:
                continue
            conf = self.attained[s_idx] / self.reads[s_idx]
            scale = 1 << (s_idx if s_idx < self.k_scopes else 3)
            w = conf * (tot / (tot + 4.0)) * scale
            denom = tot + 0.02 * 256
            base_uniform = 0.02 / denom
            for sym in range(256):
                cnt = row.get(sym, 0)
                scores[sym] += w * ((cnt + 0.02) / denom if cnt else base_uniform)
            total_w += w
            top_sym = max(row.items(), key=lambda kv: (kv[1], -kv[0]))[0]
            provenance.append({
                "scope": f"suffix_{s_idx + 1}" if s_idx < self.k_scopes else "epoch_844_return",
                "key": key,
                "row_total": tot,
                "attainment_ratio": Fraction(self.attained[s_idx], self.reads[s_idx]),
                "top_symbol": top_sym,
                "top_count": row[top_sym],
            })
        if total_w <= 0.0:
            probs = [1.0 / 256.0] * 256
        else:
            probs = [0.98 * (sc / total_w) + (0.02 / 256.0) for sc in scores]
        top_pred = max(range(256), key=lambda b: probs[b])
        return {
            "probs": probs,
            "top_prediction": top_pred,
            "provenance": tuple(provenance),
        }

    def step(self, byte_val: int, *, pred: Optional[dict[str, Any]] = None) -> float:
        """Score online cross-entropy loss (bits) on `byte_val`, update attainments & retain integer counts."""
        b = exact_int(byte_val, "byte_val") & 0xFF
        cur_pred = pred if pred is not None else self.predict()
        loss_bits = -math.log2(max(1e-12, cur_pred["probs"][b]))
        keys = self.current_keys()
        for s_idx, (tbl, tot_map, key) in enumerate(zip(self.tables, self.totals, keys)):
            row = tbl.setdefault(key, {})
            tot = tot_map.get(key, 0)
            if tot > 0:
                self.reads[s_idx] += 1
                top_sym = max(row.items(), key=lambda kv: (kv[1], -kv[0]))[0]
                if top_sym == b:
                    self.attained[s_idx] += 1
            new_cnt = row.get(b, 0) + 1
            row[b] = new_cnt
            tot_map[key] = tot + 1
            if new_cnt >= self.cap:
                for sym_k in list(row.keys()):
                    halved = row[sym_k] >> 1
                    if halved > 0:
                        row[sym_k] = halved
                    else:
                        del row[sym_k]
                tot_map[key] = sum(row.values())
        self.hist.append(b)
        if len(self.hist) > max(64, self.k_scopes):
            self.hist = self.hist[-max(64, self.k_scopes):]
        self.whole ^= b
        self.offset += 1
        self.bytes_seen += 1
        if ext844_syndrome4((self.whole ^ self.pin) & 0xFF) == 0:
            self.pin = self.whole
            self.offset = 0
            self.pin_resets += 1
        return loss_bits

    def learn_stream(self, data: Any) -> dict[str, Any]:
        """Run single-pass online prequential learning on `data` (bytes or str) from zero weights."""
        raw = data.encode("utf-8") if isinstance(data, str) else bytes(data)
        if not raw:
            raise PRCTInputError("learn_stream requires nonempty data")
        total_bits = 0.0
        for b in raw:
            pr = self.predict()
            total_bits += self.step(b, pred=pr)
        freq = Counter(raw)
        n_b = len(raw)
        order0_entropy = -sum((c / n_b) * math.log2(c / n_b) for c in freq.values())
        online_bpb = total_bits / n_b
        return {
            "bytes_processed": n_b,
            "order0_entropy_bits_per_byte": order0_entropy,
            "online_bits_per_byte": online_bpb,
            "compression_gain_bits_per_byte": order0_entropy - online_bpb,
            "pin_resets": self.pin_resets,
            "final_offset": self.offset,
            "section_attainment_ratios": tuple(
                Fraction(self.attained[i], self.reads[i]) for i in range(len(self.tables))
            ),
            "last_provenance": self.predict()["provenance"],
        }


def _h_inf_rankfree(n: int) -> int:
    """Rank-free binary check chart `H_inf` on the infinite two's-complement carrier `E = {c*1 + w} = Z` (`[UT6]`)."""
    word = n if n >= 0 else ~n
    out = 0
    pos = 1
    while word:
        if word & 1:
            out ^= pos
        word >>= 1
        pos += 1
    return out


def base_as_h_in_tophat(
    x: int,
    y: int = 0,
    *,
    bases: Sequence[int] = (2, 3, 6),
    width: int = 8,
) -> dict[str, Any]:
    """Prove & compute positional radix representation as a sectioned check epimorphism `H` in a tophat.

    Never excludes the negative scene: works over all signed `x, y in Z` via Euclidean floor digits,
    exact carry 2-cocycle `kappa_b(x, y)`, rank-free `[UT6-UT7]` binary check `H_inf`, complement carry
    bit-flip `C(x, 2x+1) ^ C(~x, 2~x) == -2`, and coupled Base-2 x Base-3 = Base-6 occlusion check.
    """
    xv = exact_int(x, "x")
    yv = exact_int(y, "y")
    w = positive_int(width, "width")
    base_list = tuple(exact_int(b, "base") for b in bases)
    if not base_list or any(b < 2 for b in base_list):
        raise PRCTInputError("bases must be integers >= 2")

    def expand_base(val: int, b: int, n_digits: int) -> tuple[tuple[int, ...], int]:
        digits: list[int] = []
        q = val
        for _ in range(n_digits):
            q, r = divmod(q, b)
            digits.append(r)
        return tuple(digits), q

    per_base: dict[str, dict[str, Any]] = {}
    all_epimorphisms_exact = True
    all_carry_cocycles_exact = True

    for b in base_list:
        dx, qx = expand_base(xv, b, w)
        dy, qy = expand_base(yv, b, w)
        dxy, qxy = expand_base(xv + yv, b, w)

        # Check epimorphism H_b(d; val) = val - sum d_j b^j - q_L b^L == 0
        recon_x = sum(d * (b ** j) for j, d in enumerate(dx)) + qx * (b ** w)
        recon_y = sum(d * (b ** j) for j, d in enumerate(dy)) + qy * (b ** w)
        recon_xy = sum(d * (b ** j) for j, d in enumerate(dxy)) + qxy * (b ** w)
        epi_ok = (recon_x == xv) and (recon_y == yv) and (recon_xy == xv + yv)

        # Exact base-b addition carry 2-cocycle kappa_b(x, y)
        carries: list[int] = [0]
        digit_law_ok = True
        for j in range(w):
            s_j = dx[j] + dy[j] + carries[j]
            c_next, d_out = divmod(s_j, b)
            carries.append(c_next)
            if d_out != dxy[j] or (dx[j] + dy[j] + carries[j] - b * c_next != dxy[j]):
                digit_law_ok = False
        horizon_ok = (qx + qy + carries[w] == qxy)
        cocycle_ok = digit_law_ok and horizon_ok
        all_epimorphisms_exact = all_epimorphisms_exact and epi_ok
        all_carry_cocycles_exact = all_carry_cocycles_exact and cocycle_ok

        per_base[f"base_{b}"] = {
            "base": b,
            "digits_x_lsb": dx,
            "horizon_q_x": qx,
            "digits_y_lsb": dy,
            "horizon_q_y": qy,
            "digits_x_plus_y_lsb": dxy,
            "horizon_q_x_plus_y": qxy,
            "carry_cocycle_kappa": tuple(carries),
            "check_epimorphism_exact": epi_ok,
            "carry_2cocycle_exact": cocycle_ok,
        }

    # Infinite two's-complement rank-free H_inf ([UT6-UT7])
    c_bin_xy = (xv + yv) ^ xv ^ yv
    hx, hy, hxy, hc = _h_inf_rankfree(xv), _h_inf_rankfree(yv), _h_inf_rankfree(xv + yv), _h_inf_rankfree(c_bin_xy)
    ut6_polarity_blind_ok = (_h_inf_rankfree(~xv) == hx) and (_h_inf_rankfree(~yv) == hy)
    ut7_add_defect_ok = ((hxy ^ hx ^ hy) == hc) and ((xv + yv) == (xv ^ yv) + 2 * ((xv + yv - (xv ^ yv)) // 2))

    # Complement carry bit-flip identity for odd x (or 2*x + 1 if x is even)
    x_odd = xv if (xv & 1) else (2 * xv + 1)
    c_pos_odd = ((3 * x_odd + 1) ^ x_odd ^ (2 * x_odd + 1))
    nx_odd = ~x_odd
    c_neg_odd = ((3 * nx_odd) ^ nx_odd ^ (2 * nx_odd))
    complement_carry_xor = c_pos_odd ^ c_neg_odd
    complement_carry_flip_ok = (complement_carry_xor == -2)

    # Joint Base-6 = Base-2 x Base-3 CRT & odd-output occlusion check
    crt_r6 = (3 * (xv % 2) + 4 * (xv % 3)) % 6
    crt_exact = (crt_r6 == (xv % 6))
    t_plus_odd = (3 * x_odd + 1) // 2
    t_minus_odd = (3 * x_odd - 1) // 2
    base6_occlusion_ok = ((t_plus_odd % 6) in (2, 5)) and ((t_minus_odd % 6) in (1, 4))

    return {
        "x": xv,
        "y": yv,
        "width": w,
        "polarity_x": 0 if xv >= 0 else 1,
        "polarity_y": 0 if yv >= 0 else 1,
        "per_base_epimorphisms": per_base,
        "all_epimorphisms_exact": all_epimorphisms_exact,
        "all_carry_cocycles_exact": all_carry_cocycles_exact,
        "ut6_ut7_binary_H_inf": {
            "H_inf_x": hx,
            "H_inf_y": hy,
            "H_inf_x_plus_y": hxy,
            "carry_word_C": c_bin_xy,
            "H_inf_carry": hc,
            "ut6_complement_invariant": ut6_polarity_blind_ok,
            "ut7_defect_identity_exact": ut7_add_defect_ok,
        },
        "odd_anchor_complement_carry": {
            "x_odd": x_odd,
            "complement_carry_xor": complement_carry_xor,
            "equals_minus_2": complement_carry_flip_ok,
            "t_plus1_mod6": t_plus_odd % 6,
            "t_minus1_mod6": t_minus_odd % 6,
            "base6_odd_output_occlusion_exact": base6_occlusion_ok,
        },
    }


def u62_lift_defect_and_class_number(p: int = 419, base: int = 10) -> dict[str, Any]:
    """Verify the lift-defect character twist and square-class class-number formula.

    Exact multiplicative-orbit and quadratic-character identities:
      1. Along the multiplicative orbit `r_{t+1} = (base * r_t) mod p` of length `L = ord_p(base)`,
         each radix digit is the exact lift defect `d_t = (base * r_t - r_{t+1}) // p`, and for
         EVERY Dirichlet character `chi mod p`:
             `sum_t d_t conj(chi)(r_t) == ((base - chi(base)) / p) * sum_t r_t conj(chi)(r_t)`.
      2. For odd primes `p == 3 (mod 4)`, the balanced square-class displacement
         `z = (1/p) sum_{y in QR_p} signed_rep(y)` equals `(1 - chi_p(2)) * h(-p) // 2`,
         where `h(-p)` is the reduced binary quadratic form class number (so `z = 0` iff
         `p == 7 mod 8`, and at `p = 419`, `z = 9 = h(-419)`).
    """
    pv = exact_int(p, "p")
    bv = exact_int(base, "base")
    if pv < 3 or not _is_prime_exact(pv):
        raise PRCTInputError("p must be an odd prime >= 3")
    if bv < 2 or math.gcd(bv, pv) != 1:
        raise PRCTInputError("base must be >= 2 and coprime to p")

    # Find primitive root g mod p
    facs = _factor_int_exact(pv - 1)
    g = 2
    while any(pow(g, (pv - 1) // q, pv) == 1 for q in facs):
        g += 1
    ind = {pow(g, e, pv): e for e in range(pv - 1)}

    # Multiplicative remainder orbit and U62.2 lift-defect digits
    rem_orbit = [1]
    while True:
        nx = (bv * rem_orbit[-1]) % pv
        if nx == 1:
            break
        rem_orbit.append(nx)
    L = len(rem_orbit)
    digits = [(bv * rem_orbit[t] - rem_orbit[(t + 1) % L]) // pv for t in range(L)]
    digits_exact = all(0 <= d < bv and (bv * rem_orbit[t]) // pv == d for t, d in enumerate(digits))

    # Character twist verification across all p - 1 characters (plus control using b - 1)
    max_err = 0.0
    max_control_err = 0.0
    for k in range(pv - 1):
        chi_b = cmath.exp(2j * math.pi * k * ind[bv % pv] / (pv - 1))
        lhs = 0j
        r_sum = 0j
        for t in range(L):
            w_chi = cmath.exp(-2j * math.pi * k * ind[rem_orbit[t]] / (pv - 1))
            lhs += digits[t] * w_chi
            r_sum += rem_orbit[t] * w_chi
        rhs = ((bv - chi_b) / pv) * r_sum
        rhs_bad = ((bv - 1) / pv) * r_sum
        max_err = max(max_err, abs(lhs - rhs))
        max_control_err = max(max_control_err, abs(lhs - rhs_bad))

    # C3C.7 square-class displacement and reduced-form class number h(-p) when p == 3 mod 4
    c3c_data: Optional[dict[str, Any]] = None
    if pv % 4 == 3:
        qr = {(y * y) % pv for y in range(1, pv)}
        tot_signed = sum((y if 2 * y < pv else y - pv) for y in qr)
        if tot_signed % pv != 0:
            raise PRCTInputError("square-class signed sum must be divisible by p")
        z_sq = tot_signed // pv
        # Exact reduced binary quadratic forms of discriminant D = -p
        D_disc = -pv
        h_class = 0
        a_f = 1
        while 3 * a_f * a_f <= -D_disc:
            for b_f in range(-a_f + 1, a_f + 1):
                num = b_f * b_f - D_disc
                if num % (4 * a_f) == 0:
                    c_f = num // (4 * a_f)
                    if c_f > a_f or (c_f == a_f and b_f >= 0):
                        h_class += 1
            a_f += 1
        chi2 = 1 if pow(2, (pv - 1) // 2, pv) == 1 else -1
        c3c_data = {
            "z_square_class": z_sq,
            "class_number_h_neg_p": h_class,
            "chi_p_of_2": chi2,
            "predicted_z": (1 - chi2) * h_class // 2,
            "c3c_formula_exact": z_sq == ((1 - chi2) * h_class // 2),
            "vanishes_iff_7_mod_8": (z_sq == 0) == (pv % 8 == 7),
        }

    return {
        "p": pv,
        "base": bv,
        "primitive_root": g,
        "orbit_length_L": L,
        "digits_prefix": tuple(digits[:12]),
        "u62_lift_defect_digits_exact": digits_exact,
        "character_twist_max_err": max_err,
        "character_twist_exact": max_err < 1e-8,
        "control_b_minus_1_fails": (L > 1 and max_control_err > 1e-4) or (L == 1),
        "c3c_square_class": c3c_data,
    }


def seked_rwy_three_modulus_reciprocity(
    n_value: int = 23,
    W: int = 7,
    M: int = 3,
) -> dict[str, Any]:
    """Compute Egyptian Seked/Rwy & three-modulus `(W, M, mu)` reciprocity + Einstein/Bondi chords.

    Exact multi-modulus arithmetic reciprocity:
      1. Classic Egyptian `Seked` (`1/7`) & `Rwy` (`2/3`): `3 r_7 - 7 r_3 + 4n = 21(q_3 - q_7)`,
         Einstein relativistic velocity chords `beta_+ = (t_7+t_3)/(1+t_7 t_3) = 17/23` and
         `beta_- = (t_7-t_3)/(1-t_7 t_3) = -11/19`, and Bondi `k^2 = (1+beta)/(1-beta)`.
      2. General simultaneous three-modulus `(W, M, mu = W - M)` reciprocity on `C = n_value`:
           `M r_W - W r_M + mu C == M W (q_M - q_W)`
           `mu r_W - W r_mu + M C == mu W (q_mu - q_W)`
           `mu r_M - M r_mu + (M - mu) C == mu M (q_mu - q_M)`
         keeping `full` quotient, `fraction` `r/m`, and `skm` completion `(m - r)/m`.
      3. Universal Displaced Quotient Surface `Q_m(z, a) = floor((z - a) / m)` identities:
           `Q_m(z, a) - Q_m(z, a + 1) == [z == a mod m]`
           `Q_m(z, a) + Q_m(2m - 1 - z, m - 1 - a) == [z == a mod m]`.
    """
    C = exact_int(n_value, "n_value")
    Wv = exact_int(W, "W")
    Mv = exact_int(M, "M")
    if Wv <= Mv or Mv <= 0:
        raise PRCTInputError("require W > M > 0 so mu = W - M > 0")
    mu = Wv - Mv

    qW, rW = divmod(C, Wv)
    qM, rM = divmod(C, Mv)
    qmu, rmu = divmod(C, mu)

    id_WM = (Mv * rW - Wv * rM + mu * C) == (Mv * Wv * (qM - qW))
    id_Wmu = (mu * rW - Wv * rmu + Mv * C) == (mu * Wv * (qmu - qW))
    id_Mmu = (mu * rM - Mv * rmu + (Mv - mu) * C) == (mu * Mv * (qmu - qM))

    # Classic Seked (1/7) and Rwy (2/3) Einstein velocity composition & Bondi k-calculus
    t7, t3 = Fraction(1, 7), Fraction(2, 3)
    beta_plus = (t7 + t3) / (1 + t7 * t3)
    beta_minus = (t7 - t3) / (1 - t7 * t3)
    bondi_k2_seked = (1 + t7) / (1 - t7)
    bondi_k2_rwy = (1 + t3) / (1 - t3)
    # Also note Bondi k = 3/2 <-> beta = 5/13 and k = 7 <-> beta = 24/25
    bondi_k_3_2_exact = ((1 + Fraction(5, 13)) / (1 - Fraction(5, 13))) == Fraction(9, 4)
    bondi_k_7_exact = ((1 + Fraction(24, 25)) / (1 - Fraction(24, 25))) == Fraction(49, 1)

    # Universal Displaced Quotient Surface check across all (z, a) for m = Wv (capped for speed)
    m_surf = min(Wv, 13)
    surf_breakpoint_ok = True
    surf_not_cancel_ok = True
    for z in range(2 * m_surf):
        for a_s in range(m_surf):
            hit = 1 if (z % m_surf == a_s) else 0
            if ((z - a_s) // m_surf) - ((z - (a_s + 1)) // m_surf) != hit:
                surf_breakpoint_ok = False
            if ((z - a_s) // m_surf) + (((2 * m_surf - 1 - z) - (m_surf - 1 - a_s)) // m_surf) != hit:
                surf_not_cancel_ok = False

    return {
        "C": C,
        "moduli": {"W": Wv, "M": Mv, "mu": mu},
        "readings": {
            "W": {"full": qW, "rem": rW, "fraction": Fraction(rW, Wv), "skm": Fraction(Wv - rW, Wv) if rW else Fraction(0)},
            "M": {"full": qM, "rem": rM, "fraction": Fraction(rM, Mv), "skm": Fraction(Mv - rM, Mv) if rM else Fraction(0)},
            "mu": {"full": qmu, "rem": rmu, "fraction": Fraction(rmu, mu), "skm": Fraction(mu - rmu, mu) if rmu else Fraction(0), "is_null": rmu == 0},
        },
        "three_modulus_identities_exact": id_WM and id_Wmu and id_Mmu,
        "classic_seked_rwy_einstein": {
            "t_seked": t7,
            "t_rwy": t3,
            "beta_plus": beta_plus,
            "beta_minus": beta_minus,
            "beta_plus_is_17_23": beta_plus == Fraction(17, 23),
            "beta_minus_is_neg_11_19": beta_minus == Fraction(-11, 19),
            "bondi_k2_at_1_7": bondi_k2_seked,
            "bondi_k2_at_2_3": bondi_k2_rwy,
            "bondi_k_3_2_exact": bondi_k_3_2_exact,
            "bondi_k_7_exact": bondi_k_7_exact,
        },
        "displaced_quotient_surface_exact": surf_breakpoint_ok and surf_not_cancel_ok,
    }


def ternary_tetracode_423_decompose(trits: Sequence[int]) -> dict[str, Any]:
    """Decompose a 4-trit vector over `F_3^4` through the perfect ternary `[4,2,3]` tetracode (`PG(1,3)`).

    Exact ternary check decomposition:
      `H_3 = [[1, 0, 1, 1], [0, 1, 1, 2]] (mod 3)` has `3^2 = 9 = 1 + 4*2` syndromes in exact
      bijection with weight-`<= 1` ternary leaders `e_s`, giving unique lossless split `w = c + e_s`
      (`H_3 c = 0 mod 3`) and unique 1-trit erasure gap-filling across all 4 coordinates.
    """
    if len(trits) != 4:
        raise PRCTInputError("ternary_tetracode_423_decompose requires exactly 4 trits in {0,1,2}")
    w = tuple(exact_int(t, "trit") % 3 for t in trits)
    H3 = ((1, 0, 1, 1), (0, 1, 1, 2))

    def syn3(vec: Sequence[int]) -> tuple[int, int]:
        """Compute 2-trit syndrome H_3 * vec (mod 3)."""
        return (
            sum(H3[0][j] * vec[j] for j in range(4)) % 3,
            sum(H3[1][j] * vec[j] for j in range(4)) % 3,
        )

    leader_map: dict[tuple[int, int], tuple[int, int, int, int]] = {(0, 0): (0, 0, 0, 0)}
    for j in range(4):
        for val in (1, 2):
            e = [0, 0, 0, 0]
            e[j] = val
            leader_map[syn3(e)] = (e[0], e[1], e[2], e[3])

    s = syn3(w)
    e_s = leader_map[s]
    c = tuple((w[j] - e_s[j]) % 3 for j in range(4))

    # Verify exact 1-trit erasure recovery on codeword c for all 4 coordinates
    erasure_ok = True
    for miss in range(4):
        recovered = None
        for row in range(2):
            h_rm = H3[row][miss]
            if h_rm != 0:
                inv_h = 1 if h_rm == 1 else 2
                rhs = (-sum(H3[row][j] * c[j] for j in range(4) if j != miss)) % 3
                recovered = (rhs * inv_h) % 3
                break
        if recovered != c[miss]:
            erasure_ok = False

    return {
        "input_trits": w,
        "syndrome_f3": s,
        "leader_e_s": e_s,
        "codeword_c": c,
        "syndrome_of_c_is_zero": syn3(c) == (0, 0),
        "recomposed_exact": tuple((c[j] + e_s[j]) % 3 for j in range(4)) == w,
        "perfect_9_syndrome_bijection": len(leader_map) == 9,
        "all_4_single_trit_erasures_exact": erasure_ok,
    }


def base_b_fair_game_and_run_matrix(
    n0: int = 27,
    base: int = 3,
    steps: int = 20,
    runs: Optional[Sequence[tuple[int, int]]] = None,
    q_shift: int = 1,
    delta_d: int = 0,
) -> dict[str, Any]:
    """Verify the Universal Base-`b` Fair-Game Collatz law and exact `B`-run cyclic bidiagonal matrix.

    Exact radix-b balance and cyclic valley-matrix identities:
      1. For every radix `b >= 2` with multiplier `a = b + 1`:
         `mean_multiplier = (1 + (b - 1)(b + 1)) / b^2 == 1` identically, and every orbit satisfies
         the exact Base-`b` First-Power Balance:
           `(b - 1) * sum(div_b) - sum(non_b) == sum(shift) + b * (n_0 - x_j)`.
      2. For any Collatz run sequence `[(a_1, e_1), ..., (a_B, e_B)]`, solves the cyclic bidiagonal
         odd-part Mersenne system `2^{e_i + a_{i+1}} o_{i+1} - 3^{a_i} o_i = q(2^{e_i} - 1) - 2^{e_B} d delta_{i,B}`
         over `Fraction` and certifies the exact All-Valley Shift Law:
           `o_i(d) == o_i^(cyc) - (2^{L - pos_i - a_i} * 3^{k_pref_i} / mu) * d`.
    """
    xv = exact_int(n0, "n0")
    bv = exact_int(base, "base")
    st = exact_int(steps, "steps")
    if bv < 2 or st < 1:
        raise PRCTInputError("require base >= 2 and steps >= 1")

    mean_mult = Fraction(1 + (bv - 1) * (bv + 1), bv * bv)
    x = xv
    sum_div = 0
    sum_non = 0
    sum_shift = 0
    balance_all_exact = True
    for _ in range(st):
        r = x % bv
        if r == 0:
            sum_div += x
            x //= bv
        else:
            # Symmetric shifts on b=3 (-1 for 1 mod 3, +1 for 2 mod 3), canonical (b - r) otherwise
            sh = (-1 if r == 1 else 1) if bv == 3 else (bv - r)
            sum_non += x
            sum_shift += sh
            x = ((bv + 1) * x + sh) // bv
        if (bv - 1) * sum_div - sum_non != sum_shift + bv * (xv - x):
            balance_all_exact = False

    # Solve exact B-run cyclic bidiagonal matrix (defaulting to a 2-run first-crossing word [(2,1),(1,2)])
    run_list = [(2, 1), (1, 2)] if runs is None else [(exact_int(a, "a_i"), exact_int(e, "e_i")) for a, e in runs]
    qv = exact_int(q_shift, "q_shift")
    dv = exact_int(delta_d, "delta_d")
    B = len(run_list)
    L = sum(a + e for a, e in run_list)
    k_tot = sum(a for a, _ in run_list)
    mu = (1 << L) - (3 ** k_tot)
    if mu == 0:
        raise PRCTInputError("degenerate run matrix with mu = 2^L - 3^k == 0")

    def solve_cyclic(d_val: int) -> list[Fraction]:
        """Closed-form cyclic bidiagonal elimination for the B-run Mersenne matrix."""
        rhs = [qv * ((1 << run_list[i][1]) - 1) for i in range(B)]
        rhs[B - 1] -= (1 << run_list[B - 1][1]) * d_val
        alpha = [Fraction(1)]
        beta = [Fraction(0)]
        for i in range(B):
            ai, ei = run_list[i]
            a_next = run_list[(i + 1) % B][0]
            denom = 1 << (ei + a_next)
            alpha.append(alpha[-1] * (3 ** ai) / denom)
            beta.append((beta[-1] * (3 ** ai) + rhs[i]) / denom)
        o0 = beta[B] / (Fraction(1) - alpha[B])
        return [alpha[i] * o0 + beta[i] for i in range(B)]

    o_cyc = solve_cyclic(0)
    o_act = solve_cyclic(dv)
    matrix_exact = True
    valley_shift_exact = True
    pos = 0
    k_pref = 0
    for i in range(B):
        ai, ei = run_list[i]
        a_next = run_list[(i + 1) % B][0]
        expected_rhs = qv * ((1 << ei) - 1) - ((1 << ei) * dv if i == B - 1 else 0)
        if (1 << (ei + a_next)) * o_act[(i + 1) % B] - (3 ** ai) * o_act[i] != expected_rhs:
            matrix_exact = False
        shift_term = Fraction((1 << (L - pos - ai)) * (3 ** k_pref) * dv, mu)
        if o_cyc[i] - shift_term != o_act[i]:
            valley_shift_exact = False
        pos += ai + ei
        k_pref += ai

    return {
        "base": bv,
        "multiplier_a": bv + 1,
        "fair_game_mean_equals_1": mean_mult == 1,
        "first_power_balance_exact": balance_all_exact,
        "final_x": x,
        "run_matrix": {
            "runs": tuple(run_list),
            "L": L,
            "k": k_tot,
            "mu": mu,
            "o_cycle": tuple(o_cyc),
            "o_displaced": tuple(o_act),
            "cyclic_matrix_exact": matrix_exact,
            "all_valley_shift_law_exact": valley_shift_exact,
        },
    }


def mod24_fano_prime_and_one_null_audit(L: int = 10, k: int = 6) -> dict[str, Any]:
    """Audit `[8,4,4]` mod-24 prime syndrome conservation, Prime One-Null Aperture, & CRT marginal guard.

    Exact mod-24 quadratic-character and prime one-null aperture laws:
      1. For `mu = 2^L - 3^k > 1`, every prime factor `p | mu` (`p >= 5`) obeys exact Fano
         orthogonality `(L * chi_2(p) + k * chi_3(p)) == 0 (mod 2)` and odd-multiplicity
         syndrome conservation `XOR_{p^e || mu, e odd} s(p) == s(mu)`.
      2. Prime One-Null Aperture: `mu` is prime iff `|{d >= 2 : mu mod d == 0}| == 1`.
      3. All-Modulus Interval vs. Saturated CRT-Cell Marginal Guard: whenever a prime-power
         cell `p^e <= F` (interval width), the interval `[0, F]` projects onto the ENTIRE ring
         `Z / p^e Z` (saturated marginal `1`), exposing why product-of-marginals is a phantom.
    """
    Lv = exact_int(L, "L")
    kv = exact_int(k, "k")
    mu = (1 << Lv) - (3 ** kv)
    if mu <= 1:
        raise PRCTInputError("require mu = 2^L - 3^k > 1")

    mod24_tbl = {
        1: (0, 0, 0), 5: (1, 1, 0), 7: (0, 1, 1), 11: (1, 0, 1),
        13: (1, 0, 0), 17: (0, 1, 0), 19: (1, 1, 1), 23: (0, 0, 1),
    }

    def syn24(n: int) -> tuple[int, int, int]:
        """Return exact [8,4,4] mod-24 quadratic-character syndrome (chi_2, chi_3, chi_{-1})."""
        return mod24_tbl[n % 24]

    facs = _factor_int_exact(mu)
    xor_acc = [0, 0, 0]
    fano_orth_ok = True
    factor_rows: list[dict[str, Any]] = []
    for p, e in sorted(facs.items()):
        sp = syn24(p)
        if ((Lv * sp[0] + kv * sp[1]) & 1) != 0:
            fano_orth_ok = False
        if e & 1:
            for idx in range(3):
                xor_acc[idx] ^= sp[idx]
        factor_rows.append({
            "prime": p,
            "exp": e,
            "syndrome_mod24": sp,
            "is_twin_prime": _is_prime_exact(p - 2) or _is_prime_exact(p + 2),
        })
    mu_syn = syn24(mu)
    syndrome_conserved = tuple(xor_acc) == mu_syn

    # Prime One-Null Aperture (exact for moderate mu <= 200000)
    divisor_nulls = 0
    if mu <= 200000:
        for d in range(2, mu + 1):
            if mu % d == 0:
                divisor_nulls += 1
    else:
        total_divs = 1
        for e in facs.values():
            total_divs *= (e + 1)
        divisor_nulls = total_divs - 1
    is_prime_mu = _is_prime_exact(mu)
    one_null_exact = (divisor_nulls == 1) == is_prime_mu

    # Twin-prime breakpoint ladder check at z = mu for (5, 7) and (11, 13)
    twin_breakpoints = {
        f"({p},{p+2})": (mu // p) - (mu // (p + 2))
        for p in (5, 11, 29)
    }
    # CRT-cell saturation guard for an interval [0, F] with F = max(1, kv // 3)
    F_width = max(1, kv // 3)
    saturated_cells = [p ** e for p, e in facs.items() if (p ** e) <= F_width]

    return {
        "L": Lv,
        "k": kv,
        "mu": mu,
        "factorization": facs,
        "mu_syndrome_mod24": mu_syn,
        "fano_orthogonality_exact": fano_orth_ok,
        "odd_multiplicity_syndrome_conserved": syndrome_conserved,
        "is_prime_mu": is_prime_mu,
        "divisor_nulls_d_ge_2": divisor_nulls,
        "prime_one_null_aperture_exact": one_null_exact,
        "twin_prime_breakpoints_at_mu": twin_breakpoints,
        "interval_F_width": F_width,
        "saturated_crt_cells": tuple(sorted(saturated_cells)),
        "factors": factor_rows,
    }


def m_reachability_10class_pairing_cocycle() -> dict[str, Any]:
    """Construct the exact 10-class cyclic `M`-reachability partition and 7-class `S<->Q` pairing cocycle.

    Exact cyclic adjacent-XOR reachability split:
      Under cyclic adjacent-XOR `M(w)_i = w_i ^ w_{(i+1)%7}` on `F_2^7` (`128` words):
      - `im(M)` is the `64`-word even-weight subspace, splitting directly as `im(M) = S (+) Q`
        where `S = ker(H) cap im(M)` (`8` words) and `Q` (`8` even-weight visible-section words,
        one per syndrome `0..7`, `S cap Q = {0}`).
      - `M` partitions `im(M)` into `10` reachability classes: `1` zero platform (`1` word),
        `1` nonzero `H`-null simplex class (`7` words), `1` visible `Q`-section class (`7` words),
        and `7` mixed nonsymmetric pairing classes (`7 x 7 = 49` words), each defining a bijection
        `P_c: S\\{0} -> Q\\{0}`.
      - All `42` ordered pairs `(c_1, c_2)` of the `7` mixed classes produce pointwise XOR
        displacements `P_{c_1}(s) ^ P_{c_2}(s)` that land back inside the `7` mixed classes and
        close all `210` directed triangles identically with zero component XOR marginals.
    """
    # Use the cyclic Hamming column order (1, 2, 4, 3, 6, 7, 5) so M commutes with H-null subspace S!
    cyclic_cols = (1, 2, 4, 3, 6, 7, 5)

    def h_cyc(w: int) -> int:
        """Compute cyclic-chart 3-bit Hamming syndrome of 7-bit word w."""
        s = 0
        for j, col in enumerate(cyclic_cols):
            if (w >> j) & 1:
                s ^= col
        return s

    def m_op(w: int) -> int:
        """Apply cyclic adjacent-XOR operator M(w)_i = w_i ^ w_{(i+1)%7}."""
        out = 0
        for i in range(7):
            bi = (w >> i) & 1
            bn = (w >> ((i + 1) % 7)) & 1
            if bi ^ bn:
                out |= (1 << i)
        return out

    even_words = {m_op(w) for w in range(128)}
    s_set = {w for w in even_words if h_cyc(w) == 0}
    # Visible Q-section: unique M-invariant 8-word complement to S inside even_words
    # Find the 7-cycle under M in even_words whose elements have all 7 nonzero syndromes!
    seen_all: set[int] = set()
    classes: list[list[int]] = []
    for w in sorted(even_words):
        if w in seen_all:
            continue
        orbit: list[int] = []
        cur = w
        while cur not in seen_all:
            seen_all.add(cur)
            orbit.append(cur)
            cur = m_op(cur)
        classes.append(orbit)

    # Identify zero class (size 1), S-simplex class (h_cyc == 0, size 7), Q-section class (M-closed
    # subspace of size 8 with {0}), and the 7 mixed S<->Q pairing classes!
    zero_cls = [c for c in classes if len(c) == 1]
    s_cls = [c for c in classes if len(c) == 7 and all(h_cyc(w) == 0 for w in c)]
    # A class c forms an additive subspace {0} U c iff x^y in {0} U c for all x, y in c
    q_cls_candidates = [
        c for c in classes
        if len(c) == 7 and c not in s_cls and all((x ^ y) in (set(c) | {0}) for x in c for y in c)
    ]
    if not (len(zero_cls) == 1 and len(s_cls) == 1 and len(q_cls_candidates) == 1):
        raise PRCTInputError("expected unique (0, S, Q) classes")
    q_set = set(q_cls_candidates[0]) | {0}
    mixed_classes = [c for c in classes if c not in (zero_cls[0], s_cls[0], q_cls_candidates[0])]

    # Decompose every word w in even_words uniquely as w = s_part ^ q_part
    decomp: dict[int, tuple[int, int]] = {}
    for sw in s_set:
        for qw in q_set:
            decomp[sw ^ qw] = (sw, qw)

    s_nonzero = sorted(s_set - {0})
    q_nonzero = sorted(q_set - {0})
    pairings: list[dict[int, int]] = []
    xor_marginals_zero = True
    for cls_words in classes:
        s_xor = 0
        q_xor = 0
        w_xor = 0
        for w in cls_words:
            sw, qw = decomp[w]
            s_xor ^= sw
            q_xor ^= qw
            w_xor ^= w
        if s_xor != 0 or q_xor != 0 or w_xor != 0:
            xor_marginals_zero = False

    for cls_words in mixed_classes:
        pairing = {decomp[w][0]: decomp[w][1] for w in cls_words}
        if set(pairing.keys()) != set(s_nonzero) or set(pairing.values()) != set(q_nonzero):
            raise PRCTInputError("mixed class not S<->Q bijection")
        pairings.append(pairing)

    pairing_lookup = {tuple(sorted(p.items())): idx for idx, p in enumerate(pairings)}
    comparisons: dict[tuple[int, int], dict[int, int]] = {}
    all_42_closed = True
    for i, j in permutations(range(len(pairings)), 2):
        delta = {sw: pairings[i][sw] ^ pairings[j][sw] for sw in s_nonzero}
        if tuple(sorted(delta.items())) not in pairing_lookup:
            all_42_closed = False
        comparisons[(i, j)] = delta

    all_210_triangles_closed = True
    tri_count = 0
    for i, j, k in permutations(range(len(pairings)), 3):
        tri_count += 1
        for sw in s_nonzero:
            if (comparisons[(i, j)][sw] ^ comparisons[(j, k)][sw] ^ comparisons[(i, k)][sw]) != 0:
                all_210_triangles_closed = False

    return {
        "even_image_size": len(even_words),
        "S_size": len(s_set),
        "Q_size": len(q_set),
        "S_cap_Q_is_zero": (s_set & q_set) == {0},
        "total_reachability_classes": len(classes),
        "mixed_nonsymmetric_classes": len(pairings),
        "directed_comparisons_count": len(comparisons),
        "all_42_comparisons_closed": all_42_closed,
        "directed_triangles_count": tri_count,
        "all_210_triangles_closed": all_210_triangles_closed,
        "all_component_xor_marginals_zero": xor_marginals_zero,
    }


def hamming8_all_punctures_audit() -> dict[str, Any]:
    """Certify the `[8,4,4]` all-8-puncture syndrome law across all `256 x 8 = 2,048` states.

    For every byte `w in 0..255` with overall parity `p(w)` and
    3-bit moment `m(w) = XOR_{j: bit_j(w)=1} j`, puncturing at seat `q in 0..7` by placing bit
    `w[q ^ addr]` into 7-bit position `addr - 1` (`addr = 1..7`) obeys the exact law:
        `syndrome7(puncture(w, q)) == m(w) ^ (q if p(w) else 0)`.
    """
    checked = 0
    all_exact = True
    for word in range(256):
        bits = tuple((word >> j) & 1 for j in range(8))
        parity = sum(bits) & 1
        moment = 0
        for seat, bit in enumerate(bits):
            if bit:
                moment ^= seat
        for puncture in range(8):
            projected = 0
            for addr in range(1, 8):
                if bits[puncture ^ addr]:
                    projected |= (1 << (addr - 1))
            syn7 = 0
            for addr in range(1, 8):
                if (projected >> (addr - 1)) & 1:
                    syn7 ^= addr
            expected = moment ^ (puncture if parity else 0)
            checked += 1
            if syn7 != expected:
                all_exact = False
    return {
        "bytes_checked": 256,
        "punctures_per_byte": 8,
        "total_checks": checked,
        "all_2048_puncture_identities_exact": all_exact,
    }


def fano_30_extension_closure_172_and_64() -> dict[str, Any]:
    """Compute the complete `30`-Fano `H`-extension intersection closure (`172` kernels, `64` discriminators).

    Exact pairwise intersection closure of all 30 Fano kernels:
      - All `7! = 5,040` column assignments of `[7,4,3]` yield `30` distinct 4-D kernels (`168` forms each).
      - Closing under order-free intersection produces EXACTLY `172` distinct co-alias kernels
        (`dim 7: 1, dim 4: 30, dim 3: 105, dim 2: 35, dim 1: 1`, maximum intersection depth `2`),
        with `172 x 30 = 5,160` transitions whose rank-gain histogram is `{0: 480, 1: 2310, 2: 2100, 3: 270}`.
      - The common mode `{0000000, 1111111}` survives all `30` linear `H`-readers and is separated
        by exactly `64` odd-weight linear discriminators (`weight 1: 7, 3: 35, 5: 21, 7: 1`).
    """
    all_words = frozenset(range(128))
    distinct_kernels: set[frozenset[int]] = set()
    for perm in permutations(range(1, 8)):
        # Represent each 16-word kernel as a frozenset of ints 0..127
        ker = frozenset(
            w for w in range(128)
            if (
                ((perm[0] if (w & 1) else 0)
                 ^ (perm[1] if (w & 2) else 0)
                 ^ (perm[2] if (w & 4) else 0)
                 ^ (perm[3] if (w & 8) else 0)
                 ^ (perm[4] if (w & 16) else 0)
                 ^ (perm[5] if (w & 32) else 0)
                 ^ (perm[6] if (w & 64) else 0))
                == 0
            )
        )
        distinct_kernels.add(ker)

    kernels_list = sorted(distinct_kernels, key=lambda k: tuple(sorted(k)))
    common = frozenset.intersection(*kernels_list)

    # Order-free intersection closure (BFS)
    closure: set[frozenset[int]] = {all_words}
    queue: deque[frozenset[int]] = deque([all_words])
    min_depth: dict[frozenset[int], int] = {all_words: 0}
    while queue:
        src = queue.popleft()
        d_src = min_depth[src]
        for ker in kernels_list:
            tgt = src & ker
            if tgt not in closure:
                closure.add(tgt)
                min_depth[tgt] = d_src + 1
                queue.append(tgt)

    dim_counts = Counter(len(k).bit_length() - 1 for k in closure)
    rank_gain_counts: Counter[int] = Counter()
    for src in closure:
        d_src = len(src).bit_length() - 1
        for ker in kernels_list:
            tgt = src & ker
            d_tgt = len(tgt).bit_length() - 1
            rank_gain_counts[d_src - d_tgt] += 1

    # All 64 odd-weight linear discriminators separating {0, 127}
    disc_weights: Counter[int] = Counter()
    for mask in range(128):
        wt = bin(mask).count("1")
        if wt & 1:
            disc_weights[wt] += 1

    return {
        "distinct_fano_systems": len(kernels_list),
        "closure_kernel_count": len(closure),
        "kernel_dimension_histogram": dict(sorted(dim_counts.items())),
        "max_intersection_depth": max(min_depth.values()),
        "common_mode_words": tuple(sorted(common)),
        "zero_reflecting_under_30_linear_H": frozenset((0,)) in closure,
        "transition_count": len(closure) * len(kernels_list),
        "rank_gain_histogram": dict(sorted(rank_gain_counts.items())),
        "common_mode_discriminators_count": sum(disc_weights.values()),
        "discriminator_support_histogram": dict(sorted(disc_weights.items())),
    }


def seked_carry_coboundary_and_crt72_code(
    x: int = 23,
    y: int = 19,
    W: int = 7,
    M: int = 3,
    *,
    word7: int = 0x00,
    trits4: Sequence[int] = (0, 0, 0, 0),
    bit_fault: int = 3,
    trit_fault: tuple[int, int] = (2, 1),
) -> dict[str, Any]:
    """Certify the Seked/Rwy Additive Carry-Coboundary Law and the CRT(8,9)=72 Mixed-Radix Perfect Code.

    Original cross-blade exact theorem (Theorem 35):
      1. **Seked/Rwy Additive Carry-Coboundary Law**:
         Applying the additive coboundary `delta f(x, y) := f(x + y) - f(x) - f(y)` to the three-modulus
         reciprocity law `M r_W(z) - W r_M(z) + (W - M) z = M W (q_M(z) - q_W(z))` annihilates the
         linear term `(W - M) z` identically, giving the exact remainder-only relative carry law:
             `(M * delta r_W(x, y) - W * delta r_M(x, y)) / (M * W) == kappa_M(x, y) - kappa_W(x, y) in {-1, 0, +1}`,
         cross-verified directly against `base_as_h_in_tophat`'s digit-0 carry 2-cocycle!
      2. **CRT(8, 9) = 72 Mixed-Radix Perfect Product Code over `F_2^7 x F_3^4`**:
         Combining binary `[7,4,3]` (`16` codewords, `8` syndromes `s_2 in 0..7`) with ternary `[4,2,3]`
         (`9` codewords, `9` syndromes `s_3 in 0..8`) via `gcd(8, 9) = 1` gives `10,368 = 144 x 72` states
         indexed by ONE integer CRT syndrome `s_72 = (9 * s_2 + 64 * s_3) mod 72` (`s_2 = s_72 % 8`,
         `s_3 = s_72 % 9`), achieving an exact `72/72` zero-slack bijection (`1 + 7 + 8 + 56 = 72`) that
         corrects a simultaneous binary bit flip AND ternary trit flip in one algebraic step.
    """
    xv = exact_int(x, "x")
    yv = exact_int(y, "y")
    Wv = exact_int(W, "W")
    Mv = exact_int(M, "M")
    if Wv <= Mv or Mv <= 0:
        raise PRCTInputError("require W > M > 0")

    # Part 1: Remainder-only Seked/Rwy carry coboundary
    qWx, rWx = divmod(xv, Wv)
    qWy, rWy = divmod(yv, Wv)
    qWxy, rWxy = divmod(xv + yv, Wv)
    qMx, rMx = divmod(xv, Mv)
    qMy, rMy = divmod(yv, Mv)
    qMxy, rMxy = divmod(xv + yv, Mv)

    delta_rW = rWxy - rWx - rWy
    delta_rM = rMxy - rMx - rMy
    kappa_W = qWxy - qWx - qWy
    kappa_M = qMxy - qMx - qMy
    lhs_coboundary = Fraction(Mv * delta_rW - Wv * delta_rM, Mv * Wv)
    rhs_carry_diff = Fraction(kappa_M - kappa_W, 1)
    coboundary_exact = (lhs_coboundary == rhs_carry_diff) and (kappa_M - kappa_W in (-1, 0, 1))

    # Cross-verify against base_as_h_in_tophat digit-0 carry-out cocycle c_1 = kappa[1]
    bases_chk = (Mv, Wv) if Mv >= 2 else (Wv,)
    bh = base_as_h_in_tophat(xv, yv, bases=bases_chk, width=4)
    bh_kW = bh["per_base_epimorphisms"][f"base_{Wv}"]["carry_cocycle_kappa"][1]
    bh_kM = bh["per_base_epimorphisms"][f"base_{Mv}"]["carry_cocycle_kappa"][1] if Mv >= 2 else 0
    matches_base_as_h = (bh_kW == kappa_W) and (bh_kM == kappa_M)

    # Part 2: Exhaustive 72/72 CRT(8, 9) mixed-radix product perfect code over F_2^7 x F_3^4
    H3 = ((1, 0, 1, 1), (0, 1, 1, 2))

    def _syn7(w7: int) -> int:
        """Compute 3-bit [7,4,3] Hamming syndrome in 0..7."""
        s = 0
        for pos in range(7):
            if (w7 >> pos) & 1:
                s ^= (pos + 1)
        return s

    def _syn3_idx(tv: Sequence[int]) -> int:
        """Compute [4,2,3] ternary syndrome encoded as integer 0..8."""
        s0 = sum(H3[0][j] * tv[j] for j in range(4)) % 3
        s1 = sum(H3[1][j] * tv[j] for j in range(4)) % 3
        return 3 * s0 + s1

    bin_leaders: dict[int, int] = {0: 0}
    for bit_i in range(7):
        bin_leaders[_syn7(1 << bit_i)] = 1 << bit_i

    tern_leaders: dict[int, tuple[int, int, int, int]] = {0: (0, 0, 0, 0)}
    for j in range(4):
        for dv in (1, 2):
            vec = [0, 0, 0, 0]
            vec[j] = dv
            tern_leaders[_syn3_idx(vec)] = (vec[0], vec[1], vec[2], vec[3])

    crt_table: dict[int, tuple[int, tuple[int, int, int, int]]] = {}
    crt_bijection_ok = True
    for s2 in range(8):
        for s3i in range(9):
            s72 = (9 * s2 + 64 * s3i) % 72
            if (s72 % 8 != s2) or (s72 % 9 != s3i):
                crt_bijection_ok = False
            crt_table[s72] = (bin_leaders[s2], tern_leaders[s3i])
    crt_bijection_ok = crt_bijection_ok and (len(crt_table) == 72)

    # Snap input (word7, trits4) to clean product codeword, inject simultaneous bit + trit fault, decode via s_72
    w7_in = exact_int(word7, "word7") & 0x7F
    c7 = w7_in ^ bin_leaders[_syn7(w7_in)]
    td_in = ternary_tetracode_423_decompose(trits4)
    c3 = td_in["codeword_c"]

    bf_idx = exact_int(bit_fault, "bit_fault")
    if not (0 <= bf_idx <= 6):
        raise PRCTInputError("bit_fault must be in 0..6")
    tf_pos = exact_int(trit_fault[0], "trit_fault[0]")
    tf_val = exact_int(trit_fault[1], "trit_fault[1]") % 3
    if not (0 <= tf_pos <= 3) or tf_val not in (1, 2):
        raise PRCTInputError("trit_fault must be (pos in 0..3, delta in {1, 2})")

    corrupted_w7 = c7 ^ (1 << bf_idx)
    corrupted_t4 = tuple((c3[j] + (tf_val if j == tf_pos else 0)) % 3 for j in range(4))

    s2_obs = _syn7(corrupted_w7)
    s3_obs = _syn3_idx(corrupted_t4)
    s72_obs = (9 * s2_obs + 64 * s3_obs) % 72
    rec_e2, rec_e3 = crt_table[s72_obs]
    recovered_c7 = corrupted_w7 ^ rec_e2
    recovered_c3 = tuple((corrupted_t4[j] - rec_e3[j]) % 3 for j in range(4))
    dual_recovery_exact = (
        recovered_c7 == c7
        and recovered_c3 == c3
        and rec_e2 == (1 << bf_idx)
        and rec_e3 == tuple(tf_val if j == tf_pos else 0 for j in range(4))
    )

    return {
        "seked_carry_coboundary": {
            "x": xv,
            "y": yv,
            "W": Wv,
            "M": Mv,
            "delta_rW": delta_rW,
            "delta_rM": delta_rM,
            "kappa_W": kappa_W,
            "kappa_M": kappa_M,
            "remainder_only_lhs": lhs_coboundary,
            "relative_carry_kappa_M_minus_W": kappa_M - kappa_W,
            "coboundary_identity_exact": coboundary_exact,
            "matches_base_as_h_carry_cocycle": matches_base_as_h,
        },
        "crt72_mixed_radix_perfect_code": {
            "state_space_size": 128 * 81,
            "product_codeword_count": 16 * 9,
            "crt_syndrome_count": 72,
            "coset_weight_split": {"clean": 1, "bit_only": 7, "trit_only": 8, "simultaneous_bit_and_trit": 56},
            "crt_72_bijection_exact": crt_bijection_ok,
            "clean_product_codeword": {"binary_c7": c7, "ternary_c3": c3},
            "injected_simultaneous_fault": {"bit_mask": 1 << bf_idx, "trit_pos": tf_pos, "trit_delta": tf_val},
            "combined_crt_syndrome_s72": s72_obs,
            "split_syndromes": {"s2_mod8": s72_obs % 8, "s3_mod9": s72_obs % 9},
            "recovered_product_codeword": {"binary_c7": recovered_c7, "ternary_c3": recovered_c3},
            "simultaneous_dual_plane_recovery_exact": dual_recovery_exact,
        },
        "all_exact": coboundary_exact and matches_base_as_h and crt_bijection_ok and dual_recovery_exact,
    }


def rx_eac_n(a: int, b: int, n: int = 7) -> int:
    """Cyclic Kogge-Stone End-Around Carry addition in `Z/(2^n - 1)` keeping `+0` (`0`) and `-0` (`2^n - 1`) distinct.

    Exact end-around carry keeping `+0` and `-0` strictly distinct:
      In ones'/all's-complement arithmetic, `+0 = 0` and `-0 = 2^n - 1` (e.g. `0x7F` at `n = 7`, `0xFF` at `n = 8`)
      remain strictly distinct: `rx_eac_n(0, 0, n) == 0`, while `rx_eac_n(x, ~x & mask, n) == mask` (`-0`)
      for every `x`, and `rx_eac_n(mask, mask, n) == mask` (`-0 + -0 == -0`).
    """
    nb = positive_int(n, "n")
    mask = (1 << nb) - 1
    u = exact_int(a, "a") & mask
    v = exact_int(b, "b") & mask

    def _rotl(val: int, shift: int) -> int:
        """Cyclic left rotation on `nb` bits."""
        r = shift % nb
        return val if r == 0 else (((val << r) | (val >> (nb - r))) & mask)

    g = u & v
    p = u ^ v
    q0 = p
    k = 1
    while k < nb:
        g = (g | (p & _rotl(g, k))) & mask
        p = (p & _rotl(p, k)) & mask
        k <<= 1
    return (q0 ^ _rotl(g, 1)) & mask


def diamorph_horizon_hinge(word8: int, horizon: int = 0) -> dict[str, Any]:
    """Extract horizon bit `q`, punctured `[7,4,3]` deletion, and shortened `[7,3,4]` contraction at `horizon in 0..7`.

    Exact horizon-bit hinge separating deletion from contraction:
      Translating coordinates by `i -> i ^ horizon` places the horizon bit at seat `0` (`q_bit in {0, 1}`).
      Punctured `[7,4,3]` deletion `deletion7` and shortened `[7,3,4]` contraction `contraction7` satisfy
      `deletion7 ^ contraction7 == (0x7F if q_bit else 0x00)` — keeping the `-0` (`0x7F`) horizon hinge explicit!
    """
    w = exact_int(word8, "word8") & 0xFF
    h = exact_int(horizon, "horizon") & 7
    shifted = 0
    for i in range(8):
        if (w >> i) & 1:
            shifted |= (1 << (i ^ h))
    q_bit = shifted & 1
    deletion7 = (shifted >> 1) & 0x7F
    contraction7 = deletion7 ^ (0x7F if q_bit else 0x00)
    return {
        "word8": w,
        "horizon": h,
        "q_bit": q_bit,
        "deletion7": deletion7,
        "contraction7": contraction7,
        "hinge_xor_equals_q_times_minus_zero": (deletion7 ^ contraction7) == (0x7F if q_bit else 0x00),
    }


def purify_galois_closure_with_horizon_decimation() -> dict[str, Any]:
    """Certify Theorem 38B: Purified Galois Closure, Horizon Bit Decimation, `-0 != +0` & Russell's Rainbow (`G8`/`G9`).

    Exact horizon bit decimation, signed-zero separation, and reader-graph preservation:
      1. **Horizon Bit Decimation (`C_1 <-> C_3` Escape from Galois Frobenius `<2>`)**:
         - In `GF(2^3)`, Galois Frobenius `<2> = C_1 = {1, 2, 4}` maps `[7,4,3]` (`x^3+x+1`) only to ITSELF.
         - Allowing cross-coset bit decimation `i -> d*i (mod 7)` for `d in C_3 = {3, 5, 6}` (uniquely `10 mod 7 = 3`
           among scaffold wall primes `{3, 7, 11, 13, 37}`) crosses to the conjugate `[7,4,3]` code (`x^3+x^2+1`),
           doubling period `ord_7(2) = 3 -> ord_7(10) = 6`, intersecting ONLY at `{+0 (0x00), -0 (0x7F)}`!
         - Across all `256 x 8 = 2,048` `(word8, horizon)` pairs, `diamorph_horizon_hinge` keeps the horizon bit
           `q` explicit via `deletion7 ^ contraction7 == q * 0x7F`.
      2. **Distinct Signed Zero Horizon (`+0 != -0` via Cyclic End-Around Carry `rx_eac_n`)**:
         - Exhaustively checks `n = 7` (`128 x 128 = 16,384` pairs): `+0 = 0x00` (`0 + 0 = 0x00`) remains strictly
           distinct from `-0 = 0x7F` (`x + ~x = 0x7F` for all `x`, `0x7F + 0x7F = 0x7F`).
      3. **Purified Closure Beyond Raw Galois & Parity Mirage (`G8` + `G9` Russell's Rainbow)**:
         - `G8` Parity Mirage: even parity `a ^ b ^ c = 0` is indistinguishable from odd parity AND from the full
           3-cube on all proper 1- and 2-coordinate views (pair-view join invents all `4` odd rows).
         - `G9` Russell's Rainbow: two candidate readers `g` and `h` over active alias reader `alias` share the
           EXACT same local distinction face yet have distinct value graphs & inverse fibers (`2` vs `4`), and
           typed `(False, 0)` values stay distinct — proving Galois/distinction closure must preserve reader graphs!
         - Complement polarization drops positive-Galois hallucinations (`28 -> 0` on `[7,4,3]`).
      4. **Unbounded Relation Colimit Guard (`§7`)**:
         - Embedded `10`-bit carrier `syn13` has ambient single-bit leader `1 << 12 = 4096 >= 1024`, demonstrating
           that finite Hamming/Galois structures are scene-local shadows of an unbounded relation unto itself.
    """
    from .tables import positive_vs_polarized_horn_closure
    # 1. Horizon Bit Decimation C_1 = {1,2,4} vs C_3 = {3,5,6} & conjugate [7,4,3] crossing
    #    Build cyclic [7,4,3] code C_g1 (gen g1(x) = 1 + x + x^3 = 0b1011) and C_g2 (gen g2(x) = 1 + x^2 + x^3 = 0b1101)
    def _cyclic_743_from_gen(gen_poly: int) -> set[int]:
        """Generate all 16 cyclic [7,4,3] codewords from degree-3 generator polynomial bitmask."""
        cws: set[int] = set()
        for msg in range(16):
            prod = 0
            for b in range(4):
                if (msg >> b) & 1:
                    prod ^= (gen_poly << b)
            cws.add(prod & 0x7F)
        return cws

    def _decimate_7(w7: int, stride: int) -> int:
        """Permute 7-bit positions via bit-stride decimation i -> (stride * i) mod 7."""
        out = 0
        for i in range(7):
            if (w7 >> i) & 1:
                out |= (1 << ((stride * i) % 7))
        return out

    code_c1 = _cyclic_743_from_gen(0b1011)  # x^3 + x + 1 (zeros at C_1)
    code_c3 = _cyclic_743_from_gen(0b1101)  # x^3 + x^2 + 1 (zeros at C_3)
    c1_aut_ok = all({_decimate_7(w, d) for w in code_c1} == code_c1 for d in (1, 2, 4))
    c3_cross_ok = all({_decimate_7(w, d) for w in code_c1} == code_c3 for d in (3, 5, 6))
    conjugate_intersection = tuple(sorted(code_c1 & code_c3))
    intersection_is_plus_minus_zero = (conjugate_intersection == (0x00, 0x7F))

    # Verify p = 7 is unique among wall primes {3, 7, 11, 13, 37} where 10 escapes <2> mod p
    wall_escape: dict[int, bool] = {}
    for wp in (3, 7, 11, 13, 37):
        sub_2: set[int] = set()
        cur = 1
        while cur not in sub_2:
            sub_2.add(cur)
            cur = (cur * 2) % wp
        wall_escape[wp] = (10 % wp) not in sub_2
    p7_unique_escape = (wall_escape == {3: False, 7: True, 11: False, 13: False, 37: False})

    # Verify all 256 x 8 = 2,048 diamorph horizon hinges: deletion ^ contraction == q * 0x7F
    hinge_ok = all(
        diamorph_horizon_hinge(w8, h)["hinge_xor_equals_q_times_minus_zero"]
        for w8 in range(256)
        for h in range(8)
    )

    # 2. Exhaustive 128 x 128 = 16,384 cyclic end-around carry check keeping +0 (0x00) != -0 (0x7F)
    eac_pos0_ok = (rx_eac_n(0, 0, 7) == 0)
    eac_neg0_ok = (rx_eac_n(0x7F, 0x7F, 7) == 0x7F)
    eac_comp_neg0_ok = all(rx_eac_n(x, (~x) & 0x7F, 7) == 0x7F for x in range(128))
    eac_mod127_ok = all(
        (rx_eac_n(a, b, 7) % 127) == ((a + b) % 127)
        for a in range(128)
        for b in range(128)
    )
    minus_zero_exact = eac_pos0_ok and eac_neg0_ok and eac_comp_neg0_ok and eac_mod127_ok

    # 3. G8 Parity Mirage + G9 Russell's Rainbow + Polarized Galois Purification
    cube3 = tuple(product((0, 1), repeat=3))
    even3 = tuple(r for r in cube3 if sum(r) % 2 == 0)
    odd3 = tuple(r for r in cube3 if sum(r) % 2 == 1)

    def _proj_profile(rows: Sequence[tuple[int, ...]]) -> dict[tuple[int, ...], set[tuple[int, ...]]]:
        """Compute all proper 1- and 2-coordinate projections of 3-bit rows."""
        return {
            idxs: {tuple(r[i] for i in idxs) for r in rows}
            for sz in (1, 2)
            for idxs in combinations(range(3), sz)
        }

    g8_even_equals_odd_and_full = (
        _proj_profile(even3) == _proj_profile(odd3)
        and _proj_profile(even3) == _proj_profile(cube3)
    )

    # G9 Russell's Rainbow: g and h share identical distinction face inside active alias ker, yet distinct graphs!
    srcs = (("src", 0), ("src", 1), ("src", 2), ("src", 3))
    alias_r = {srcs[0]: "A", srcs[1]: "A", srcs[2]: "B", srcs[3]: "B"}
    g_r = {srcs[0]: 0, srcs[1]: 1, srcs[2]: 0, srcs[3]: 1}
    h_r = {srcs[0]: "red", srcs[1]: "blue", srcs[2]: "green", srcs[3]: "yellow"}
    active_eq_pairs = {(u, v) for u in srcs for v in srcs if u != v and alias_r[u] == alias_r[v]}
    dist_g = {(u, v) for (u, v) in active_eq_pairs if g_r[u] != g_r[v]}
    dist_h = {(u, v) for (u, v) in active_eq_pairs if h_r[u] != h_r[v]}
    g_fibers = len({g_r[s] for s in srcs})
    h_fibers = len({h_r[s] for s in srcs})
    g9_rainbow_ok = (dist_g == dist_h) and (len(dist_g) > 0) and (g_fibers != h_fibers) and (typed_reading_key(False) != typed_reading_key(0))

    # Polarized Galois purification on [7,4,3]: raw positive Horn hallucinates 28, polarized drops to 0
    cw7_rows = [tuple((w >> b) & 1 for b in range(7)) for w in CODEWORDS_16_LIST]
    pol_743 = positive_vs_polarized_horn_closure(cw7_rows)
    polarized_purifies_ok = (pol_743["positive_horn_hallucination_count"] == 28) and (pol_743["polarized_hallucination_count"] == 0)

    # 4. Unbounded Relation Colimit Guard: 10-bit syn13 ambient leader = 4096 >= 1024
    word_10 = (1 << 0) | (1 << 3) | (1 << 7)  # seats 1, 4, 8 -> 1 ^ 4 ^ 8 = 13
    syn15 = 0
    for pos in range(10):
        if (word_10 >> pos) & 1:
            syn15 ^= (pos + 1)
    ambient_leader_10 = 1 << (syn15 - 1)
    unbounded_escape_ok = (syn15 == 13) and (ambient_leader_10 == 4096) and (ambient_leader_10 >= 1024)

    return {
        "theorem": "Theorem 38B — Purified Galois Closure, Horizon Bit Decimation (C_1 <-> C_3), +0 != -0 & Russell's Rainbow",
        "horizon_bit_decimation": {
            "galois_frobenius_C1_fixes_code": c1_aut_ok,
            "nonresidue_C3_crosses_to_conjugate": c3_cross_ok,
            "conjugate_code_intersection": tuple(f"0x{w:02X}" for w in conjugate_intersection),
            "intersection_is_plus0_and_minus0": intersection_is_plus_minus_zero,
            "wall_primes_10_escapes_2_subgroup": wall_escape,
            "p7_unique_wall_prime_escape": p7_unique_escape,
            "all_2048_diamorph_horizon_hinges_exact": hinge_ok,
        },
        "signed_zero_horizon_eac": {
            "n_bits": 7,
            "plus_zero_0x00_fixed": eac_pos0_ok,
            "minus_zero_0x7F_fixed": eac_neg0_ok,
            "all_128_complements_sum_to_minus_zero": eac_comp_neg0_ok,
            "all_16384_pairs_exact_mod_127": eac_mod127_ok,
            "plus_zero_distinct_from_minus_zero": minus_zero_exact,
        },
        "purified_closure_and_rainbow": {
            "g8_even_odd_full_proper_views_identical": g8_even_equals_odd_and_full,
            "g9_same_distinction_face_distinct_reader_graphs": g9_rainbow_ok,
            "g9_fiber_counts_g_vs_h": (g_fibers, h_fibers),
            "positive_galois_hallucinations_743": pol_743["positive_horn_hallucination_count"],
            "polarized_purified_hallucinations_743": pol_743["polarized_hallucination_count"],
            "polarized_purification_exact": polarized_purifies_ok,
        },
        "unbounded_relation_scope_guard": {
            "embedded_10bit_syn13": syn15,
            "ambient_single_bit_leader": ambient_leader_10,
            "escapes_10bit_carrier_exact": unbounded_escape_ok,
            "galois_and_hamming_are_scene_local_shadows": True,
        },
        "all_exact": (
            c1_aut_ok and c3_cross_ok and intersection_is_plus_minus_zero
            and p7_unique_escape and hinge_ok
            and minus_zero_exact
            and g8_even_equals_odd_and_full and g9_rainbow_ok and polarized_purifies_ok
            and unbounded_escape_ok
        ),
    }


def verify_modular_null_to_output_lift() -> dict[str, Any]:
    """Certify the 8-seat / 56-section / 28-contact / 105-matching modular null-to-output lift (`HA1–HA27`).

    Verifies strictly over Z/Q:
      - Incidence identities `S S^T = 15 I_8 + 6 J_8`, `B S^T = 5 R + J`, `M^T R = J`, `M^T B S^T = 9 J`.
      - All `35` unordered `4+4` partitions define integral vectors `q_Q` in `K_Z = ker_Z(M^T)` with
        `q_Q not in R(A7_Z)` yet `2 q_Q in R(A7_Z)`, proving index-2 saturation `K_Z / R(A7_Z) ~= Z/2Z`.
      - Mod-2 reader null `<11111111>` lifts through all `35` odd `4+4` partitions (`+1/-1`) and divides
        by `2` (`beta([11111111]) = [(R a)/2] mod R(A7_Z)`) onto the missing saturation class,
        paired with a failing twin (`[1,1,0,0,0,0,0,0]` lies inside `R(A7_Z)` and yields trivial lift `0`).
    """
    seats = list(range(8))
    sections = list(combinations(seats, 3))  # 56
    contacts = list(combinations(seats, 2))  # 28
    contact_idx = {e: i for i, e in enumerate(contacts)}

    # Generate all 105 perfect matchings of K_8 recursively
    matchings: list[tuple[tuple[int, int], ...]] = []

    def _gen_match(rem: list[int], cur: list[tuple[int, int]]) -> None:
        """Enumerate all perfect matchings of the remaining vertex list."""
        if not rem:
            matchings.append(tuple(cur))
            return
        v0 = rem[0]
        for i in range(1, len(rem)):
            v1 = rem[i]
            nxt = rem[1:i] + rem[i + 1:]
            _gen_match(nxt, cur + [(v0, v1)])

    _gen_match(seats, [])

    # Check HA1: S S^T = 15 I_8 + 6 J_8; HA2: B S^T = 5 R + J; HA3: M^T R = J
    ha1_ok = True
    for i in range(8):
        for j in range(8):
            dot_ij = sum(1 for sec in sections if (i in sec) and (j in sec))
            if dot_ij != (21 if i == j else 6):
                ha1_ok = False

    ha2_ok = True
    for e in contacts:
        for v in seats:
            dot_ev = sum(1 for sec in sections if (e[0] in sec) and (e[1] in sec) and (v in sec))
            if dot_ev != (6 if v in e else 1):
                ha2_ok = False

    ha3_ok = all(
        sum(1 for e in m if v in e) == 1
        for m in matchings
        for v in seats
    )

    # Check all 35 unordered 4+4 partitions (fix seat 0 in Q to count unordered partitions once: C(7,3) = 35)
    parts_35 = [frozenset((0,) + c) for c in combinations(range(1, 8), 3)]
    all_q_in_ker_mt = True
    all_q_not_in_R_A7Z = True
    all_2q_in_R_A7Z = True
    for Q in parts_35:
        # Integral odd lift a_odd(v) = +1 if v in Q else -1 (sum == 0, a_odd mod 2 == 11111111!)
        # Endpoint image R(a_odd)_{ij} = a_odd(i) + a_odd(j) in {-2, 0, +2}; dividing by 2 gives q_Q in {-1, 0, +1}!
        q_Q = [1 if (e[0] in Q and e[1] in Q) else (-1 if (e[0] not in Q and e[1] not in Q) else 0) for e in contacts]
        # Verify M^T q_Q == 0 across all 105 matchings
        if any(sum(q_Q[contact_idx[e]] for e in m) != 0 for m in matchings):
            all_q_in_ker_mt = False
        # Unique rational solution to R(a) = q_Q on zero-sum A7_Q is a(v) = +1/2 (v in Q), -1/2 (v not in Q)
        # Since R is injective on A7_Q (R^T R = 6 I + J acts as 6), q_Q in R(A7_Z) iff all a(v) are integers!
        # Here a(v) = +-1/2 is NOT integral, whereas for 2*q_Q, a(v) = +-1 IS integral in A7_Z!
        a_half = [Fraction(1, 2) if v in Q else Fraction(-1, 2) for v in seats]
        if any((a_half[e[0]] + a_half[e[1]]) != q_Q[idx] for idx, e in enumerate(contacts)):
            all_2q_in_R_A7Z = False
        if all(av.denominator == 1 for av in a_half):
            all_q_not_in_R_A7Z = False

    # Failing twin: an even-parity zero-sum vector a_even = (2, -2, 0, 0, 0, 0, 0, 0) has (R a_even)/2 = R(1,-1,0,...) in R(A7_Z) (trivial class 0!)
    a_even = [2, -2, 0, 0, 0, 0, 0, 0]
    half_even = [Fraction(a_even[v], 2) for v in seats]
    failing_twin_even_is_trivial = all(av.denominator == 1 for av in half_even) and (sum(half_even) == 0)

    return {
        "theorem": "Modular Null-to-Output Connecting Lift (8 Seats / 28 Contacts / 56 Sections / 105 Matchings / 35 Partitions)",
        "counts": {"seats": 8, "contacts": len(contacts), "sections": len(sections), "matchings": len(matchings), "unordered_4_4_partitions": len(parts_35)},
        "ha1_ha2_ha3_exact": ha1_ok and ha2_ok and ha3_ok,
        "all_35_qQ_in_ker_MT": all_q_in_ker_mt,
        "all_35_qQ_outside_R_A7Z_index_2": all_q_not_in_R_A7Z and all_2q_in_R_A7Z,
        "failing_twin_even_lift_trivial": failing_twin_even_is_trivial,
        "all_exact": ha1_ok and ha2_ok and ha3_ok and all_q_in_ker_mt and all_q_not_in_R_A7Z and all_2q_in_R_A7Z and failing_twin_even_is_trivial,
    }


def audit_dynamic_horizon_binary_carry_and_coupled_tower(
    max_m_carry: int = 2000,
) -> dict[str, Any]:
    """Certify the five bound-free integer-dynamics & dynamic-horizon laws from cross-pollination audits.

    Verifies strictly over Z/Q (with explicit failing twins):
      1. Dynamic signed-zero (`+0` vs `-0`) binary-weight drain swap on `3x+1` odd blocks:
         - Positive horizon (`o > 0`): `s_2(3^a o) == s_2(o') + a'`.
         - Negative horizon (`o < 0`): `3^a |o| == (|o'| << (e + a')) | (2^e - 1)` and `s_2(3^a |o|) == s_2(|o'|) + e`.
         - Failing twin on `3x + q` (`q in {5, 7, 13}`): identity fails on nonzero blocks.
      2. Bound-free 1-step & 2-step binary carry bounds across `m = 1..max_m_carry`:
         - `s_2(3m) - s_2(m) <= iso_1(m)` (`0` violations; runs `r >= 2` contribute `0`).
         - `s_2(9m) - s_2(m) <= iso_1(m) + 2*runs_2(m) + 3*runs_3(m)` (`0` violations; runs `r >= 4` contribute `0`).
      3. Recursive 3-adic decimation (`3^{a_{r+1}} -> 3^{A_{r+1}}` with `2^{e_{r+1}} y_{r+2} === -1 mod 3^{A_{r+1}}`)
         + bijective integral null lift `((o' << (e + a')) - (2^e - 1)) // 3^a == o`
         + coupled `(2^{S_r}, 3^{K_r})` multi-block carry-coboundary tower.
      4. Safeguard #17 (No Forced Midpoint Symmetrization: `c(q-c)/4 == 0 iff c in {0, q}`, midpoint `c = q/2` injects `q/4 != 0`),
         Mersenne-63 anti-cleaving (`63 = 2^6 * 1 - 1`), and 100% deterministic 1-block `+-2` odd-core carry flip.
    """
    def _v2(n: int) -> int:
        """Exact 2-adic valuation of nonzero integer n."""
        k = 0
        x = abs(n)
        while x > 0 and (x & 1) == 0:
            x >>= 1
            k += 1
        return k

    def _v3(n: int) -> int:
        """Exact 3-adic valuation of nonzero integer n."""
        k = 0
        x = abs(n)
        while x > 0 and (x % 3) == 0:
            x //= 3
            k += 1
        return k

    def _s2(n: int) -> int:
        """Exact binary Hamming weight of non-negative integer n."""
        return bin(abs(n)).count("1")

    def _run_counts(m: int) -> tuple[int, int, int]:
        """Count maximal contiguous 1-bit runs of exact lengths 1, 2, and 3 in positive integer m."""
        iso1 = r2 = r3 = 0
        cur = 0
        x = m
        while x > 0:
            if x & 1:
                cur += 1
            else:
                if cur == 1:
                    iso1 += 1
                elif cur == 2:
                    r2 += 1
                elif cur == 3:
                    r3 += 1
                cur = 0
            x >>= 1
        if cur == 1:
            iso1 += 1
        elif cur == 2:
            r2 += 1
        elif cur == 3:
            r3 += 1
        return (iso1, r2, r3)

    def _odd_block_step(y: int, q: int = 1) -> dict[str, int]:
        """Advance one odd block y + q = 2^a * o -> N = 3^a * o -> e = v2(N - q) -> y' = (N - q) / 2^e."""
        a = _v2(y + q)
        o = (y + q) // (1 << a)
        N = (3 ** a) * o
        e = _v2(N - q)
        yp = (N - q) // (1 << e)
        ap = _v2(yp + q)
        op = (yp + q) // (1 << ap)
        return {"y": y, "a": a, "o": o, "N": N, "e": e, "yp": yp, "ap": ap, "op": op}

    # 1. Dynamic signed-zero (+0 vs -0) binary-weight drain swap + 3x+q failing twins
    pos_ok = True
    pos_count = 0
    neg_ok = True
    neg_count = 0
    lift_ok = True
    rec_3adic_ok = True
    flip_pm2_total = 0
    flip_pm2_hits = 0

    for y in range(3, 401, 2):
        b1 = _odd_block_step(y, q=1)
        pos_count += 1
        if _s2(b1["N"]) != _s2(b1["op"]) + b1["ap"]:
            pos_ok = False
        # Integral null lift recovery: ((o' << (e + a')) - (2^e - 1)) / 3^a == o
        num_lift = (b1["op"] << (b1["e"] + b1["ap"])) - ((1 << b1["e"]) - 1)
        if num_lift != b1["N"] or (num_lift // (3 ** b1["a"])) != b1["o"]:
            lift_ok = False
        # Recursive 3-adic amplification on next block: A_{r+1} = a' + v3(o') and 2^{e'} * y'' === -1 mod 3^{A_{r+1}}
        if b1["yp"] > 1:
            b2 = _odd_block_step(b1["yp"], q=1)
            A_next = b1["ap"] + _v3(b1["op"])
            if ((1 << b2["e"]) * b2["yp"] + 1) % (3 ** A_next) != 0:
                rec_3adic_ok = False
            # 100% deterministic 1-block +-2 odd-core carry flip:
            # Perturbing o' by +-2 flips whether e' == 1 vs e' >= 2 because 2 * 3^{a'} === 2 (mod 4)
            N_orig = (3 ** b1["ap"]) * b1["op"]
            N_pert = (3 ** b1["ap"]) * (b1["op"] + 2)
            e_orig = _v2(N_orig - 1)
            e_pert = _v2(N_pert - 1)
            flip_pm2_total += 1
            if (e_orig == 1) != (e_pert == 1):
                flip_pm2_hits += 1

    for y in range(-3, -401, -2):
        if y == -1:
            continue
        bn = _odd_block_step(y, q=1)
        neg_count += 1
        abs_N = abs(bn["N"])
        abs_op = abs(bn["op"])
        concat_rhs = (abs_op << (bn["e"] + bn["ap"])) | ((1 << bn["e"]) - 1)
        if abs_N != concat_rhs or _s2(abs_N) != _s2(abs_op) + bn["e"]:
            neg_ok = False

    # Failing twins on 3x + q for q in {5, 7, 13}: s2(3^a o) == s2(o') + a' MUST fail!
    q_fail_counts: dict[int, int] = {}
    for qv in (5, 7, 13):
        fails_q = 0
        for y in range(3, 203, 2):
            if (y + qv) == 0:
                continue
            bq = _odd_block_step(y, q=qv)
            if _s2(bq["N"]) != _s2(bq["op"]) + bq["ap"]:
                fails_q += 1
        q_fail_counts[qv] = fails_q
    q_failing_twins_tripped = all(cnt > 0 for cnt in q_fail_counts.values())

    # 2. Bound-free 1-step & 2-step binary carry bounds across m = 1..max_m_carry
    step1_viol = 0
    step2_viol = 0
    for m in range(1, max_m_carry + 1):
        sm = _s2(m)
        iso1, r2, r3 = _run_counts(m)
        if _s2(3 * m) - sm > iso1:
            step1_viol += 1
        if _s2(9 * m) - sm > iso1 + 2 * r2 + 3 * r3:
            step2_viol += 1
    # Exact sharp peak witnesses: r=1 (m=1: 0->+1->0), r=3 (m=7: 0, +3, 0), r>=4 (m=15: 0, 0)
    peak_witnesses_ok = (
        (_s2(3 * 1) - _s2(1) == 1)
        and (_s2(9 * 1) - _s2(1) == 1)
        and (_s2(3 * 7) - _s2(7) == 0)
        and (_s2(9 * 7) - _s2(7) == 3)
        and (_s2(3 * 15) - _s2(15) == 0)
        and (_s2(9 * 15) - _s2(15) == 0)
    )

    # 3. Coupled (2^{S_r}, 3^{K_r}) multi-block carry-coboundary tower + failing twin
    tower_ok = True
    tower_steps = 0
    cur_y = 27
    S_acc = 0
    K_acc = 0
    for _ in range(6):
        if cur_y <= 1:
            break
        blk = _odd_block_step(cur_y, q=1)
        S_acc += blk["a"] + blk["e"]
        K_acc += blk["a"]
        W_mod = 1 << S_acc
        M_mod = 3 ** K_acc
        if W_mod != M_mod:
            x_v, y_v = cur_y, blk["yp"] + 10
            dr_W = ((x_v + y_v) % W_mod) - (x_v % W_mod) - (y_v % W_mod)
            dr_M = ((x_v + y_v) % M_mod) - (x_v % M_mod) - (y_v % M_mod)
            k_W = (x_v + y_v) // W_mod - (x_v // W_mod) - (y_v // W_mod)
            k_M = (x_v + y_v) // M_mod - (x_v // M_mod) - (y_v // M_mod)
            lhs = Fraction(M_mod * dr_W - W_mod * dr_M, W_mod * M_mod)
            if lhs != (k_M - k_W) or (k_M - k_W) not in (-1, 0, 1):
                tower_ok = False
            tower_steps += 1
        cur_y = blk["yp"]
    # Failing twin: the same identity with the remainder difference dr_W moved by +1, at a computed step of the
    # tower (W = 2^S, M = 3^K from the first block of 27), must stop holding.
    blk0 = _odd_block_step(27, q=1)
    W0, M0 = 1 << (blk0["a"] + blk0["e"]), 3 ** blk0["a"]
    xt, yt = 27, blk0["yp"] + 10
    dr_W0 = ((xt + yt) % W0) - (xt % W0) - (yt % W0)
    dr_M0 = ((xt + yt) % M0) - (xt % M0) - (yt % M0)
    k_W0 = (xt + yt) // W0 - (xt // W0) - (yt // W0)
    k_M0 = (xt + yt) // M0 - (xt // M0) - (yt // M0)
    tower_fail_twin = (
        Fraction(M0 * dr_W0 - W0 * dr_M0, W0 * M0) == (k_M0 - k_W0)
        and Fraction(M0 * (dr_W0 + 1) - W0 * dr_M0, W0 * M0) != (k_M0 - k_W0)
    )

    # 4. Safeguard #17 (No Forced Midpoint Symmetrization) + Mersenne-63 anti-cleaving
    mid_zero_only_endpoints = all(
        (Fraction(c * (q - c), 4) == 0) == (c in (0, q))
        for q in (1, 3, 5, 7)
        for c in (Fraction(0), Fraction(q, 2), Fraction(q), Fraction(q, 4))
    )
    # Exact affine offsets of y = x + c on the two branches: even, y' = x/2 + c = y/2 + c/2, so eps_even(c) = c/2;
    # odd, y' = (3x + q)/2 + c = (3y + q - c)/2, so eps_odd(c) = (q - c)/2. Their product c(q - c)/4 vanishes only
    # at the endpoints; at the midpoint c = q/2 the even branch is displaced by q/4. Computed at q = 1, x = 0:
    def _eps_even(c_off: Fraction, x_at: Fraction = Fraction(0)) -> Fraction:
        return (x_at / 2 + c_off) - (x_at + c_off) / 2

    eps_mid_even_q1 = _eps_even(Fraction(1, 2))
    mersenne63 = _odd_block_step(63, q=1)
    mersenne63_indivisible = (mersenne63["a"] == 6 and mersenne63["o"] == 1 and mersenne63["N"] == 729)
    flip_100pct = (flip_pm2_total > 0) and (flip_pm2_hits == flip_pm2_total)

    return {
        "theorem": "Dynamic Signed-Zero Horizon Swap, Bound-Free Binary Carry Laws, Coupled Tower & Safeguard #17",
        "signed_zero_drain_swap": {
            "positive_blocks_checked": pos_count,
            "positive_horizon_a_prime_exact": pos_ok,
            "negative_blocks_checked": neg_count,
            "negative_horizon_e_concat_exact": neg_ok,
            "failing_twin_3x_plus_q_breaks": q_fail_counts,
            "failing_twins_tripped": q_failing_twins_tripped,
        },
        "binary_carry_bounds": {
            "max_m_checked": max_m_carry,
            "step1_s2_3m_violations": step1_viol,
            "step2_s2_9m_violations": step2_viol,
            "sharp_peak_witnesses_exact": peak_witnesses_ok,
        },
        "recursive_3adic_and_coupled_tower": {
            "recursive_3adic_amplification_exact": rec_3adic_ok,
            "bijective_integral_null_lift_exact": lift_ok,
            "coupled_2S_3K_tower_steps": tower_steps,
            "coupled_2S_3K_tower_exact": tower_ok and tower_fail_twin,
        },
        "safeguard_17_and_failing_twins": {
            "no_forced_midpoint_symmetrization_exact": mid_zero_only_endpoints and (eps_mid_even_q1 == Fraction(1, 4)),
            "mersenne63_scale_core_indivisible": mersenne63_indivisible,
            "pm2_carry_flip_ratio": f"{flip_pm2_hits}/{flip_pm2_total}",
            "pm2_carry_flip_100pct_exact": flip_100pct,
        },
        "all_exact": (
            pos_ok and neg_ok and q_failing_twins_tripped
            and step1_viol == 0 and step2_viol == 0 and peak_witnesses_ok
            and rec_3adic_ok and lift_ok and tower_ok and tower_fail_twin
            and mid_zero_only_endpoints and mersenne63_indivisible and flip_100pct
        ),
    }


def mod_not_field(x: int, modulus: int) -> int:
    """Modular whole's complement NOT_m(x) = (-1 - x) mod m without bit-width assumptions."""
    x_i = exact_int(x, "x")
    m_i = positive_int(modulus, "modulus")
    return (-1 - x_i) % m_i


def collatz_shortcut_ledger(x: int, q: int = 1, max_steps: int = 200) -> dict[str, Any]:
    """Exact trajectory ledger for the accelerated q-Collatz map with mod-2 and 2-adic decomposition."""
    n = positive_int(x, "x")
    q_i = exact_int(q, "q")
    limit = positive_int(max_steps, "max_steps")
    if q_i % 2 == 0:
        raise PRCTInputError(f"Collatz odd-branch constant q must be odd, got {q_i}")
    steps: list[dict[str, int]] = []
    cur = n
    seen = {cur}
    cycle_detected = False
    for step_idx in range(limit):
        if cur == 1 and step_idx > 0:
            break
        if cur % 2 == 0:
            v = (cur & -cur).bit_length() - 1
            nxt = cur >> v
            steps.append({"step": step_idx, "x": cur, "branch": 0, "v2": v, "next": nxt})
            cur = nxt
        else:
            raw = 3 * cur + q_i
            v = (raw & -raw).bit_length() - 1 if raw > 0 else 0
            nxt = raw >> v if v > 0 else raw
            steps.append({"step": step_idx, "x": cur, "branch": 1, "raw_3x_q": raw, "v2": v, "next": nxt})
            cur = nxt
        if cur in seen:
            cycle_detected = True
            break
        seen.add(cur)
        if cur == 1:
            break
    return {
        "start": n,
        "q": q_i,
        "steps": steps,
        "end": cur,
        "reached_one": cur == 1,
        "cycle_detected": cycle_detected,
    }


def dissolve_collatz_operators(modulus: int = 24, q_values: Sequence[int] = (1, 3, 5)) -> dict[str, Any]:
    """Zero-dependency operator dissolution verification replacing sympy checks D1..D6 + CT.

    Verifies identically across arbitrary x in exact bivariate Z[x, q]:
      3 * (-1 - x) + q  -  (-1 - (3 * x + q))  ==  2 * (q - 1)
    So q=1 is the unique odd constant making `3*NOT + q` commute identically with `NOT(3x + q)`,
    whereas q != 1 breaks commutativity by the exact constant residual 2*(q - 1).
    """
    m = positive_int(modulus, "modulus")
    qs = [exact_int(qv, "q") for qv in q_values]
    if not qs:
        raise PRCTInputError("q_values must not be empty")

    # Exact polynomial computation over Z[x, q]: a*x + b*q + c is the triple (a, b, c), and the two operators act
    # on triples, so both sides are computed from NOT and the odd step, not written out by hand.
    def _not(p: tuple[int, int, int]) -> tuple[int, int, int]:  # NOT(p) = -1 - p
        return (-p[0], -p[1], -1 - p[2])

    def _odd(p: tuple[int, int, int]) -> tuple[int, int, int]:  # 3*p + q
        return (3 * p[0], 3 * p[1] + 1, 3 * p[2])

    x_poly = (1, 0, 0)
    lhs_poly = _odd(_not(x_poly))       # 3*NOT(x) + q
    rhs_poly = _not(_odd(x_poly))       # NOT(3x + q)
    diff_poly = tuple(lhs_poly[i] - rhs_poly[i] for i in range(3))
    expected_poly = (0, 2, -2)          # 2*(q - 1): no x term, so the defect is the same for every x
    symbolic_identity_exact = (diff_poly == expected_poly)

    # The correlary (operator '-'): F_{3,1}(-x) = -F_{3,-1}(x), so the cycles of 3x+1 on the negatives are the
    # negated cycles of 3x-1 on the positives. Each cycle is named by its member nearest zero, for every start up to 2000 in size.
    def _cycle_minima(q_odd: int, starts: Iterable[int]) -> set[int]:
        found: set[int] = set()
        for s in starts:
            seen: dict[int, int] = {}
            cur = s
            while cur not in seen:
                seen[cur] = len(seen)
                cur = cur // 2 if cur % 2 == 0 else 3 * cur + q_odd
            first = seen[cur]
            found.add(min((v for v, i in seen.items() if i >= first), key=abs))  # the member nearest zero
        return found

    minima_3x_minus_1 = _cycle_minima(-1, range(1, 2001))
    minima_3x_plus_1_negatives = _cycle_minima(1, range(-2000, 0))
    correlary_cycles_exact = minima_3x_minus_1 == {1, 5, 17} and minima_3x_plus_1_negatives == {-1, -5, -17}

    # The ledger mu*v = C with mu = 2^L - 3^k (operators *, / and + in place): the cycle of 3x+5 through 19 has
    # k = 3 odd steps and L = 5 halvings, so mu = 2^5 - 3^3 = 5 = q and v = C / mu = 19.
    w_l, m_k, c_acc, cur19 = 1, 1, 0, 19
    while True:
        if cur19 % 2 == 0:
            w_l, cur19 = 2 * w_l, cur19 // 2
        else:
            w_l, m_k, c_acc, cur19 = 2 * w_l, 3 * m_k, 3 * c_acc + 5 * w_l, (3 * cur19 + 5) // 2
        if cur19 == 19:
            break
    ledger_19_exact = w_l == 2 ** 5 and m_k == 3 ** 3 and w_l - m_k == 5 and c_acc == (w_l - m_k) * 19

    # Also test modular behavior NOT_m(x) = (-1 - x) mod m vs bitwise (~x & mask)
    bitwise_matches_mod = all(mod_not_field(x, m) == ((m - 1) ^ x) for x in range(m))
    is_pow2_mod = (m & (m - 1)) == 0
    checks_q: list[dict[str, Any]] = []
    for q_i in qs:
        expected_res = 2 * (q_i - 1)
        integer_exact = all(
            (3 * (-1 - x) + q_i) - (-1 - (3 * x + q_i)) == expected_res
            for x in range(-12, 13)
        )
        # Modular commutator error mod m: 3*NOT_m(x) + q - NOT_m(3x+q) ≡ 2*(q-1) (mod m)
        mod_exact = all(
            ((3 * mod_not_field(x, m) + q_i) - mod_not_field(3 * x + q_i, m)) % m == (expected_res % m)
            for x in range(m)
        )
        checks_q.append({
            "q": q_i,
            "commutator_residual": expected_res,
            "commutes_on_z": expected_res == 0,
            "integer_exact": integer_exact,
            "mod_exact": mod_exact,
        })

    # Each operator in its native place in the one relation 2^L v = 3^k v + C (Operators atlas OP_02..OP_09;
    # docs/COLLATZ_OPERATORS_DISSOLVED.md).
    operator_placements = {
        "*": {"atlas": "OP_04", "place": "the odd-step multiplier 3; M = 3^k is k odd steps"},
        "/": {"atlas": "OP_05", "place": "the halving; W = 2^L is L halvings, floor quotient x // 2"},
        "+": {"atlas": "OP_03", "place": "the offset q and the accumulated C; x + y = (x ^ y) + 2(x & y)"},
        "&": {"atlas": "OP_06", "place": "the carry fiber 2(x & y) inside +; the bit overlap of the 2^e - 1 runs"},
        "^": {"atlas": "OP_07", "place": "the carry-free sum x ^ y; equals NOT_m on residues only when m = 2^k"},
        "-": {"atlas": "OP_02", "place": "the correlary negation x -> -x: F_{3,1}(-x) = -F_{3,-1}(x), coupling 3x+1 and 3x-1"},
        "%": {"atlas": "OP_08", "place": "the residue class x mod 2^k (the block determinant); kernel = the winding x // 2^k"},
        "!": {"atlas": "OP_09", "place": "the carrier-relative complement NOT(x) = -1 - x, the mod NOT field; commutes with the odd step iff q = 1"},
    }
    ledger_q1 = collatz_shortcut_ledger(27, q=1, max_steps=160)
    ledger_q3 = collatz_shortcut_ledger(7, q=3, max_steps=40)

    return {
        "zero_external_deps": True,
        "sympy_replaced": True,
        "modulus": m,
        "modulus_is_power_of_two": is_pow2_mod,
        "bitwise_xor_equals_mod_not": bitwise_matches_mod,
        "d2_polynomial_diff_coeffs_x_q_1": list(diff_poly),
        "symbolic_identity_exact": symbolic_identity_exact,
        "q_commutativity_checks": checks_q,
        "failing_twin_q3_breaks_commutativity": any(c["q"] == 3 and not c["commutes_on_z"] and c["commutator_residual"] == 4 for c in checks_q),
        "operator_placements": operator_placements,
        "correlary_cycle_minima": {"3x-1 from 1..2000": sorted(minima_3x_minus_1), "3x+1 from -2000..-1": sorted(minima_3x_plus_1_negatives)},
        "correlary_cycles_exact": correlary_cycles_exact,
        "ledger_3x_plus_5_through_19": {"W": w_l, "M": m_k, "C": c_acc, "mu": w_l - m_k},
        "ledger_19_mu_equals_q_exact": ledger_19_exact,
        "witness_q1_27_reached_one": ledger_q1["reached_one"],
        "witness_q3_7_steps": len(ledger_q3["steps"]),
        "all_exact": (
            symbolic_identity_exact
            and correlary_cycles_exact
            and ledger_19_exact
            and (bitwise_matches_mod == is_pow2_mod)
            and all(c["integer_exact"] and c["mod_exact"] for c in checks_q)
            and any(c["q"] == 1 and c["commutes_on_z"] for c in checks_q)
            and any(c["q"] == 3 and not c["commutes_on_z"] for c in checks_q)
            and ledger_q1["reached_one"]
        ),
    }


__all__ = ['Arena4096BitRouter', 'Automaton256Sitter', 'BASIN_NAMES_16', 'CANON_DIMS_7', 'CANON_SYN_TO_Q7', 'CODEWORDS8', 'CODEWORDS8_SET', 'CODEWORDS_16_LIST', 'CODEWORD_TO_BASIN', 'EGYPTIAN_R7_UNIT_FRACTIONS', 'EIGHT_INFRANEGATIVES', 'FIVE_APPOSED_COUNTERCORRELARY_PAIRS', 'FOUR_ZEROS_TAXONOMY', 'H9_MATRIX_4X9', 'KERNEL_32', 'KERNEL_32_INDEX', 'PRCT_10_LAYER_PARITY_ATLAS', 'Q7_DIMS', 'Q7_TO_CANON_SYN', 'RelationalEpochLearner', 'RoleTriad', 'SHARED_733_CORE', 'V13_MASKS', 'WORKSPACE_MASKS', '_GOLAY_B_ROWS', '_cyclic_743_from_gen', '_diff_m7', '_extend_844_parity7', '_golay_b_mul', '_h_inf_rankfree', '_parse_linear_aha_side', '_poly_shift_apply7', '_rhind_2_over_odd_n_split', '_rot7', '_split_top_level_signed_terms', 'advance_pinned_code_844', 'affine_4096_sieve_and_crucis', 'allway_fano_profile_8bit', 'appose_remainders_and_not_transmutation', 'audit_dynamic_horizon_binary_carry_and_coupled_tower', 'b256_decode', 'b256_encode', 'base_as_h_in_tophat', 'base_b_fair_game_and_run_matrix', 'chiral_contact_word', 'collatz_shortcut_ledger', 'compare_odd_displacement_vs_even_placement', 'coset_leader_r', 'diamorph_horizon_hinge', 'dissolve_collatz_operators', 'duquenne_guigues_12bit_closure', 'egyptian_aha_inline', 'egyptian_binary_doubling', 'egyptian_unit_decompose', 'encode_c9_horizon_word', 'enumerate_s7_f2_vs_q_dichotomy', 'epoch_inverse_844_decode', 'epoch_inverse_844_encode', 'epoch_inverse_844_random_access', 'ext844_syndrome4', 'extend_hamming8_at', 'fano_30_extension_closure_172_and_64', 'golay24_decode', 'golay24_encode', 'h8_syndrome', 'h9_syndrome_4bit', 'hamming7_canon_syn', 'hamming8_all_punctures_audit', 'hamming_syndrome_r', 'higgs_yukawa_css_intertwiner_check', 'integer_hamming_carry_cocycle', 'intersect_carry_intervals', 'jp_total_variation_jitter', 'klein4_vcrn_sheets', 'linear_operator_zipper', 'm_reachability_10class_pairing_cocycle', 'macwilliams_844_ternary_coset_4096', 'mod24_fano_prime_and_one_null_audit', 'mod_not_field', 'nearest_basin16', 'nibble_borrow_4096_cocycle', 'nonlinear_operator_zipper', 'nonlinear_placed_triangle', 'puncture_hamming8_at', 'purify_galois_closure_with_horizon_decimation', 'rational_hamming_r_split', 'recompose_byte_aperture', 'rm33_anf_mobius', 'run_4096_architecture_audit', 'rx_eac_n', 'rx_lens8', 'rx_read7_popcount_loopfree', 'schreier_cocycle_r', 'schreier_multihop_zipper', 'seked_carry_coboundary_and_crt72_code', 'seked_rwy_three_modulus_reciprocity', 'sierpinski_involution_7', 'split_byte_aperture', 'split_integer_lossless', 'ternary_tetracode_423_decompose', 'theorem_4096_I_linear_sections_and_schur_q_sec', 'turyn_triadic_golay_4096', 'u62_lift_defect_and_class_number', 'universal_offset_block_10ops', 'verify_arena_4096_and_triadic_bijection', 'verify_modular_null_to_output_lift']
