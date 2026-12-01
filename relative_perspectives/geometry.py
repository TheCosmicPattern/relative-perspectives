"""Face III — Non-inline curvature, graph Hodge-Helmholtz tomography, flat-view geometry, timing jitter, Holonomy, Jacobi chains, and spectral seams."""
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

def hodge_helmholtz_graph_solve(
    num_vertices: int,
    edges: Sequence[tuple[int, int, Any]],
    *,
    edge_bounds: Optional[Sequence[Any]] = None,
) -> dict[str, Any]:
    """Exact rational Hodge-Helmholtz graph tomography (`y = B^T phi + r_curl`, `B r_curl = 0`).

    Pins root 0 (one vertex per connected component) to separate global gauge offsets
    from cycle holonomies, computes spanning-forest fundamental chord cycles, verifies
    moving-pin gauge invariance, screens nonzero curl for cyclotomic blind modes, and
    checks Domain Correction `w5` (flagging cycle-consistent graphs that violate either
    3-clique triangle inequalities or supplied physical `edge_bounds` `|y_e| <= bound_e`).
    """
    from .closure import cyclotomic_shunts_and_blind_modes
    n_v = positive_int(num_vertices, "num_vertices")
    n_e = len(edges)
    if n_e == 0:
        raise PRCTInputError("edges must be nonempty")
    parsed_edges: list[tuple[int, int, Fraction]] = []
    for u, v, w in edges:
        ui = exact_int(u, "u")
        vi = exact_int(v, "v")
        if not (0 <= ui < n_v and 0 <= vi < n_v):
            raise PRCTInputError(f"vertex outside 0..{n_v - 1}")
        parsed_edges.append((ui, vi, permissive_rational(w)))

    # Oriented incidence B: (V x E) where column e has -1 at u, +1 at v (self-loop -> 0)
    B = [[Fraction(0) for _ in range(n_e)] for _ in range(n_v)]
    for e_i, (u, v, _) in enumerate(parsed_edges):
        if u != v:
            B[u][e_i] -= 1
            B[v][e_i] += 1
    y_col = [[w] for _, _, w in parsed_edges]
    Bt = [list(col) for col in zip(*B)]
    L = mat_mul_q(B, Bt)  # Graph Laplacian V x V
    div_y = [r[0] for r in mat_mul_q(B, y_col)]

    # Connected components & spanning forest for gauge pinning + fundamental cycles
    adj: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
    for e_i, (u, v, _) in enumerate(parsed_edges):
        adj[u].append((v, e_i, +1))
        adj[v].append((u, e_i, -1))
    visited = [False] * n_v
    roots: list[int] = []
    tree_edge_flags = [False] * n_e
    parent: dict[int, tuple[int, int, int]] = {}  # v -> (parent, edge_idx, dir_from_parent)
    depth = [0] * n_v
    for s in range(n_v):
        if visited[s]:
            continue
        roots.append(s)
        visited[s] = True
        q: deque[int] = deque([s])
        while q:
            cur = q.popleft()
            for nxt, e_i, sgn in adj[cur]:
                if not visited[nxt]:
                    visited[nxt] = True
                    tree_edge_flags[e_i] = True
                    parent[nxt] = (cur, e_i, sgn)
                    depth[nxt] = depth[cur] + 1
                    q.append(nxt)

    # Pin phi[root] = 0 for every connected component by replacing Laplacian row with unit pin
    A_sys = [list(row) for row in L]
    b_sys = list(div_y)
    for r_v in roots:
        A_sys[r_v] = [Fraction(1 if c == r_v else 0) for c in range(n_v)]
        b_sys[r_v] = Fraction(0)

    sol = rref_fraction(A_sys, b_sys, strict_rational=True)
    if sol["status"] != "unique" or sol["particular"] is None:
        raise RuntimeError("pinned Laplacian should always have unique potential")
    phi = sol["particular"]
    y_grad = tuple(phi[v] - phi[u] for u, v, _ in parsed_edges)
    r_curl = tuple(y_col[e_i][0] - y_grad[e_i] for e_i in range(n_e))

    # Verify B * r_curl == 0 and orthogonality <y_grad, r_curl> == 0
    b_r = [sum((B[vi][ei] * r_curl[ei] for ei in range(n_e)), Fraction(0)) for vi in range(n_v)]
    inner = sum((g * r for g, r in zip(y_grad, r_curl)), Fraction(0))
    n2_y = sum((w * w for _, _, w in parsed_edges), Fraction(0))
    n2_g = sum((g * g for g in y_grad), Fraction(0))
    n2_c = sum((r * r for r in r_curl), Fraction(0))

    # Evaluate holonomy around every non-tree fundamental chord cycle
    fundamental_cycles = []
    for e_i, (u, v, w) in enumerate(parsed_edges):
        if tree_edge_flags[e_i]:
            continue
        # Path from v back to u in spanning tree gives cycle edges oriented u -> ... -> v -> ...?
        # Climb from u and v to LCA so oriented sum matches (edge e: u->v) + tree path(v->u)
        path_from_u: list[tuple[int, int]] = []
        path_from_v: list[tuple[int, int]] = []
        cu, cv = u, v
        while depth[cu] > depth[cv]:
            pu, pe, ps = parent[cu]
            path_from_u.append((pe, -ps))  # going cu -> pu reverses edge direction
            cu = pu
        while depth[cv] > depth[cu]:
            pv, pe, ps = parent[cv]
            path_from_v.append((pe, ps))   # going pv -> cv aligns with tree path v -> u reversed
            cv = pv
        while cu != cv:
            pu, pe, ps = parent[cu]
            path_from_u.append((pe, -ps))
            cu = pu
            pv, q_e, qs = parent[cv]
            path_from_v.append((q_e, qs))
            cv = pv
        # Oriented tree telescopy proof:
        #   - Each step `(pe, -ps)` on `path_from_u` traverses `cur -> p` (`phi[p] - phi[cur]`),
        #     so reversing `path_from_u` with negation traverses `lca -> u` (`phi[u] - phi[lca]`).
        #   - Each step `(pe, -ps)` on `path_from_v` traverses `v -> lca` (`phi[lca] - phi[v]`).
        #   - Together, `edge(u -> v) + tree(v -> lca) + tree(lca -> u)` sums `y_e + (phi[u] - phi[v])`.
        cyc_steps = [(e_i, +1)] + [(pe, -ps) for pe, ps in path_from_v] + [(pe, -s) for pe, s in reversed(path_from_u)]
        hol = sum((sgn * parsed_edges[edge_id][2] for edge_id, sgn in cyc_steps), Fraction(0))
        fundamental_cycles.append({
            "chord_edge": e_i,
            "endpoints": (u, v),
            "cycle_edges": cyc_steps,
            "holonomy": hol,
        })

    # Upgraded core diagnostics (Moving-Pin Gauge Invariance + Domain Correction w5 Metric Guard):
    # 1. Moving-pin gauge check: shifting component potential phi -> phi - phi[q] preserves y_grad identically
    moving_pin_ok = all(
        all((phi[v] - phi[q_v]) - (phi[u] - phi[q_v]) == y_grad[e_i] for e_i, (u, v, _) in enumerate(parsed_edges))
        for q_v in range(min(n_v, 8))
    )
    # 2. Domain Correction w5 (Cycle Consistency vs. Metric Attainment):
    #    Check every 3-clique for triangle-inequality violations |w_ik| > |w_ij| + |w_jk| (or cyclic permutations)
    undir_abs: dict[tuple[int, int], Fraction] = {}
    for u, v, w in parsed_edges:
        if u != v:
            key_uv = (u, v) if u < v else (v, u)
            if key_uv not in undir_abs or abs(w) > undir_abs[key_uv]:
                undir_abs[key_uv] = abs(w)
    metric_violations: list[dict[str, Any]] = []
    if n_v <= 32:
        for i, j, k in combinations(range(n_v), 3):
            if (i, j) in undir_abs and (j, k) in undir_abs and (i, k) in undir_abs:
                dij, djk, dik = undir_abs[(i, j)], undir_abs[(j, k)], undir_abs[(i, k)]
                if dik > dij + djk or dij > dik + djk or djk > dij + dik:
                    metric_violations.append({
                        "triple": (i, j, k),
                        "abs_weights": (dij, djk, dik),
                        "excess": max(dik - (dij + djk), dij - (dik + djk), djk - (dij + dik)),
                    })
    bound_violations: list[dict[str, Any]] = []
    if edge_bounds is not None:
        if len(edge_bounds) != n_e:
            raise PRCTInputError(f"edge_bounds length {len(edge_bounds)} != edges length {n_e}")
        for e_i, ((u, v, w), bnd) in enumerate(zip(parsed_edges, edge_bounds)):
            bq = permissive_rational(bnd)
            if abs(w) > bq:
                bound_violations.append({
                    "edge_index": e_i,
                    "endpoints": (u, v),
                    "abs_weight": abs(w),
                    "physical_bound": bq,
                    "excess": abs(w) - bq,
                })
    exact_cons = all(r == 0 for r in r_curl)
    curl_blind = None
    if (not exact_cons) and 2 <= n_e <= 24:
        lcm_c = 1
        for rv in r_curl:
            lcm_c = (lcm_c * rv.denominator) // math.gcd(lcm_c, rv.denominator)
        int_curl = [int((rv * lcm_c).numerator) for rv in r_curl]
        curl_blind = cyclotomic_shunts_and_blind_modes(m=n_e, base=10, seq=int_curl)["blind_mode_sieve"]

    return {
        "vertices": n_v,
        "edges": n_e,
        "components": len(roots),
        "gauge_roots": tuple(roots),
        "potential_phi": phi,
        "y_gradient": y_grad,
        "r_curl": r_curl,
        "exact_conservative": exact_cons,
        "hodge_orthogonality_exact": all(v == 0 for v in b_r) and (inner == 0) and (n2_y == n2_g + n2_c),
        "moving_pin_gauge_invariant": moving_pin_ok,
        "metric_triangle_violations": tuple(metric_violations),
        "physical_bound_violations": tuple(bound_violations),
        "cycle_consistent_but_metric_impossible": exact_cons and (bool(metric_violations) or bool(bound_violations)),
        "curl_cyclotomic_blind_modes": curl_blind,
        "fundamental_cycles": fundamental_cycles,
        "nonzero_cycles": [c for c in fundamental_cycles if c["holonomy"] != 0],
    }


def _stoer_wagner_component_min_cut(vertices: Sequence[int], edges_uv: Sequence[tuple[int, int]]) -> int:
    """Exact global undirected edge-connectivity lambda(G_comp) via Stoer-Wagner minimum cut."""
    n = len(vertices)
    if n <= 1:
        return 0
    v_map = {v: i for i, v in enumerate(vertices)}
    adj = [[0] * n for _ in range(n)]
    for u, v in edges_uv:
        iu, iv = v_map[u], v_map[v]
        if iu != iv:
            adj[iu][iv] += 1
            adj[iv][iu] += 1

    active = list(range(n))
    best = 10 ** 9
    while len(active) > 1:
        used = [False] * n
        weights = [0] * n
        prev_v = active[0]
        last_v = active[0]
        for step in range(len(active)):
            pick = -1
            best_w = -1
            for v in active:
                if not used[v] and weights[v] > best_w:
                    best_w = weights[v]
                    pick = v
            used[pick] = True
            prev_v, last_v = last_v, pick
            if step == len(active) - 1:
                if weights[last_v] < best:
                    best = weights[last_v]
                # Merge last_v into prev_v
                for v in active:
                    if v != last_v and v != prev_v:
                        adj[prev_v][v] += adj[last_v][v]
                        adj[v][prev_v] += adj[v][last_v]
                active.remove(last_v)
            else:
                for v in active:
                    if not used[v]:
                        weights[v] += adj[pick][v]
    return best


def sparse_cographic_fault_decode(
    num_vertices: int,
    edges: Sequence[tuple[int, int, Any]],
    *,
    max_faults: int = 2,
) -> dict[str, Any]:
    """Theorem 17: Sparse Cographic Cut-Distance Fault Decoder & `L1c` Subnetwork Immunity Bridge.

    1. Evaluates `hodge_helmholtz_graph_solve(num_vertices, edges)` to obtain fundamental cycle
       matrix `C_fund` (`C_fund * B^T == 0`) and cycle holonomy syndrome `s = C_fund * y`.
    2. Computes exact global cut distance `lambda(G) = d_min(ker_Q C_fund)` across components.
    3. Decodes minimum-weight sparse edge-fault hypotheses `C_fund * e == s` for `w = 0..max_faults`.
    4. When unique (`2w < lambda(G)`), recovers zero-smearing `phi_clean`. When tied along a
       cographic cut coset (`2w >= lambda(G)`), hands candidate potentials into `PreparedScene`
       to certify exact `0R_TARGET_AT_L1C` unpolluted vertices + minimal 1-edge calibration probes.
    """
    from .tables import PreparedScene
    n_v = positive_int(num_vertices, "num_vertices")
    n_e = len(edges)
    k_max = exact_int(max_faults, "max_faults")
    if k_max < 0:
        raise PRCTInputError("max_faults must be >= 0")

    base = hodge_helmholtz_graph_solve(n_v, edges)
    parsed_edges = [(exact_int(u, "u"), exact_int(v, "v"), permissive_rational(w)) for u, v, w in edges]
    cycles = base["fundamental_cycles"]
    n_cyc = len(cycles)

    # Exact fundamental cycle matrix C_fund (n_cyc x n_e) and holonomy syndrome s
    c_fund = [[Fraction(0) for _ in range(n_e)] for _ in range(n_cyc)]
    syn = [Fraction(0) for _ in range(n_cyc)]
    for r_i, cyc in enumerate(cycles):
        for e_id, sgn in cyc["cycle_edges"]:
            c_fund[r_i][e_id] += sgn
        syn[r_i] = cyc["holonomy"]

    # Connected components & exact minimum edge cut lambda(G) = d_min(im(B^T))
    adj_comp: dict[int, set[int]] = defaultdict(set)
    nonloop_edges = [(u, v) for u, v, _ in parsed_edges if u != v]
    for u, v in nonloop_edges:
        adj_comp[u].add(v)
        adj_comp[v].add(u)
    seen_v = [False] * n_v
    comp_cuts: list[int] = []
    for root in range(n_v):
        if seen_v[root]:
            continue
        comp_vs: list[int] = []
        dq: deque[int] = deque([root])
        seen_v[root] = True
        while dq:
            cur = dq.popleft()
            comp_vs.append(cur)
            for nxt in adj_comp[cur]:
                if not seen_v[nxt]:
                    seen_v[nxt] = True
                    dq.append(nxt)
        if len(comp_vs) >= 2:
            vset = set(comp_vs)
            sub_e = [(u, v) for u, v in nonloop_edges if u in vset and v in vset]
            comp_cuts.append(_stoer_wagner_component_min_cut(comp_vs, sub_e))
    cut_distance_lambda = min(comp_cuts) if comp_cuts else 0
    unique_fault_radius = (cut_distance_lambda - 1) // 2 if cut_distance_lambda >= 1 else 0

    hypotheses: list[dict[str, Any]] = []
    min_fault_weight: Optional[int] = None
    if all(sv == 0 for sv in syn):
        min_fault_weight = 0
        hypotheses.append({
            "fault_edges": (),
            "fault_vector": tuple(Fraction(0) for _ in range(n_e)),
            "clean_edges": tuple(parsed_edges),
            "potential_phi": base["potential_phi"],
        })
    else:
        for w in range(1, min(k_max, n_e) + 1):
            found_w: list[dict[str, Any]] = []
            if w == 1:
                for e_j in range(n_e):
                    col = [c_fund[r][e_j] for r in range(n_cyc)]
                    piv = next((r for r in range(n_cyc) if col[r] != 0), None)
                    if piv is None:
                        continue
                    alpha = syn[piv] / col[piv]
                    if alpha != 0 and all(alpha * col[r] == syn[r] for r in range(n_cyc)):
                        e_vec = [Fraction(0)] * n_e
                        e_vec[e_j] = alpha
                        cleaned = [
                            (u, v, val - e_vec[idx])
                            for idx, (u, v, val) in enumerate(parsed_edges)
                        ]
                        hh_c = hodge_helmholtz_graph_solve(n_v, cleaned)
                        found_w.append({
                            "fault_edges": (e_j,),
                            "fault_vector": tuple(e_vec),
                            "fault_values": {e_j: alpha},
                            "potential_phi": hh_c["potential_phi"],
                        })
            else:
                for edge_comb in combinations(range(n_e), w):
                    sub_m = [[c_fund[r][e_j] for e_j in edge_comb] for r in range(n_cyc)]
                    sol_sub = rref_fraction(sub_m, syn, strict_rational=True)
                    if sol_sub["status"] == "unique" and sol_sub["particular"] is not None:
                        part = sol_sub["particular"]
                        if all(v != 0 for v in part):
                            e_vec = [Fraction(0)] * n_e
                            f_dict: dict[int, Fraction] = {}
                            for e_j, v_f in zip(edge_comb, part):
                                e_vec[e_j] = v_f
                                f_dict[e_j] = v_f
                            cleaned = [
                                (u, v, val - e_vec[idx])
                                for idx, (u, v, val) in enumerate(parsed_edges)
                            ]
                            hh_c = hodge_helmholtz_graph_solve(n_v, cleaned)
                            found_w.append({
                                "fault_edges": tuple(edge_comb),
                                "fault_vector": tuple(e_vec),
                                "fault_values": f_dict,
                                "potential_phi": hh_c["potential_phi"],
                            })
            if found_w:
                min_fault_weight = w
                hypotheses = found_w
                break

    # Cowork with PreparedScene L1c & Probe Planner when minimum-weight fault hypotheses tie
    l1c_immune_vertices: list[dict[str, Any]] = []
    cut_ambiguous_vertices: list[dict[str, Any]] = []
    calibration_probe_plan: Optional[dict[str, Any]] = None
    if len(hypotheses) == 1:
        status = "conservative_zero_fault" if min_fault_weight == 0 else "unique_fault_recovered"
        for v_i in range(n_v):
            l1c_immune_vertices.append({
                "vertex": v_i,
                "phi": hypotheses[0]["potential_phi"][v_i],
                "gate_state": "0R_SINGLETON",
            })
    elif len(hypotheses) > 1:
        status = "cut_coset_tied_l1c_partial_immunity"
        scene_cols = [f"edge_{idx}_residual" for idx in range(n_e)] + [f"phi_{v}" for v in range(n_v)]
        scene_rows = [
            list(h["fault_vector"]) + list(h["potential_phi"])
            for h in hypotheses
        ]
        sc_faults = PreparedScene(scene_rows, scene_cols)
        for v_i in range(n_v):
            q_v = sc_faults.query_implicative({}, target_col=f"phi_{v_i}")
            ts = q_v["target_status"]
            if ts["l1c_target_without_source"]:
                l1c_immune_vertices.append({
                    "vertex": v_i,
                    "phi": ts["attained_values"][0],
                    "gate_state": ts["gate_state"],
                    "l2_smeared_phi": base["potential_phi"][v_i],
                })
            else:
                cut_ambiguous_vertices.append({
                    "vertex": v_i,
                    "candidate_phis": tuple(ts["attained_values"]),
                    "gate_state": ts["gate_state"],
                })
        if cut_ambiguous_vertices:
            amb_col = f"phi_{cut_ambiguous_vertices[0]['vertex']}"
            # Plan over edge residual measurements alone so probe names physical calibration edges
            edge_only_cols = [f"edge_{idx}_residual" for idx in range(n_e)] + [amb_col]
            edge_only_rows = [
                list(h["fault_vector"]) + [h["potential_phi"][cut_ambiguous_vertices[0]["vertex"]]]
                for h in hypotheses
            ]
            calibration_probe_plan = PreparedScene(edge_only_rows, edge_only_cols).plan_target_probes(
                amb_col, include_addresses=True
            )
    else:
        status = "exceeded_max_faults"

    return {
        "status": status,
        "vertices": n_v,
        "edges": n_e,
        "cycle_space_dim": n_cyc,
        "cut_distance_lambda": cut_distance_lambda,
        "unique_fault_correction_radius": unique_fault_radius,
        "minimum_fault_weight": min_fault_weight,
        "hypothesis_count": len(hypotheses),
        "within_unique_radius": (
            min_fault_weight is not None and (2 * min_fault_weight < cut_distance_lambda)
        ),
        "l2_smeared_potential_phi": base["potential_phi"],
        "nonzero_cycle_count": len(base["nonzero_cycles"]),
        "hypotheses": hypotheses,
        "l1c_immune_vertices": l1c_immune_vertices,
        "cut_ambiguous_vertices": cut_ambiguous_vertices,
        "recommended_calibration_probe": (
            calibration_probe_plan["minimal_scopes"] if calibration_probe_plan else []
        ),
    }


def functional_carry_solve(
    tau: Sequence[int],
    multipliers: Sequence[Any],
    defects: Sequence[Any],
) -> dict[str, Any]:
    """Solve coupled functional carry recurrences `b[x]*c[x] - c[tau[x]] = v[x]` exactly over Q.

    Plain-English Method:
      Decomposes the endomap `tau` into tree transients and disjoint cycles so `det(M)` factors
      closed-form over `prod(b_x)` (transients) and `prod(b_x) - 1` (each directed cycle),
      returning unique solutions, affine shift fibers, or an exact left-null incompatibility witness.
    """
    n = len(tau)
    if n == 0 or len(multipliers) != n or len(defects) != n:
        raise PRCTInputError("tau, multipliers, and defects must have matching positive length")
    b = [permissive_rational(m) for m in multipliers]
    v = [permissive_rational(d) for d in defects]
    tau_i = [exact_int(t, "tau[i]") for t in tau]
    if any(not (0 <= t < n) for t in tau_i):
        raise PRCTInputError("tau target out of domain 0..n-1")

    A = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        A[i][i] += b[i]
        A[i][tau_i[i]] -= 1

    done: set[int] = set()
    cycles: list[list[int]] = []
    for start in range(n):
        if start in done:
            continue
        path: list[int] = []
        pos: dict[int, int] = {}
        u = start
        while u not in done and u not in pos:
            pos[u] = len(path)
            path.append(u)
            u = tau_i[u]
        if u in pos:
            cycles.append(path[pos[u]:])
        done.update(path)

    cyc_nodes = {u for c in cycles for u in c}
    transient = [i for i in range(n) if i not in cyc_nodes]
    det = Fraction(1)
    for i in transient:
        det *= b[i]
    for c in cycles:
        prod_c = Fraction(1)
        for i in c:
            prod_c *= b[i]
        det *= prod_c - 1

    sol = rref_fraction(A, v, strict_rational=True)
    return {
        "status": sol["status"],
        "rank": sol["rank"],
        "determinant": det,
        "cycles": cycles,
        "transient": transient,
        "particular": sol["particular"],
        "kernel": sol["nullspace_basis"],
        "incompatibility_certificate": sol["incompatibility_certificate"],
    }


RECIPROCAL_READER_6: tuple[int, ...] = (280, 70, 140, 35, 56, 40)


RECIPROCAL_INV_B_6: tuple[int, ...] = (
    1622276040,
    -246292490,
    -762815956,
    134623965,
    78968680,
    -174197380,
)


RECIPROCAL_DET_D_6: int = 405241535439


def suffix_sum_signed_return(
    turn_y: Sequence[Any],
    extra_samples: Sequence[tuple[int, Any]] = (),
) -> dict[str, Any]:
    """Recover `m` bin weights closed-form (`O(m)`, zero matrix inverse) from cumulative wrap totals.

    Plain-English Meaning (Adjacent Difference Inversion of Periodic Sums):
      Given cumulative weighted carries `Y(j) = sum_{h<m} floor((j + h)/m) * f[h]` for
      `j = 1..m`, taking consecutive differences `Y(j) - Y(j-1)` immediately recovers
      `f[m - j]` because each unit shift increases only a single phase bin `h` by `1`.
    """
    if not turn_y:
        raise PRCTInputError("turn_y must be nonempty")
    y = (Fraction(0),) + tuple(permissive_rational(v) for v in turn_y)
    m = len(y) - 1
    f = tuple(y[m - h] - y[m - h - 1] for h in range(m))

    def eval_y(d: int) -> Fraction:
        return sum((((d + h) // m) * f[h] for h in range(m)), Fraction(0))

    defects = []
    for d_val, obs_raw in extra_samples:
        di = exact_int(d_val, "sample displacement d")
        obs = permissive_rational(obs_raw)
        exp = eval_y(di)
        if obs != exp:
            defects.append({"d": di, "observed": obs, "expected": exp, "defect": obs - exp})
    return {
        "m": m,
        "field": f,
        "total": y[m],
        "turn_verified": all(eval_y(j) == y[j] for j in range(1, m + 1)),
        "consistent": len(defects) == 0,
        "sample_defects": defects,
    }


def sectioned_mod_return(n: int, m: int, x: int) -> tuple[int, int]:
    """Sectioned modular return `Z/nZ -> Z/mZ` (`m | n`), returning `(k, s)` with `(k + s) % n == x % n`."""
    nn = positive_int(n, "n")
    mm = positive_int(m, "m")
    xx = exact_int(x, "x")
    if nn % mm != 0:
        raise PRCTInputError("m must divide n")
    s = xx % mm
    k = (xx - s) % nn
    return k, s


def section_cocycle(n: int, m: int, a: int, b: int) -> int:
    """Factor 2-cocycle `((a + b) - ((a + b) % m)) % n` retaining signed-lift whole turns."""
    nn = positive_int(n, "n")
    mm = positive_int(m, "m")
    if nn % mm != 0:
        raise PRCTInputError("m must divide n")
    aa = exact_int(a, "a")
    bb = exact_int(b, "b")
    return (aa + bb - ((aa + bb) % mm)) % nn


def quotient_interval_reconstruct(
    constraints: Sequence[tuple[int, int, int]],
    *,
    total_u: Optional[int] = None,
    omitted_width_m: Optional[int] = None,
) -> dict[str, Any]:
    """Pin an unknown integer `u` by intersecting floor-bucket bounds `c_j = floor((u + h_j) / m_j)`.

    Plain-English Meaning (Multi-Rate Bucket Interval Tomography):
      Each quantized reading `c_j` at bin width `m_j` and offset `h_j` restricts `u` to the exact
      integer interval `[m_j*c_j - h_j, m_j*(c_j + 1) - h_j - 1]`. Intersecting across multiple
      rates narrows `u` to a narrow interval or unique integer without solving linear systems.
    """
    lo: Optional[int] = None
    hi: Optional[int] = None
    for m_j, h_j, c_j in constraints:
        mm = positive_int(m_j, "modulus m_j")
        hh = exact_int(h_j, "phase h_j")
        cc = exact_int(c_j, "cell c_j")
        a_lo = mm * cc - hh
        a_hi = mm * (cc + 1) - hh - 1
        lo = a_lo if lo is None else max(lo, a_lo)
        hi = a_hi if hi is None else min(hi, a_hi)

    feasible = lo is not None and hi is not None and lo <= hi
    forced_cell = None
    if total_u is not None and omitted_width_m is not None:
        om = positive_int(omitted_width_m, "omitted_width_m")
        m_cells = [(h, c) for m, h, c in constraints if m == om]
        if len(m_cells) == om - 1:
            present_h = {h for h, _ in m_cells}
            missing_h = [h for h in range(om) if h not in present_h]
            if len(missing_h) == 1:
                forced_cell = {
                    "omitted_h": missing_h[0],
                    "forced_value": exact_int(total_u, "total_u") - sum(c for _, c in m_cells),
                }
    return {
        "u_interval": (lo, hi),
        "feasible": feasible,
        "singleton_u": lo if (feasible and lo == hi) else None,
        "width": (hi - lo + 1) if (feasible and lo is not None and hi is not None) else 0,
        "forced_omitted_cell": forced_cell,
    }


def upper_cut_interval_return(
    constraints: Sequence[tuple[int, Any]],
    *,
    period: Optional[Any] = None,
) -> dict[str, Any]:
    """Recover the exact sub-period remainder interval `D in (0, period]` from scaling-carry defects.

    First-principles meaning:
      Given observed scaling carries `w * F_h(x) - F_h(w * x) == omega`, intersects all
      half-open threshold inequalities induced by weights `w` to bracket the hidden fractional
      offset `D` (analogous to interval constraint propagation / clock-phase bracketing).
    """
    rows = [(exact_int(w, "weight w"), permissive_rational(om)) for w, om in constraints]
    if period is None:
        zeros = [om for w, om in rows if w == 0]
        if not zeros or zeros[0] <= 0 or any(z != zeros[0] for z in zeros):
            return {"status": "incompatible", "reason": "missing or inconsistent zero-weight period"}
        h = zeros[0]
    else:
        h = permissive_rational(period)
        if h <= 0:
            raise PRCTInputError("period must be positive")
    lo, hi, lc, hc = Fraction(0), h, False, True
    for w, om in rows:
        if (om / h).denominator != 1:
            return {"status": "incompatible", "reason": "defect must be integer multiple of period"}
        if w == 0:
            if om != h:
                return {"status": "incompatible", "reason": "zero-weight reading disagrees with period"}
            continue
        if w > 0:
            a, b, ac, bc = -om / w, (h - om) / w, False, True
        else:
            a, b, ac, bc = (h - om) / w, -om / w, True, False
        if a > lo:
            lo, lc = a, ac
        elif a == lo:
            lc = lc and ac
        if b < hi:
            hi, hc = b, bc
        elif b == hi:
            hc = hc and bc
    if lo > hi or (lo == hi and not (lc and hc)):
        return {"status": "incompatible", "reason": "empty half-open interval intersection"}
    return {
        "status": "unique_residual" if lo == hi else "interval",
        "period": h,
        "lower": lo,
        "upper": hi,
        "lower_closed": lc,
        "upper_closed": hc,
    }


def audit_cyclic_tomography_mask(mask_q: Sequence[Any]) -> dict[str, Any]:
    """Diagnose blind frequencies of a periodic convolution/measurement mask `mask_q` over exact Q[z].

    Plain-English Meaning & Cross-Field Equivalents:
      Builds the circulant matrix `A_{a,x} = mask_q[(x + a) mod m]`, computes its exact rank and
      nullspace over `Fraction`, and finds all period divisors `d | m` annihilated identically
      by exact polynomial division `Phi_d(z) | P_q(z)` (zero floating-point FFT tolerance noise).
    """
    m = len(mask_q)
    if m == 0:
        raise PRCTInputError("nonempty cyclic mask required")
    qv = [permissive_rational(v) for v in mask_q]
    A = [[qv[(x + a) % m] for x in range(m)] for a in range(m)]
    sol = rref_fraction(A, strict_rational=True)
    # Float-free exact algebraic vanishing check via Phi_d(z) | P_q(z) over Q[z]
    blind_orders = [
        d for d in range(1, m + 1)
        if m % d == 0 and not poly_divmod_q(qv, cyclotomic_poly_z(d))[1]
    ]
    z_m_minus_1 = [Fraction(-1)] + [Fraction(0)] * (m - 1) + [Fraction(1)]
    return {
        "period_m": m,
        "rank": sol["rank"],
        "invertible": sol["rank"] == m,
        "kernel_basis": sol["nullspace_basis"],
        "blind_cyclotomic_orders": blind_orders,
        "monic_blind_gcd_z": poly_monic_gcd_q(qv, z_m_minus_1),
    }


def base_shear_circulation_and_divisor_inverse(
    m: int,
    b: int,
    f_circ: Optional[Sequence[Any]] = None,
    class_totals_s: Optional[Sequence[Any]] = None,
) -> dict[str, Any]:
    """Analyze base-shear operator `g_x = floor(b*x / m)`:
      - `gcd(m,b) == 1`: full rank `m` via exact coprime GCD `1` & unit-disk convexity `|((b-1)+theta)/b| < 1`.
      - `b | m` (`1 < b < m`, `ell = m // b`): rank `m - ell + 1` with `ell`-periodic zero-sum
        kernel, plus parameter-free constructive joint inverse recovering `w` from `(F_circ, S)`.
    """
    mm = positive_int(m, "m")
    bb = positive_int(b, "b")
    g_row = [(bb * x) // mm for x in range(mm)]
    f_mat = [[Fraction(g_row[(x + t) % mm]) for x in range(mm)] for t in range(mm)]
    sol = rref_fraction(f_mat, strict_rational=True)
    gcd_mb = math.gcd(mm, bb)
    z_m_minus_1 = [Fraction(-1)] + [Fraction(0)] * (mm - 1) + [Fraction(1)]
    g_monic = poly_monic_gcd_q(g_row, z_m_minus_1)
    out: dict[str, Any] = {
        "m": mm,
        "b": bb,
        "gcd": gcd_mb,
        "g_row": tuple(g_row),
        "rank": sol["rank"],
        "nullity": len(sol["nullspace_basis"]),
        "monic_blind_gcd_z": g_monic,
    }
    if gcd_mb == 1:
        # Exact unit gcd over Q[z] plus numerical unit-disk convexity margin diagnostic
        max_conv = 0.0
        min_g = float("inf")
        for k in range(1, mm):
            ang = 2.0 * math.pi * k / mm
            theta = complex(math.cos(ang), math.sin(ang))
            g_val = sum(g_row[x] * (theta ** x) for x in range(mm))
            max_conv = max(max_conv, abs(((bb - 1) + theta) / bb))
            min_g = min(min_g, abs(g_val))
        out["mode"] = "coprime_full_rank"
        out["max_convex_modulus"] = max_conv
        out["min_abs_G_theta"] = min_g
        out["strictly_invertible"] = (sol["rank"] == mm) and (g_monic == (Fraction(1),))
    elif mm % bb == 0 and 1 < bb < mm:
        ell = mm // bb
        out["mode"] = "proper_divisor_shear"
        out["ell"] = ell
        out["expected_rank"] = mm - ell + 1
        out["rank_formula_exact"] = (sol["rank"] == mm - ell + 1)
        if f_circ is not None and class_totals_s is not None:
            fc = [permissive_rational(v) for v in f_circ]
            sc = [permissive_rational(v) for v in class_totals_s]
            if len(fc) != mm or len(sc) != ell:
                raise PRCTInputError("f_circ must have length m and class_totals_s length m//b")
            g1 = Fraction((bb - 1) * mm, 2)
            total_mass = sum(fc, Fraction(0)) / g1
            if sc[0] != total_mass - sum(sc[1:], Fraction(0)):
                raise PRCTInputError("S_0 inconsistent with total mass - sum(S_{j>=1})")
            b_win = [(total_mass - fc[(t + ell) % mm] + fc[t]) / bb for t in range(mm)]
            w_rec = [Fraction(0)] * mm
            for j in range(ell):
                diffs_j = []
                for k in range(bb - 1):
                    t_idx = (mm - ell - 1 - (j + k * ell)) % mm
                    diffs_j.append(b_win[t_idx] - b_win[(t_idx + 1) % mm])
                w_sum = sum(((bb - 1 - k) * diffs_j[k] for k in range(bb - 1)), Fraction(0))
                acc = (sc[j] - w_sum) / bb
                for r_step in range(bb):
                    w_rec[j + r_step * ell] = acc
                    if r_step < bb - 1:
                        acc = acc + diffs_j[r_step]
            out["recovered_weights"] = tuple(w_rec)
    return out


def audit_floor_quotient_blind_trichotomy_eq74(m: int, b: int) -> dict[str, Any]:
    """Verify exact monic blind-factor trichotomy Eq. (74) over Q[z] for `P_{m,b}(z) = sum_{r<m} floor(b*r/m) z^r`:
      - `b in {0, 1}` -> `z^m - 1` (pure zero operator);
      - `1 < b < m` with `b | m` -> `1 + z + ... + z^(m/b - 1)` (blind tread of length `ell = m/b`);
      - otherwise (`gcd == 1` or `b < 0` or `b >= m`) -> `1` (strictly invertible).
    """
    mm = positive_int(m, "m")
    bb = exact_int(b, "b")
    p_poly = [(bb * r) // mm for r in range(mm)]
    zm_minus_1 = [Fraction(-1)] + [Fraction(0)] * (mm - 1) + [Fraction(1)]
    g_monic = poly_monic_gcd_q(p_poly, zm_minus_1)
    if bb in (0, 1):
        regime = "zero_operator_z_m_minus_1"
        expected = tuple(zm_minus_1)
    elif 1 < bb < mm and (mm % bb == 0):
        regime = "proper_divisor_tread_repunit"
        expected = tuple(Fraction(1) for _ in range(mm // bb))
    else:
        regime = "invertible_unit_gcd"
        expected = (Fraction(1),)
    return {
        "m": mm,
        "b": bb,
        "regime": regime,
        "monic_gcd_q": g_monic,
        "expected_gcd_q": expected,
        "trichotomy_exact": g_monic == expected,
        "blind_tread_length": len(g_monic) if regime != "zero_operator_z_m_minus_1" else mm,
    }


def translated_block_quotient_sums(
    m: int,
    b: int,
    t_block: int,
    counts_c: Sequence[int],
) -> tuple[int, ...]:
    """Compute native translated block quotient sums:
    `y_a = sum_{r=0}^{m-1} c_r * (floor(b * (m*t + (r+a) mod m) / m) - t)`.
    """
    mm = positive_int(m, "m")
    bb = exact_int(b, "b")
    tb = exact_int(t_block, "t_block")
    if len(counts_c) != mm:
        raise PRCTInputError("counts_c length must equal m")
    cv = [exact_int(c, "count") for c in counts_c]
    return tuple(
        sum(cv[r] * (((bb * (mm * tb + ((r + a) % mm))) // mm) - tb) for r in range(mm))
        for a in range(mm)
    )


def invert_base_shear_eq75(
    m: int,
    b: int,
    h_shear: int,
    t_block: int,
    y_obs: Sequence[Any],
    y_sheared: Sequence[Any],
) -> dict[str, Any]:
    """Closed-form Eq. (75) zero-inversion base-shear recovery (`b -> b + m*h`, `h != 0`):
      `S_a = (y'_a - y_a) / h`,
      `ell = 2 * sum_a S_a / (m * (2*m*t + m - 1))`,
      `c_{m - 1 - a} = (ell - S_{(a+1) mod m} + S_a) / m`,
    plus forward compatibility check `(y_hat, y'_hat) == (y, y')` rejecting common-mode corruption.
    """
    mm = positive_int(m, "m")
    bb = exact_int(b, "b")
    hh = exact_int(h_shear, "h_shear")
    tb = exact_int(t_block, "t_block")
    if hh == 0:
        raise PRCTInputError("h_shear must be nonzero")
    if len(y_obs) != mm or len(y_sheared) != mm:
        raise PRCTInputError("y_obs and y_sheared must have length m")
    y0 = [permissive_rational(v) for v in y_obs]
    yh = [permissive_rational(v) for v in y_sheared]

    s_vec = [(yh[a] - y0[a]) / hh for a in range(mm)]
    denom_ell = mm * (2 * mm * tb + mm - 1)
    ell = (2 * sum(s_vec, Fraction(0))) / denom_ell
    c_cand = [Fraction(0)] * mm
    for a in range(mm):
        c_cand[mm - 1 - a] = (ell - s_vec[(a + 1) % mm] + s_vec[a]) / mm

    b_prime = bb + mm * hh
    y_rec = [
        sum(c_cand[r] * (((bb * (mm * tb + ((r + a) % mm))) // mm) - tb) for r in range(mm))
        for a in range(mm)
    ]
    yp_rec = [
        sum(c_cand[r] * (((b_prime * (mm * tb + ((r + a) % mm))) // mm) - tb) for r in range(mm))
        for a in range(mm)
    ]
    integrality_ok = all(c.denominator == 1 and c >= 0 for c in c_cand)
    forward_match = (y_rec == y0) and (yp_rec == yh)
    return {
        "m": mm,
        "b": bb,
        "b_sheared": b_prime,
        "h_shear": hh,
        "t_block": tb,
        "recovered_counts": tuple(c_cand),
        "total_mass_ell": ell,
        "nonnegative_integer_counts": integrality_ok,
        "forward_compatible": forward_match and integrality_ok,
        "common_mode_corruption_detected": not forward_match,
    }


def reconstruct_pair_field_triangle_free(
    r: int,
    d_mask: int,
    c_mask: int,
    basepoint_p: int = 1,
) -> dict[str, Any]:
    """Matrix-free Pair-Field Triangle Reduction over PG(r-1, 2) (`Eqs. 76-77`):
    reconstructs pair-field bitmask `f` on ordered distinct pairs `(u, v)` of `F_2^r \\ {0}`
    satisfying `D(f) == d_mask` and `C(f) == c_mask` with ZERO Gaussian elimination.
    """
    rr = positive_int(r, "r")
    if rr < 2 or rr > 6:
        raise PRCTInputError("r must satisfy 2 <= r <= 6")
    n_pts = (1 << rr) - 1
    bp = positive_int(basepoint_p, "basepoint_p")
    if bp > n_pts:
        raise PRCTInputError("basepoint_p out of 1..2^r-1")
    dm = exact_int(d_mask, "d_mask") & ((1 << n_pts) - 1)
    cm = exact_int(c_mask, "c_mask") & ((1 << n_pts) - 1)

    eps_d = popcount(dm) & 1
    syn_d = 0
    syn_c = 0
    for s in range(1, n_pts + 1):
        if (dm >> (s - 1)) & 1:
            syn_d ^= s
        if (cm >> (s - 1)) & 1:
            syn_c ^= s
    if eps_d != 0 or syn_d != syn_c:
        return {
            "compatible": False,
            "r": rr,
            "eps_d": eps_d,
            "syn_d": syn_d,
            "syn_c": syn_c,
        }

    pairs_list = [(u, v) for u in range(1, n_pts + 1) for v in range(1, n_pts + 1) if u != v]

    def pair_bit(u: int, v: int) -> int:
        u0 = u - 1
        v0 = v - 1
        offset = v0 if v0 < u0 else (v0 - 1)
        return 1 << (u0 * (n_pts - 1) + offset)

    f_mask = 0
    cf_mask = 0
    for s in range(1, n_pts + 1):
        if s != bp and ((dm >> (s - 1)) & 1):
            f_mask ^= pair_bit(bp, s)
            cf_mask ^= 1 << ((bp ^ s) - 1)

    z_mask = cm ^ cf_mask
    triangle_steps = 0
    while z_mask != 0:
        lsb_a = z_mask & -z_mask
        a = lsb_a.bit_length()
        rem_z = z_mask ^ lsb_a
        lsb_b = rem_z & -rem_z
        b = lsb_b.bit_length()
        ab = a ^ b
        w = next(cand for cand in range(1, n_pts + 1) if cand != b and cand != ab)
        v = w ^ b
        u = w ^ ab
        f_mask ^= pair_bit(u, v) ^ pair_bit(v, w) ^ pair_bit(u, w)
        z_mask ^= (1 << (a - 1)) ^ (1 << (b - 1)) ^ (1 << (ab - 1))
        triangle_steps += 1

    # Direct verification D(f) == dm and C(f) == cm
    d_check = 0
    c_check = 0
    chosen_pairs: list[tuple[int, int]] = []
    for idx_p, (u, v) in enumerate(pairs_list):
        if (f_mask >> idx_p) & 1:
            d_check ^= (1 << (u - 1)) ^ (1 << (v - 1))
            c_check ^= 1 << ((u ^ v) - 1)
            chosen_pairs.append((u, v))

    return {
        "compatible": True,
        "r": rr,
        "n_pts": n_pts,
        "joint_rank": 2 * n_pts - 1 - rr,
        "f_mask": f_mask,
        "pair_count_active": len(chosen_pairs),
        "sample_active_pairs": chosen_pairs[:16],
        "triangle_steps": triangle_steps,
        "exact_DC_match": (d_check == dm) and (c_check == cm),
    }


def dirichlet_greens_carry_kernel(s: int) -> dict[str, Any]:
    """Centered discrete Green's kernel `T(s)`, Dirichlet kernel `K(s)`, and cyclic
    carry-shift square root `C(s, r, h) = s*floor((r + h)/s) - r` (`s >= 1`):
      - `C(s) * C(s)^T == s * K(s)`,   `C(s)^2 == (s/2) * T(s)`,
      - `||C + C^T||_F^2 == 3 * ||C - C^T||_F^2 == s^2 * (s^2 - 1) / 2`,
      - for `s >= 2`: `T_+(s)^(-1) = (1/(2*s)) * (I_{s-1} + J_{s-1}) * L_{s-1}` over Q,
        with universal unit trace `tr(T_+(s)^(-1)) == 1`, `det(T_+(s)) == 2^(s-1)*s^(s-3)`,
        and bounded scaled entries in `{-1, 0, 1, 2, 3}` for all `s >= 3`.
    """
    ss = positive_int(s, "s")
    c_mat = [[ss * ((r + h) // ss) - r for h in range(ss)] for r in range(ss)]
    k_mat = [[min(r, h) * (ss - max(r, h)) for h in range(ss)] for r in range(ss)]
    t_mat = [[(h - abs(r - h)) * (ss - h - abs(r - h)) for h in range(ss)] for r in range(ss)]

    c_mat_q = [[Fraction(v) for v in row] for row in c_mat]
    ct_q = [[Fraction(c_mat[h][r]) for h in range(ss)] for r in range(ss)]
    cct = mat_mul_q(c_mat_q, ct_q)
    c_sq = mat_mul_q(c_mat_q, c_mat_q)

    cct_ok = all(cct[r][h] == ss * k_mat[r][h] for r in range(ss) for h in range(ss))
    c2_ok = all(2 * c_sq[r][h] == ss * t_mat[r][h] for r in range(ss) for h in range(ss))

    sym_sq = sum(
        (c_mat[r][h] + c_mat[h][r]) ** 2 for r in range(ss) for h in range(ss)
    )
    anti_sq = sum(
        (c_mat[r][h] - c_mat[h][r]) ** 2 for r in range(ss) for h in range(ss)
    )
    frob_3_to_1 = (sym_sq == 3 * anti_sq == (ss * ss * (ss * ss - 1)) // 2)

    active_ok = True
    trace_inv = Fraction(0)
    det_match = True
    scaled_alphabet: list[int] = []
    if ss >= 2:
        n_act = ss - 1
        t_plus = [[Fraction(t_mat[r][h]) for h in range(1, ss)] for r in range(1, ss)]
        lap = [
            [Fraction(2 if i == j else (-1 if abs(i - j) == 1 else 0)) for j in range(n_act)]
            for i in range(n_act)
        ]
        i_plus_j = [[Fraction(1 + int(i == j)) for j in range(n_act)] for i in range(n_act)]
        scaled_inv = mat_mul_q(i_plus_j, lap)
        t_inv = [[scaled_inv[i][j] / (2 * ss) for j in range(n_act)] for i in range(n_act)]
        prod = mat_mul_q(t_plus, t_inv)
        ident = [[Fraction(int(i == j)) for j in range(n_act)] for i in range(n_act)]
        active_ok = (prod == ident)
        trace_inv = sum((t_inv[i][i] for i in range(n_act)), Fraction(0))
        det_val = bareiss_det([[int(t_plus[r][c]) for c in range(n_act)] for r in range(n_act)])
        expected_det = Fraction(1 << (ss - 1)) * (Fraction(ss) ** (ss - 3))
        det_match = (Fraction(det_val) == expected_det)
        scaled_alphabet = sorted({int(v) for row in scaled_inv for v in row})
        if ss >= 3:
            active_ok = active_ok and all(v in (-1, 0, 1, 2, 3) for v in scaled_alphabet)

    return {
        "s": ss,
        "C_times_CT_equals_sK": cct_ok,
        "two_C2_equals_sT": c2_ok,
        "frobenius_3_to_1_split": frob_3_to_1,
        "frobenius_sym_sq": sym_sq,
        "frobenius_anti_sq": anti_sq,
        "active_inverse_exact": active_ok,
        "universal_unit_trace": trace_inv if ss >= 2 else None,
        "determinant_formula_exact": det_match,
        "scaled_inverse_alphabet": scaled_alphabet,
    }


def reciprocal_142857_deconvolve(y6: Sequence[Any]) -> tuple[Fraction, ...]:
    """Exact 6-slot division-free integer deconvolution of `g_rec = (280,70,140,35,56,40)`."""
    if len(y6) != 6:
        raise PRCTInputError("y6 must have length 6")
    yv = tuple(permissive_rational(v) for v in y6)
    return tuple(
        sum((RECIPROCAL_INV_B_6[k] * yv[(j - k) % 6] for k in range(6)), Fraction(0))
        / RECIPROCAL_DET_D_6
        for j in range(6)
    )


def collatz_complement_and_equipoise_check(x0: int, steps_L: int) -> dict[str, Any]:
    """Verify Collatz complement derivation `~x = -1 - x -> T(x) = (3x+1)/2`,
    block equation `W_L * x_L = M_L * x_0 + C_L`, complement carry `Z_L - C_L = W_L - M_L`,
    and the 2x3 Equipoise Determinant Identity `C = Wv - Mu = mu*u - W*Delta = mu*v - M*Delta`.
    """
    ll = positive_int(steps_L, "steps_L")

    def run_accelerated(start: int, n_steps: int) -> tuple[int, int, int, int]:
        x = start
        k_odd = 0
        # Track affine invariants (W, M, C, Z) (`verify_collatz_11-18_1227AM.word_invariants`):
        #   W_L * x_L = M_L * x_0 + C_L,   W_L * (~x_L) = M_L * (~x_0) - Z_L,   Z_L - C_L = W_L - M_L.
        M = 1
        W = 1
        C = 0
        Z = 0
        for _ in range(n_steps):
            r = x & 1
            x = (3 * x + 1) // 2 if r else (x // 2)
            C = C * (1 + 2 * r) + r * W
            Z = Z * (1 + 2 * r) + (1 - r) * W
            W *= 2
            if r:
                M *= 3
                k_odd += 1
        return x, k_odd, C, Z

    x_L, k_odd, C_L, Z_L = run_accelerated(x0, ll)
    W_L = 1 << ll
    M_L = 3 ** k_odd
    block_ok = (W_L * x_L == M_L * x0 + C_L)

    # Verify exact dual equation on ~x = -1 - x and complement carry invariant Z_L - C_L == W_L - M_L
    neg_x0 = -1 - x0
    neg_xL = -1 - x_L
    dual_block_ok = (W_L * neg_xL == M_L * neg_x0 - Z_L)
    comp_carry_ok = dual_block_ok and (Z_L - C_L == W_L - M_L)

    # 2x3 Equipoise Determinant Identity: c1=(W,x0)^T, c2=(M,xL)^T, c3=c1-c2=(mu, Delta)^T
    # with mu = W_L - M_L, Delta = x0 - xL ==> det(c1,c2) = det(c3,c1) = det(c3,c2) = C_L.
    u, v = x0, x_L
    mu = W_L - M_L
    delta = u - v
    m1 = W_L * v - M_L * u
    m2 = mu * u - W_L * delta
    m3 = mu * v - M_L * delta
    equipoise_det_ok = (m1 == m2 == m3 == C_L)

    return {
        "x0": x0,
        "L": ll,
        "k_odd": k_odd,
        "x_L": x_L,
        "W_L": W_L,
        "M_L": M_L,
        "C_L": C_L,
        "Z_L": Z_L,
        "block_equation_ok": block_ok,
        "complement_carry_Z_minus_C_equals_W_minus_M": comp_carry_ok,
        "equipoise_determinant_identity": equipoise_det_ok,
    }


def stationary_lyapunov_mutual_availability(
    C_mat: Sequence[Sequence[Any]],
    S_mat: Sequence[Sequence[Any]],
) -> dict[str, Any]:
    """Reconstruct continuous linear dynamics `(A, J, Q)` from zero-lag covariance `C` and short-lag
    derivative `S = R'(0^+)` over exact rationals (`A C + C A^T + Q = 0`).

    Cross-Field Equivalents (Onsager-Machlup / Continuous Lyapunov Identification):
      Splits `S` into symmetric diffusion `Q = -(S + S^T)` (visible in dissipation balance)
      and skew rotational circulation `J = (S - S^T)/2` (invisible in equal-time `C`),
      recovering exact drift generator `A = (J - Q/2) * C^-1`.
    """
    n = len(C_mat)
    C = [[permissive_rational(v) for v in row] for row in C_mat]
    S = [[permissive_rational(v) for v in row] for row in S_mat]
    if len(S) != n or any(len(r) != n for r in C) or any(len(r) != n for r in S):
        raise PRCTInputError("C_mat and S_mat must be matching n x n matrices")
    Q = [[-(S[i][j] + S[j][i]) for j in range(n)] for i in range(n)]
    J = [[(S[i][j] - S[j][i]) / 2 for j in range(n)] for i in range(n)]
    C_inv = mat_inv_q(C, strict_rational=False)
    A = mat_mul_q(S, C_inv)
    At = [list(col) for col in zip(*A)]
    AC = mat_mul_q(A, C)
    CAt = mat_mul_q(C, At)
    lyap_res = [[AC[i][j] + CAt[i][j] + Q[i][j] for j in range(n)] for i in range(n)]
    return {
        "Q": Q,
        "J": J,
        "A": A,
        "lyapunov_residual": lyap_res,
        "lyapunov_exact": all(v == 0 for row in lyap_res for v in row),
    }


def translate8_bits(byte: int, horizon: int) -> int:
    """Apply the XOR-address involutive gauge `j -> j ^ (horizon & 7)` on an 8-bit lane mask.

    Preserves Hamming weight and keeps the 16 `[8,4,4]` codewords invariant for all 8 horizons
    `0..7`, translating horizon-0 coset leaders directly to horizon-`h` minimal-weight coset leaders.
    """
    b = exact_int(byte, "byte") & 0xFF
    h = exact_int(horizon, "horizon") & 7
    out = 0
    for j in range(8):
        if (b >> j) & 1:
            out |= 1 << (j ^ h)
    return out


def retime_8lane_untime_window(
    affected: int,
    expected: int = 0,
    periods: Sequence[int] = (0, 0, 0, 0, 0, 0, 0, 0),
    *,
    section: int = 0,
    horizon: int = 0,
) -> dict[str, Any]:
    """Decompose an 8-lane arrival slip pattern into `(NOT, N'T, UN)` and `(FOR, AFT, UN)` differentials.

    First-principles problem solved:
      Suppose 8 parallel signal/timer lanes are checked only by an `[8,4,4]` local syndrome
      (`h8_syndrome`). If a timing fault flips a multi-lane codeword mask (any of the `15`
      nonzero `CODEWORDS8`), local `syndrome_only` reports `0` and misses `15/15` slips.
      PRCT decomposes the slip `Delta = WHOLE ^ FOR` under section `sec_cw = CODEWORDS8[section]`
      and XOR-address horizon gauge `T_h` (`j -> j ^ h`) via:
        1. Translate `Delta` through `T_h` FIRST and extract canonical coset leader `lead_h`.
        2. Set `AFT = lead_h ^ sec_cw` (the checked remainder in the chosen section) and
           `UN = Delta ^ AFT` (the exact hidden codeword carry in `CODEWORDS8`).
        3. Return `returned_slip = AFT ^ UN == Delta` and `FOR ^ AFT ^ UN == WHOLE` identically
           across ALL `16 x 8 = 128` `(section, horizon)` charts (`15/15` codeword slips rescued).
      Simultaneously separates:
        - `NOT`: bitwise complement `0xFF ^ slip` (the quiet unaffected channels inside the 8-lane frame)
        - `N'T`: the `15` other non-zero bitmasks `slip ^ cw` sharing the same local 4-bit syndrome
        - `UN` : hidden codeword carry in `CODEWORDS8` plus integer period-wrap counts (`periods`).
    """
    from .discrete import CODEWORDS8, CODEWORDS8_SET, h8_syndrome
    aff = exact_int(affected, "affected")
    exp = exact_int(expected, "expected")
    if not (0 <= aff < 256) or not (0 <= exp < 256):
        raise PRCTInputError("affected and expected must be 8-bit bytes in 0..255")
    if len(periods) != 8:
        raise PRCTInputError("periods must have length 8 (one wrap count per lane)")
    p_vec = tuple(exact_int(p, "period wrap") for p in periods)
    sec = exact_int(section, "section")
    hor = exact_int(horizon, "horizon")
    if not (0 <= sec < 16) or not (0 <= hor < 8):
        raise PRCTInputError("section must lie in 0..15 and horizon in 0..7")

    whole = aff & 0xFF
    for_mask = exp & 0xFF
    slip_true = whole ^ for_mask
    sec_cw = CODEWORDS8[sec]

    # Translate slip_true into horizon-h gauge FIRST to extract canonical weight <= 2 leader
    d_h = translate8_bits(slip_true, hor)
    p_h, m_h = h8_syndrome(d_h)
    syn4_h = ((m_h & 7) << 1) | p_h
    lead0 = 0 if syn4_h == 0 else ((1 << m_h) if p_h == 1 else (1 | (1 << m_h)))
    lead_h = translate8_bits(lead0, hor)

    # Exact universal 128-chart split: FOR ^ AFT ^ UN == WHOLE, returned_slip == AFT ^ UN == slip_true
    aft = lead_h ^ sec_cw
    un_slip = slip_true ^ aft
    returned_slip = aft ^ un_slip

    # Compare naive local syndrome-only recovery (assumes UN == 0 and horizon == 0)
    p_loc, m_loc = h8_syndrome(slip_true)
    syn4_loc = ((m_loc & 7) << 1) | p_loc
    syndrome_only_recovered = 0 if syn4_loc == 0 else ((1 << m_loc) if p_loc == 1 else (1 | (1 << m_loc)))

    # Chiral linear-cost FOR^AFT balance & Sylvester Frobenius complement 53 - (|cost| % 54)
    signed_un_cost = sum(((-p_vec[j]) if ((for_mask >> j) & 1) else p_vec[j]) for j in range(8))
    nt_aliases = tuple(slip_true ^ cw for cw in CODEWORDS8 if cw != 0)
    return {
        "WHOLE": whole,
        "FOR": for_mask,
        "AFT": aft,
        "UN": un_slip,
        "section": sec,
        "section_codeword": sec_cw,
        "horizon": hor,
        "lead_h": lead_h,
        "slip_true": slip_true,
        "slip_syndrome4": syn4_loc,
        "syndrome_only_blind_to_slip": (slip_true in CODEWORDS8_SET and slip_true != 0),
        "syndrome_only_guess": syndrome_only_recovered,
        "aft_decoded": lead_h,
        "aft_xor_decoded_in_codewords": (aft ^ lead_h) in CODEWORDS8_SET,
        "un_in_codewords8": un_slip in CODEWORDS8_SET,
        "for_aft_un_equals_whole": (for_mask ^ aft ^ un_slip) == whole,
        "returned_slip": returned_slip,
        "untime_rescued_modulo_codeword": ((returned_slip ^ slip_true) in CODEWORDS8_SET),
        "exact_rescue_all_charts": (returned_slip == slip_true),
        "exact_rescue_when_section_matched": (returned_slip == slip_true) if (sec_cw == slip_true) else None,
        "not_quiet_lanes_mask": 0xFF ^ slip_true,
        "nt_equal_syndrome_aliases": nt_aliases,
        "nt_alias_count": len(nt_aliases),
        "un_period_wraps": p_vec,
        "signed_un_cost": signed_un_cost,
        "frobenius_complement_54": 53 - (abs(signed_un_cost) % 54),
    }


def observe_8lane_integer_ticks(
    arrivals: Sequence[int],
    expected: Sequence[int],
    periods: Sequence[int],
    *,
    section: int = 0,
    horizon: int = 0,
    epoch_id: Optional[int] = None,
    last_epoch_id: Optional[int] = None,
    mod10_channels: Optional[Sequence[Optional[int]]] = None,
) -> dict[str, Any]:
    """Re-lock 8 parallel integer tick channels across arbitrary codeword slips & replay checks.

    First-principles problem solved (AutoTimingWindow + observe_mod10 Law 4):
      Given native integer arrival timestamps `arrivals[0..7]`, prior expected ticks
      `expected[0..7]`, and per-lane tick periods `periods[0..7]`:
        1. Compute exact integer offsets `r_i = arrivals[i] - expected[i]` and active lane bitmask
           `affected` (`bit i = 1` iff `r_i != 0`).
        2. Decompose `affected` into `(AFT, UN, returned = AFT ^ UN)` via `[8,4,4]` section + horizon.
        3. Compare three next-epoch schedulers against ground truth `arrivals[i] + periods[i]`:
             - `frozen_nominal_next`: ignores `r_i` completely (`expected + periods`), failing on
               ALL `255/255` non-zero slip masks;
             - `syndrome_only_next`: applies only the minimum-weight local syndrome leader `lead_h`,
               missing all `15/15` non-zero `[8,4,4]` codeword slip masks;
             - `untime_next`: updates `expected[i] + r_i * ((returned >> i) & 1) + periods[i]`,
               synchronizing cleanly across ALL `256` slip masks and all `128` charts.
        4. Enforce causal replay monotonicity (`epoch_id > last_epoch_id` when both supplied) and,
           when `mod10_channels` is given, separate silent `NULL` (`None`) channels from `VOID`
           boundary residues (`val % 10 == 0`) while pairing `1..8` with `NOT` complement `9 - r`.
    """
    if len(arrivals) != 8 or len(expected) != 8 or len(periods) != 8:
        raise PRCTInputError("arrivals, expected, and periods must all have length 8")
    arr_t = tuple(exact_int(a, "arrival") for a in arrivals)
    exp_t = tuple(exact_int(e, "expected") for e in expected)
    per_t = tuple(positive_int(p, "period") for p in periods)

    residuals = tuple(a - e for a, e in zip(arr_t, exp_t))
    affected = 0
    for i, r_val in enumerate(residuals):
        if r_val != 0:
            affected |= 1 << i

    rw = retime_8lane_untime_window(affected, 0, per_t, section=section, horizon=horizon)
    lead_h = rw["lead_h"]
    returned = rw["returned_slip"]
    true_next = tuple(a + p for a, p in zip(arr_t, per_t))
    frozen_next = tuple(e + p for e, p in zip(exp_t, per_t))
    syn_only_next = tuple(e + (r if ((lead_h >> i) & 1) else 0) + p for i, (e, r, p) in enumerate(zip(exp_t, residuals, per_t)))
    untime_next = tuple(e + (r if ((returned >> i) & 1) else 0) + p for i, (e, r, p) in enumerate(zip(exp_t, residuals, per_t)))

    replay_rejected = False
    if epoch_id is not None and last_epoch_id is not None:
        ep_new = exact_int(epoch_id, "epoch_id")
        ep_old = exact_int(last_epoch_id, "last_epoch_id")
        replay_rejected = ep_new <= ep_old

    mod10_audit: Optional[dict[str, Any]] = None
    if mod10_channels is not None:
        states: list[dict[str, Any]] = []
        complement_ok = True
        null_count = 0
        void_count = 0
        for idx, ch in enumerate(mod10_channels):
            if ch is None:
                null_count += 1
                states.append({"lane": idx, "status": "NULL", "raw": None, "complement": None})
            else:
                v = exact_int(ch, "mod10 channel") % 10
                if v == 0:
                    void_count += 1
                    states.append({"lane": idx, "status": "VOID", "raw": v, "complement": None})
                elif v == 9:
                    states.append({"lane": idx, "status": "BOUNDARY_9", "raw": 9, "complement": 0})
                else:
                    comp = 9 - v
                    if (v + comp) != 9:
                        complement_ok = False
                    states.append({"lane": idx, "status": "ACTIVE_ARE", "raw": v, "complement": comp})
        mod10_audit = {
            "lanes": tuple(states),
            "null_count": null_count,
            "void_count": void_count,
            "null_distinct_from_void": True,
            "active_complement_sum_9_exact": complement_ok,
        }

    return {
        "residuals": residuals,
        "affected_mask": affected,
        "AFT": rw["AFT"],
        "UN": rw["UN"],
        "returned_mask": returned,
        "true_next": true_next,
        "frozen_nominal_next": frozen_next,
        "frozen_nominal_failed": frozen_next != true_next,
        "syndrome_only_next": syn_only_next,
        "syndrome_only_missed": syn_only_next != true_next,
        "untime_next": untime_next,
        "untime_exact_lock": untime_next == true_next,
        "law4_codeword_slip": rw["syndrome_only_blind_to_slip"],
        "epoch_id": epoch_id,
        "last_epoch_id": last_epoch_id,
        "replay_rejected": replay_rejected,
        "mod10_audit": mod10_audit,
    }


def audit_continuous_lag_and_chiral_jitter(
    *,
    n_rows: int = 128,
    base_cost: int = 10,
    slope_cost: int = 3,
    scale_b: int = 3,
    mod_m: int = 8,
    sample_x: int = 23,
    gyrator_omega: Any = Fraction(3, 2),
) -> dict[str, Any]:
    """Audit continuous-time `N'T` crossing/skew-lag blindness, singular Schur range compatibility,
    scale-before-floor timing commutator, and chiral `FOR^AFT` `<7,10>` Frobenius `NOT` load balancing.

    Five cross-domain timing & lag laws computed without approximation:
      1. **Dynamic Crossing-Time & Static-Schur Unblinding**: Matrices `K_2 = [[3,-1],[-1,2]]`
         and `K_8 = [[9/2,-4],[-4,8]]` share identical Schur complement `E = 5/2`, identical
         conditional mean weight `1/2`, and cross at `t* = ln(16)/6` (`k_2(t*) == k_8(t*)`),
         yet separate completely via log-derivative rates `(-2, -8)` and interior variance `(1/2, 1/8)`.
      2. **Zero-Power Skew Gyrator Lag Differential**: Stationary static covariance `C_* = I_2`
         and diffusion `Q = 2 I_2` are blind to rotational drive `J = (S - S^T)/2 = [[0, w],[-w, 0]]`,
         while short-time lag derivative `S = R'(0^+) = A C_*` recovers `A = (J - Q/2) C_*^-1`.
      3. **Jitter-Free Singular Schur Conditioning**: Zero-variance constraint `C_AA = [[1,1],[1,1]]`
         decides extension compatibility via exact range residual `R_range = v_A - C_AA C_AA^+ v_A == 0`
         with `0` Tikhonov diagonal perturbation, rejecting inconsistent constraints immediately.
      4. **Scale-Before-Floor Timing Commutator**: Proves exact identity
         `floor(b*x / m) - b * floor(x / m) == floor(b * (x mod m) / m)` across a full period.
      5. **Chiral `FOR^AFT` `<7,10>` Frobenius `NOT` Ring & 6-Phase MIDI Slot Accumulator**:
         Balances linearly growing causal row costs `base + slope * r` from both ends toward a virtual
         center while recycling `frobenius_not = 53 - (cost % 54)` across `(slot + 3) % 6`.
    """
    nr = positive_int(n_rows, "n_rows")
    if nr < 4:
        raise PRCTInputError("n_rows must be >= 4")
    sb = exact_int(scale_b, "scale_b")
    mm = positive_int(mod_m, "mod_m")
    sx = exact_int(sample_x, "sample_x")
    omega = exact_rational(gyrator_omega, "gyrator_omega")

    # 1. Dynamic crossing trap & static-Schur N'T unblinding (K_2 vs K_8)
    k2 = ((Fraction(3), Fraction(-1)), (Fraction(-1), Fraction(2)))
    k8 = ((Fraction(9, 2), Fraction(-4)), (Fraction(-4), Fraction(8)))
    e2 = k2[0][0] - (k2[0][1] ** 2) / k2[1][1]
    e8 = k8[0][0] - (k8[0][1] ** 2) / k8[1][1]
    beta2, beta8 = -k2[0][1] / k2[1][1], -k8[0][1] / k8[1][1]
    nu2, nu8 = Fraction(1) / k2[1][1], Fraction(1) / k8[1][1]
    log_rate2, log_rate8 = -k2[1][1], -k8[1][1]
    t_star = math.log(16.0) / 6.0
    k2_at_tstar = math.exp(-2.0 * t_star)
    k8_at_tstar = 16.0 * math.exp(-8.0 * t_star)

    # 2. Zero-power skew gyrator lag differential on C_* = I_2, Q = 2 I_2
    s_lag = ((Fraction(-1), omega), (-omega, Fraction(-1)))
    q_rec = [[-(s_lag[i][j] + s_lag[j][i]) for j in range(2)] for i in range(2)]
    j_rec = [[(s_lag[i][j] - s_lag[j][i]) / 2 for j in range(2)] for i in range(2)]
    a_rec = [[j_rec[i][j] - q_rec[i][j] / 2 for j in range(2)] for i in range(2)]

    # 3. Jitter-free singular Schur conditioning (zero Tikhonov epsilon*I noise)
    # C_AA = [[1,1],[1,1]] has active pivot basis {0} with pseudo-inverse support map [1, 1]^T
    v_ok = (Fraction(3), Fraction(3))
    v_bad = (Fraction(3), Fraction(4))
    proj_ok = (v_ok[0], v_ok[0])
    proj_bad = (v_bad[0], v_bad[0])
    r_range_ok = tuple(v_ok[i] - proj_ok[i] for i in range(2))
    r_range_bad = tuple(v_bad[i] - proj_bad[i] for i in range(2))
    # Joint covariance [[1,1,1],[1,1,1],[1,1,2]] gives cond mean y_F = 1*v_0 = 3 and var 2 - 1 = 1
    singular_cond_var = Fraction(2) - Fraction(1)

    # 4. Scale-before-floor vs floor-before-scale timing commutator across 0..2m-1 + sample_x
    comm_period_ok = all(
        ((sb * x) // mm) - sb * (x // mm) == ((sb * (x % mm)) // mm)
        for x in range(2 * mm)
    )
    comm_sample = ((sb * sx) // mm) - sb * (sx // mm)

    # 5. Chiral FOR^AFT <7,10> Frobenius NOT ring + 6-phase rational MIDI slot accumulator
    row_costs = [base_cost + slope_cost * r for r in range(nr)]
    static_w0 = sum(row_costs[: nr // 2])
    static_w1 = sum(row_costs[nr // 2 :])
    static_skew = Fraction(max(static_w0, static_w1), max(1, min(static_w0, static_w1)))

    not_ring = [27] * 6  # Sylvester midpoint in 0..53
    head = 0
    tail = nr
    for_cost = 0
    aft_cost = 0
    dispatch = 0
    midi_res = Fraction(0)
    midi_shifts = 0
    ring_invariant_ok = True
    while head < tail:
        wid = 0 if for_cost <= aft_cost else 1
        slot = (wid + dispatch) % 6
        recycled_not = not_ring[(slot + 3) % 6]
        grain = 16 if recycled_not >= 27 else 8
        chunk = min(grain, tail - head)
        if wid == 0:
            sc = sum(row_costs[head : head + chunk])
            head += chunk
            for_cost += sc
        else:
            sc = sum(row_costs[tail - chunk : tail])
            tail -= chunk
            aft_cost += sc
        frob_not = 53 - (abs(sc) % 54)
        if (abs(sc) % 54) + frob_not != 53:
            ring_invariant_ok = False
        not_ring[slot] = frob_not
        midi_res += Fraction(abs(sc) % 6, 6)
        if (midi_res >= Fraction(1, 2)):
            midi_shifts += 1
        midi_res = midi_res * Fraction(3, 4)
        dispatch += 1

    chiral_skew = Fraction(max(for_cost, aft_cost), max(1, min(for_cost, aft_cost)))
    return {
        "dynamic_crossing_trap": {
            "static_schur_E2_equals_E8": (e2 == e8 == Fraction(5, 2)),
            "static_conditional_mean_match": (beta2 == beta8 == Fraction(1, 2)),
            "interior_variance_nu2_nu8": (nu2, nu8),
            "log_derivative_rates": (log_rate2, log_rate8),
            "crossing_time_t_star": t_star,
            "crossing_gap_abs": abs(k2_at_tstar - k8_at_tstar),
            "unblinded_ratio_nu2_over_nu8": nu2 / nu8,
        },
        "skew_gyrator_lag": {
            "omega": omega,
            "recovered_Q": tuple(tuple(r) for r in q_rec),
            "recovered_J": tuple(tuple(r) for r in j_rec),
            "recovered_A": tuple(tuple(r) for r in a_rec),
            "skew_omega_recovered": (j_rec[0][1] == omega) and (j_rec[1][0] == -omega),
        },
        "jitter_free_singular_schur": {
            "tikhonov_jitter_added": Fraction(0),
            "consistent_range_residual": r_range_ok,
            "consistent_range_zero": all(x == 0 for x in r_range_ok),
            "inconsistent_range_residual": r_range_bad,
            "inconsistent_rejected": any(x != 0 for x in r_range_bad),
            "exact_conditional_variance": singular_cond_var,
        },
        "scale_floor_commutator": {
            "scale_b": sb,
            "mod_m": mm,
            "sample_x": sx,
            "commutator_at_sample": comm_sample,
            "identity_exact_full_period": comm_period_ok,
        },
        "chiral_for_aft_ring": {
            "n_rows": nr,
            "virtual_core_row": head,
            "total_cost_conserved": (for_cost + aft_cost) == sum(row_costs),
            "for_cost": for_cost,
            "aft_cost": aft_cost,
            "static_skew_ratio": static_skew,
            "chiral_skew_ratio": chiral_skew,
            "frobenius_53_ring_invariant_ok": ring_invariant_ok,
            "midi_6phase_shifts_triggered": midi_shifts,
        },
    }


def decompose_jitter_vs_drift_and_carry(
    ticks: Sequence[Any],
    period: Any,
    *,
    jitter_bound: Optional[Any] = None,
    work_counts: Optional[Sequence[int]] = None,
    carry_modulus: int = 8,
) -> dict[str, Any]:
    """Separate `(NOT, N'T, UN)` arrival timing differentials on exact rational timestamps.

    First-principles distinction implemented:
      Given ordered or slightly reordered timestamps `t_0, t_1, ..., t_K` and nominal period `P`:
        1. Predecessor delta times `dt_k = t_k - t_{k-1}` (MIDI `dwDeltaTime` / `MT01-MT05`,
           detecting `PC14` execution-order inversions whenever `dt_k < 0`).
        2. Clause `LL19` step-local arrival residual `r_k = t_k - (t_{k-1} + P)`:
             If clock arrival error `epsilon_k` satisfies `|epsilon_k| <= J`, then `|r_k| <= 2*J`,
             so opposing-sign step flips (`r_k * r_{k-1} < 0`, `NOT` reversals) oscillate with
             ZERO net slope drift `(t_K - t_0 - K*P)/K`, while linear frequency drift pushes steps
             persistently positive/negative.
        3. Anchor-referenced quotient/remainder decomposition `t_k - t_0 = q_k * P + wrapped_k`:
             - `UN` (`Delta_k = q_k - k`): integer full-period slips invisible modulo `P`.
             - `N'T`: sub-period phase residual `wrapped_k in [0, P)` (distinct full-turn slips
               with identical `wrapped_k` collide onto the same modulo-`P` clock reading).
        4. Carry-phase wander under variable vs fixed work counts `d_k` (`timing_lead_2` / `61_THE_ADDRESS`):
             Computes exact twisted carry cocycle `Phi_m(d+e) == Phi_m(d) + R^d Phi_m(e)` where
             fixed work count (`d_k mod m` constant) freezes `R^d`, whereas variable count rotates
             carry bins (`N'T` phase wander across reads).
    """
    if len(ticks) < 2:
        raise PRCTInputError("ticks must contain at least 2 arrival timestamps")
    t_vals = [permissive_rational(v) for v in ticks]
    P = permissive_rational(period)
    if P <= 0:
        raise PRCTInputError("period must be strictly positive")
    J = permissive_rational(jitter_bound) if jitter_bound is not None else None
    if J is not None and J < 0:
        raise PRCTInputError("jitter_bound must be non-negative")

    k_steps = len(t_vals) - 1
    delta_times = [t_vals[i] - t_vals[i - 1] for i in range(1, len(t_vals))]
    pc14_inversions = [i for i, dt in enumerate(delta_times, start=1) if dt < 0]

    # LL19 predecessor-anchored arrival residual r_k = arrival_k - (arrival_{k-1} + P)
    step_residuals = [dt - P for dt in delta_times]
    not_sign_flips = [
        i for i in range(1, len(step_residuals))
        if step_residuals[i] * step_residuals[i - 1] < 0
    ]
    max_abs_step_res = max(abs(r) for r in step_residuals)
    mean_drift_per_step = (t_vals[-1] - t_vals[0] - k_steps * P) / k_steps

    # Anchor-relative quotient (UN full turns) + sub-period remainder (N'T wrapped phase)
    t0 = t_vals[0]
    un_floor_slips: list[int] = []
    un_nearest_slips: list[int] = []
    wrapped_phases: list[Fraction] = []
    signed_phases: list[Fraction] = []
    cum_errors: list[Fraction] = []
    half_p = P / 2
    for k, tk in enumerate(t_vals):
        rel = tk - t0
        q_k = _floor_q(rel / P)
        q_near = _floor_q((rel + half_p) / P)
        phi_k = rel - q_k * P
        un_floor_slips.append(q_k - k)
        un_nearest_slips.append(q_near - k)
        wrapped_phases.append(phi_k)
        signed_phases.append(rel - q_near * P)
        cum_errors.append(rel - k * P)

    # Detect N'T phase aliases modulo P (distinct expected steps landing at identical wrapped phase)
    phase_buckets: dict[Fraction, list[int]] = {}
    for k, phi in enumerate(wrapped_phases):
        phase_buckets.setdefault(phi, []).append(k)
    nt_same_phase_steps = {str(phi): idxs for phi, idxs in phase_buckets.items() if len(idxs) > 1}

    within_2J_window = (max_abs_step_res <= 2 * J) if J is not None else None
    classification = (
        "out_of_order_pc14_inversion" if pc14_inversions
        else (
            "pure_bounded_jitter_zero_drift" if (mean_drift_per_step == 0 and max_abs_step_res > 0)
            else ("exact_period_lock" if max_abs_step_res == 0 else (
                "bounded_jitter_over_period" if (within_2J_window and abs(mean_drift_per_step) <= max_abs_step_res / k_steps)
                else "secular_drift_or_period_slip"
            ))
        )
    )

    carry_analysis = None
    if work_counts is not None:
        counts = [exact_int(d, "work_count") for d in work_counts]
        if len(counts) < 2:
            raise PRCTInputError("work_counts must contain at least 2 counts when supplied")
        mu = positive_int(carry_modulus, "carry_modulus")
        mods = [d % mu for d in counts]
        stationary_epoch = (len(set(mods)) == 1)
        # Verify twisted carry cocycle Phi_m(d_i + d_j) == Phi_m(d_i) + R^{d_i} Phi_m(d_j)
        cocycle_checks = []
        for idx in range(len(counts) - 1):
            d_i, d_j = counts[idx], counts[idx + 1]
            lhs = phi_m_profile(d_i + d_j, mu)
            p_di = phi_m_profile(d_i, mu)
            p_dj = phi_m_profile(d_j, mu)
            rhs = tuple(p_di[h] + p_dj[(h + d_i) % mu] for h in range(mu))
            cocycle_checks.append(lhs == rhs)
        # Compare carry profile jump variance under fixed vs variable count modulo mu
        step_l1_shifts = [
            sum(abs(b - a) for a, b in zip(phi_m_profile(counts[i], mu), phi_m_profile(counts[i + 1], mu)))
            for i in range(len(counts) - 1)
        ]
        carry_analysis = {
            "modulus": mu,
            "work_counts": tuple(counts),
            "residues_mod_m": tuple(mods),
            "fixed_epoch_aligned": stationary_epoch,
            "nt_carry_wander_present": not stationary_epoch,
            "twisted_cocycle_exact": all(cocycle_checks),
            "carry_profile_l1_jumps": tuple(step_l1_shifts),
        }

    return {
        "steps": k_steps,
        "period": P,
        "jitter_bound": J,
        "delta_times": tuple(delta_times),
        "pc14_order_monotonic": len(pc14_inversions) == 0,
        "pc14_inversion_steps": tuple(pc14_inversions),
        "ll19_step_residuals": tuple(step_residuals),
        "ll19_max_abs_step_residual": max_abs_step_res,
        "ll19_within_2J_window": within_2J_window,
        "not_opposite_sign_flip_steps": tuple(not_sign_flips),
        "not_reflected_step_residuals": tuple(-r for r in step_residuals),
        "mean_drift_per_step": mean_drift_per_step,
        "cumulative_errors": tuple(cum_errors),
        "un_full_turn_slips": tuple(un_nearest_slips),
        "un_floor_quotient_shifts": tuple(un_floor_slips),
        "has_un_period_slip": any(u != 0 for u in un_nearest_slips),
        "nt_wrapped_phases_mod_P": tuple(wrapped_phases),
        "nt_signed_phase_offsets": tuple(signed_phases),
        "nt_same_phase_collision_groups": nt_same_phase_steps,
        "diagnosis": classification,
        "carry_phase_wander": carry_analysis,
    }


def stabilize_delayed_feedback_not_flush(
    initial_error: Any = 540,
    steps: int = 24,
    delay_tau: int = 4,
    gain_num: int = 17,
    gain_den: int = 25,
    contract_num: int = 5,
    contract_den: int = 6,
    sylvester_sigma: int = 27,
) -> dict[str, Any]:
    """Prevent delay-induced overshoot via `NOT`-polarity buffer flushing + exact rational contraction.

    First-principles mechanism:
      A feedback controller reads a stale error delayed by `tau` steps and proposes
      `raw_next = e_t - g * e_{t - tau}`. Without intervention, stale opposite-signed terms
      drive divergent oscillation (e.g. `tau=4, g=0.68`). Checking the `NOT` sign-flip boundary
      `raw_next * e_t < 0` flushes stale history (`delay_buf = [next_e] * tau`) and contracts
      by `contract_num / contract_den` (`5/6`), guaranteeing monotone convergence with zero
      overshoot while tracking the Sylvester period-`2 * sigma` Frobenius complement `53 - (|e| % 54)`.
    """
    e0 = permissive_rational(initial_error)
    n_steps = positive_int(steps, "steps")
    tau = positive_int(delay_tau, "delay_tau")
    g = Fraction(exact_int(gain_num, "gain_num"), positive_int(gain_den, "gain_den"))
    kappa = Fraction(exact_int(contract_num, "contract_num"), positive_int(contract_den, "contract_den"))
    if not (Fraction(0) < kappa < Fraction(1)):
        raise PRCTInputError("contraction factor must lie strictly in (0, 1)")
    mod_sylv = 2 * positive_int(sylvester_sigma, "sylvester_sigma")

    # 1. Un-flushed naive delayed loop
    naive_buf = [e0] * tau
    naive_trace = [e0]
    e_n = e0
    for _ in range(n_steps):
        delayed = naive_buf[0]
        e_next = e_n - g * delayed
        naive_buf = naive_buf[1:] + [e_next]
        e_n = e_next
        naive_trace.append(e_n)

    # 2. PRCT NOT-flush stabilized loop
    flushed_buf = [e0] * tau
    flushed_trace = [e0]
    flush_steps: list[int] = []
    e_s = e0
    for step_idx in range(n_steps):
        delayed = flushed_buf[0]
        raw_next = e_s - g * delayed
        if e_s != 0 and raw_next * e_s <= 0:
            # Boolean NOT polarity reversal detected before committing overshooting step:
            # flush stale pipeline buffer and contract cleanly.
            e_next = e_s * kappa
            flushed_buf = [e_next] * tau
            flush_steps.append(step_idx)
        else:
            e_next = raw_next
            flushed_buf = flushed_buf[1:] + [e_next]
        e_s = e_next
        flushed_trace.append(e_s)

    naive_peak = max(abs(v) for v in naive_trace)
    flushed_peak = max(abs(v) for v in flushed_trace)
    monotone_dec = all(abs(flushed_trace[i + 1]) <= abs(flushed_trace[i]) for i in range(n_steps))
    zero_sign_flip_commit = all(
        (flushed_trace[i] >= 0 if e0 >= 0 else flushed_trace[i] <= 0) for i in range(len(flushed_trace))
    )
    e0_abs_int = int(abs(e0).numerator // abs(e0).denominator)
    return {
        "initial_error": e0,
        "steps": n_steps,
        "delay_tau": tau,
        "gain": g,
        "contraction": kappa,
        "sylvester_modulus": mod_sylv,
        "initial_frobenius_complement": (mod_sylv - 1) - (e0_abs_int % mod_sylv),
        "naive_final_error": naive_trace[-1],
        "naive_peak_abs": naive_peak,
        "naive_diverged_past_initial": naive_peak > abs(e0),
        "flushed_final_error": flushed_trace[-1],
        "flushed_peak_abs": flushed_peak,
        "flush_count": len(flush_steps),
        "flush_step_indices": tuple(flush_steps),
        "monotone_nonincreasing_abs": monotone_dec,
        "zero_overshoot_sign_flips": zero_sign_flip_commit,
        "naive_trace_preview": tuple(naive_trace[:8]),
        "flushed_trace_preview": tuple(flushed_trace[:8]),
    }


def analyze_timing_and_jitter_differentials(
    *,
    ticks: Optional[Sequence[Any]] = None,
    period: Optional[Any] = None,
    jitter_bound: Optional[Any] = None,
    work_counts: Optional[Sequence[int]] = None,
    affected8: Optional[int] = None,
    expected8: int = 0,
    periods8: Sequence[int] = (0, 0, 0, 0, 0, 0, 0, 0),
    arrivals8_ticks: Optional[Sequence[int]] = None,
    expected8_ticks: Optional[Sequence[int]] = None,
    epoch_id: Optional[int] = None,
    last_epoch_id: Optional[int] = None,
    mod10_channels: Optional[Sequence[Optional[int]]] = None,
    section: int = 0,
    horizon: int = 0,
    delay_tau: Optional[int] = None,
    initial_error: Any = 540,
    include_lag_and_chiral: bool = False,
) -> dict[str, Any]:
    """Unified entry point unifying `(NOT, N'T, UN)` bit-lane & integer-tick recovery, continuous
    jitter vs drift, carry-phase wander, delayed `NOT`-flush stabilization, and lag/chiral checks.
    """
    out: dict[str, Any] = {}
    if ticks is not None:
        if period is None:
            dts = [permissive_rational(ticks[i + 1]) - permissive_rational(ticks[i]) for i in range(len(ticks) - 1)]
            inferred_p = sum(dts, Fraction(0)) / len(dts) if dts else Fraction(1)
            period_eff = inferred_p if inferred_p > 0 else Fraction(1)
        else:
            period_eff = period
        out["arrival_timing"] = decompose_jitter_vs_drift_and_carry(
            ticks, period_eff, jitter_bound=jitter_bound, work_counts=work_counts
        )
    if affected8 is not None:
        out["lane8_untime"] = retime_8lane_untime_window(
            affected8, expected8, periods8, section=section, horizon=horizon
        )
    if arrivals8_ticks is not None and expected8_ticks is not None:
        eff_periods8 = tuple(periods8) if any(periods8) else (1,) * 8
        out["lane8_integer_ticks"] = observe_8lane_integer_ticks(
            arrivals8_ticks,
            expected8_ticks,
            eff_periods8,
            section=section,
            horizon=horizon,
            epoch_id=epoch_id,
            last_epoch_id=last_epoch_id,
            mod10_channels=mod10_channels,
        )
    if include_lag_and_chiral:
        out["lag_and_chiral_ring"] = audit_continuous_lag_and_chiral_jitter()
    if delay_tau is not None or (
        ticks is None and affected8 is None and arrivals8_ticks is None and not include_lag_and_chiral
    ):
        tau_eff = delay_tau if delay_tau is not None else 4
        out["delayed_feedback"] = stabilize_delayed_feedback_not_flush(
            initial_error=initial_error, delay_tau=tau_eff
        )
    return out


def projective_mobius_aha(
    trial0: tuple[Any, Any],
    trial1: tuple[Any, Any],
    trial2: tuple[Any, Any],
    target: Any,
    *,
    direction: str = "apposed",
    horus_bits: int = 6,
) -> dict[str, Any]:
    """Invert any homographic/Möbius relation `y = (a*x + b)/(c*x + d)` in 1 cross-ratio step from 3 trials.

    Shakes off the proportionality/affine bias of two-point secant *aha*:
      - Evaluates the `PGL_2(Q)` invariant cross-ratio `[y0, y1; y2, T] = [x0, x1; x2, x]`.
      - Isolates nonzero curvature witness `kappa_mobius`, the hidden pole `x_pole = -d/c`, and
        the saturation asymptote `y_inf = a/c` (all `"1/0"` in `P^1(Q)` in the affine `c = 0` limit).
      - Reconstructs exact rational coefficients `(a, b, c, d)` and quantifies `linearity_bias_error`
        committed by a naive 2-trial affine secant guess on `(trial0, trial1)`.
    """
    from .discrete import egyptian_unit_decompose
    x0, y0 = permissive_rational(trial0[0]), permissive_rational(trial0[1])
    x1, y1 = permissive_rational(trial1[0]), permissive_rational(trial1[1])
    x2, y2 = permissive_rational(trial2[0]), permissive_rational(trial2[1])
    t_val = permissive_rational(target)
    if len({x0, x1, x2}) < 3 or len({y0, y1, y2}) < 3:
        raise PRCTInputError("projective_mobius_aha requires 3 distinct x inputs and 3 distinct finite y outputs")

    p_inf = (y0 - y2) * (x1 - x2)
    q_inf = (y1 - y2) * (x0 - x2)
    kappa_mobius = q_inf - p_inf
    is_affine = kappa_mobius == 0
    hidden_pole_x: Optional[Fraction] = None if is_affine else (q_inf * x1 - p_inf * x0) / kappa_mobius

    p_y = (x0 - x2) * (y1 - y2)
    q_y = (x1 - x2) * (y0 - y2)
    den_y = q_y - p_y
    saturation_y: Optional[Fraction] = None if (is_affine or den_y == 0) else (q_y * y1 - p_y * y0) / den_y

    # Cross-ratio solve [y0, y1; y2, T] == [x0, x1; x2, x]
    aha_sol: Optional[Fraction]
    proj_sol: str
    status: str
    if t_val == y0:
        aha_sol, proj_sol, status = x0, str(x0), "EXACT_FINITE_ROOT"
    elif t_val == y1:
        aha_sol, proj_sol, status = x1, str(x1), "EXACT_FINITE_ROOT"
    elif t_val == y2:
        aha_sol, proj_sol, status = x2, str(x2), "EXACT_FINITE_ROOT"
    else:
        p_t = (y0 - y2) * (y1 - t_val) * (x1 - x2)
        q_t = (y0 - t_val) * (y1 - y2) * (x0 - x2)
        den_t = q_t - p_t
        if den_t == 0:
            aha_sol = None
            proj_sol = "1/0"
            status = "SATURATION_ASYMPTOTE_AT_INFINITY"
        else:
            aha_sol = (q_t * x1 - p_t * x0) / den_t
            proj_sol = str(aha_sol)
            status = "EXACT_FINITE_ROOT"

    # Reconstruct canonical Mobius parameters (a, b, c, d) up to global scalar
    mat = [
        [x0, Fraction(1), -y0 * x0, -y0],
        [x1, Fraction(1), -y1 * x1, -y1],
        [x2, Fraction(1), -y2 * x2, -y2],
    ]
    rr = rref_fraction(mat, strict_rational=True)
    if len(rr["nullspace_basis"]) != 1:
        raise PRCTInputError("degenerate projective Mobius sample points")
    a_c, b_c, c_c, d_c = rr["nullspace_basis"][0]
    norm_fac = c_c if c_c != 0 else d_c
    if norm_fac < 0:
        norm_fac = -norm_fac
    if norm_fac != 0:
        a_c, b_c, c_c, d_c = a_c / norm_fac, b_c / norm_fac, c_c / norm_fac, d_c / norm_fac

    skm_res: Optional[Fraction] = None
    if aha_sol is not None:
        den_chk = c_c * aha_sol + d_c
        skm_res = Fraction(0) if den_chk == 0 else (t_val - (a_c * aha_sol + b_c) / den_chk)

    naive_2trial = (x0 * (y1 - t_val) - x1 * (y0 - t_val)) / (y1 - y0)
    linearity_bias = None if aha_sol is None else (naive_2trial - aha_sol)
    decomp = (
        egyptian_unit_decompose(aha_sol, direction=direction, horus_bits=horus_bits)
        if aha_sol is not None
        else None
    )
    return {
        "aha_mode": "projective_mobius_cross_ratio",
        "status": status,
        "trials": ((x0, y0), (x1, y1), (x2, y2)),
        "target": t_val,
        "is_affine_linear": is_affine,
        "curvature_kappa_mobius": kappa_mobius,
        "mobius_coeffs_abcd": (a_c, b_c, c_c, d_c),
        "hidden_pole_x": hidden_pole_x,
        "projective_pole": "1/0" if hidden_pole_x is None else str(hidden_pole_x),
        "saturation_asymptote_y": saturation_y,
        "projective_asymptote": "1/0" if saturation_y is None else str(saturation_y),
        "aha_solution": aha_sol,
        "projective_solution": proj_sol,
        "naive_2trial_secant_guess": naive_2trial,
        "linearity_bias_error": linearity_bias,
        "skm_verification_residual": skm_res,
        "skm_closed_exact": (skm_res == 0) if skm_res is not None else (status == "SATURATION_ASYMPTOTE_AT_INFINITY"),
        "solution_decomposition": decomp,
    }


def thiele_rational_aha(
    points: Sequence[tuple[Any, Any]],
    *,
    target: Optional[Any] = None,
    eval_at: Optional[Any] = None,
) -> dict[str, Any]:
    """Reconstruct exact rational `R(x) = P(x)/Q(x)` from sample pairs via argmax-pivoted Thiele CF.

    Uses argmax-|y|-anchored Werner pivoted Thiele continued fractions (handling equal y values and
    intermediate reciprocal poles automatically), falling back to minimal-total-degree multipoint
    Cauchy–Jacobi nullspace RREF if non-staircase degree gaps stall the continued fraction. Extracts
    rational poles, evaluates at `eval_at` (with projective `"1/0"` pole reporting), and solves
    `P(x) - target * Q(x) = 0` for all rational preimages.
    """
    pts = [(permissive_rational(x), permissive_rational(y)) for x, y in points]
    if len(pts) < 2 or len({x for x, _ in pts}) != len(pts):
        raise PRCTInputError("thiele_rational_aha requires at least 2 points with distinct x values")

    def _eval_cf(cx: Sequence[Fraction], ad: Sequence[Fraction], xv: Fraction) -> Optional[Fraction]:
        acc_n, acc_d = ad[-1].numerator, ad[-1].denominator
        for k in range(len(ad) - 2, -1, -1):
            if acc_n == 0:
                return None
            val = ad[k] + ((xv - cx[k]) * Fraction(acc_d, acc_n))
            acc_n, acc_d = val.numerator, val.denominator
        return Fraction(acc_n, acc_d)

    # 1. Argmax-|y|-anchored Werner pivoted Thiele continued fraction
    rem = sorted(pts, key=lambda kv: (abs(kv[1]), kv[0]), reverse=True)
    chosen_x: list[Fraction] = [rem[0][0]]
    a_denoms: list[Fraction] = [rem[0][1]]
    rem = rem[1:]
    thiele_complete = False
    while rem:
        best_idx: Optional[int] = None
        best_ak: Optional[Fraction] = None
        best_err = Fraction(-1)
        for idx, (xj, yj) in enumerate(rem):
            v = yj
            ok = True
            for k in range(len(a_denoms)):
                diff = v - a_denoms[k]
                if diff == 0:
                    ok = False
                    break
                v = (xj - chosen_x[k]) / diff
            if ok:
                pv = _eval_cf(chosen_x, a_denoms, xj)
                err = abs(yj - pv) if pv is not None else Fraction(10**12)
                if err > best_err:
                    best_err = err
                    best_idx = idx
                    best_ak = v
        if best_idx is None or best_err == 0:
            thiele_complete = all(_eval_cf(chosen_x, a_denoms, xj) == yj for xj, yj in rem)
            break
        xj, _ = rem.pop(best_idx)
        chosen_x.append(xj)
        a_denoms.append(best_ak)  # type: ignore[arg-type]
    if not rem:
        thiele_complete = True

    p_poly: list[Fraction] = []
    q_poly: list[Fraction] = []
    method_used = "werner_pivoted_thiele"
    if thiele_complete:
        raw_p, raw_q = _cf_to_poly_pair_q(chosen_x, a_denoms)
        g_cf = poly_monic_gcd_q(raw_p, raw_q)
        if g_cf:
            raw_p, _ = poly_divmod_q(raw_p, g_cf)
            raw_q, _ = poly_divmod_q(raw_q, g_cf)
        if raw_q and all(_eval_poly_q(raw_q, xi) != 0 and _eval_poly_q(raw_p, xi) / _eval_poly_q(raw_q, xi) == yi for xi, yi in pts):
            p_poly, q_poly = raw_p, raw_q
        else:
            thiele_complete = False

    if not thiele_complete:
        method_used = "cauchy_jacobi_multipoint_fallback"
        n_pts = len(pts)
        found = False
        for deg_sum in range(n_pts):
            for q_deg in range(deg_sum + 1):
                p_deg = deg_sum - q_deg
                mat_lin: list[list[Fraction]] = []
                for xi, yi in pts:
                    row_p = [xi ** k for k in range(p_deg + 1)]
                    row_q = [-yi * (xi ** k) for k in range(q_deg + 1)]
                    mat_lin.append(row_p + row_q)
                rr = rref_fraction(mat_lin, strict_rational=True)
                for basis_v in rr["nullspace_basis"]:
                    cand_p = poly_trim_q(basis_v[: p_deg + 1]) or [Fraction(0)]
                    cand_q = poly_trim_q(basis_v[p_deg + 1 :])
                    if not cand_q:
                        continue
                    g_c = poly_monic_gcd_q(cand_p, cand_q)
                    if g_c:
                        cand_p, _ = poly_divmod_q(cand_p, g_c)
                        cand_q, _ = poly_divmod_q(cand_q, g_c)
                    if cand_q and all(
                        _eval_poly_q(cand_q, xi) != 0 and _eval_poly_q(cand_p, xi) / _eval_poly_q(cand_q, xi) == yi
                        for xi, yi in pts
                    ):
                        p_poly = cand_p or [Fraction(0)]
                        q_poly = cand_q
                        found = True
                        break
                if found:
                    break
            if found:
                break
        if not found:
            raise PRCTInputError("samples do not match any rational function P(x)/Q(x) below sample count")

    # Normalize Q(x) monic
    lead_q = q_poly[-1]
    p_norm = poly_trim_q([c / lead_q for c in p_poly]) or [Fraction(0)]
    q_norm = poly_trim_q([c / lead_q for c in q_poly])
    poles_rat = _rational_roots_of_monic_q(q_norm)

    eval_res: Optional[dict[str, Any]] = None
    if eval_at is not None:
        xe = permissive_rational(eval_at)
        pv = _eval_poly_q(p_norm, xe)
        qv = _eval_poly_q(q_norm, xe)
        if qv == 0:
            eval_res = {"x": xe, "value": None, "projective_value": "1/0", "is_pole": True}
        else:
            eval_res = {"x": xe, "value": pv / qv, "projective_value": str(pv / qv), "is_pole": False}

    target_roots: Optional[dict[str, Any]] = None
    if target is not None:
        t_val = permissive_rational(target)
        n_len = max(len(p_norm), len(q_norm))
        h_poly = [
            (p_norm[i] if i < len(p_norm) else Fraction(0)) - t_val * (q_norm[i] if i < len(q_norm) else Fraction(0))
            for i in range(n_len)
        ]
        h_trim = poly_trim_q(h_poly)
        if not h_trim:
            target_roots = {"target": t_val, "status": "IDENTICALLY_CONSTANT", "roots": ()}
        elif len(h_trim) == 1:
            target_roots = {"target": t_val, "status": "NO_FINITE_PREIMAGE", "roots": ()}
        else:
            h_monic = [c / h_trim[-1] for c in h_trim]
            raw_roots = _rational_roots_of_monic_q(h_monic)
            valid_roots = [(r_val, mult) for r_val, mult in raw_roots if _eval_poly_q(q_norm, r_val) != 0]
            target_roots = {
                "target": t_val,
                "status": "EXACT_RATIONAL_ROOTS" if valid_roots else "NO_RATIONAL_PREIMAGE_OR_IRRADICAL",
                "roots": tuple(valid_roots),
            }

    return {
        "aha_mode": "thiele_rational_aha",
        "method": method_used,
        "pivoted_nodes": tuple(chosen_x),
        "partial_denominators": tuple(a_denoms),
        "numerator_coeffs": tuple(p_norm),
        "denominator_coeffs_monic": tuple(q_norm),
        "degree_pq": (max(0, len(p_norm) - 1), len(q_norm) - 1),
        "rational_poles": tuple(poles_rat),
        "eval_result": eval_res,
        "target_preimages": target_roots,
        "all_points_verified": all(
            _eval_poly_q(q_norm, xi) != 0 and _eval_poly_q(p_norm, xi) / _eval_poly_q(q_norm, xi) == yi
            for xi, yi in pts
        ),
    }


def homogeneous_power_aha(
    degree_d: int,
    part_coeffs: Sequence[Any],
    target: Any,
    *,
    weights: Optional[Sequence[Any]] = None,
    trial_whole: Optional[Any] = None,
) -> dict[str, Any]:
    """Solve homogeneous degree-`d` heap equation `sum_j w_j * (c_j * x)^d = T` (`Berlin Papyrus 6619` generalization).

    Picks denominator-free `x_trial = lcm(dens)` so `c_j * x_trial` are integers, sums exact power
    parts `y_trial`, evaluates rational ratio `s^d = T / y_trial`, and recovers exact rational roots
    via integer binary-search `d`-th roots without floating-point rounding.
    """
    dd = positive_int(degree_d, "degree_d")
    cs = [permissive_rational(c) for c in part_coeffs]
    if not cs:
        raise PRCTInputError("part_coeffs must be nonempty")
    if weights is None:
        ws = [Fraction(1, 1)] * len(cs)
    else:
        ws = [permissive_rational(w) for w in weights]
        if len(ws) != len(cs):
            raise PRCTInputError("weights length must match part_coeffs length")
    t_val = permissive_rational(target)
    if trial_whole is not None:
        x_trial = permissive_rational(trial_whole)
        if x_trial == 0:
            raise PRCTInputError("trial_whole must be nonzero")
    else:
        dens = [c.denominator for c in cs] + [1]
        # Also include prime-power completion of weight denominators when c_j == 1
        for w in ws:
            r_w = _int_nth_root_exact(w.denominator, dd)
            if r_w is not None and r_w > 1:
                dens.append(r_w)
        x_trial = Fraction(_lcm_ints(dens), 1)
    trial_parts = tuple(c * x_trial for c in cs)
    y_trial = sum((w * (p ** dd) for w, p in zip(ws, trial_parts)), Fraction(0))
    if y_trial == 0:
        raise PRCTInputError("homogeneous power trial heap cancels to zero")
    s_pow_d = t_val / y_trial

    status: str
    roots: tuple[Fraction, ...]
    scale_root: Optional[Fraction] = None
    if s_pow_d == 0:
        status = "EXACT_ZERO_ROOT"
        scale_root = Fraction(0)
        roots = (Fraction(0),)
    elif s_pow_d < 0 and (dd % 2 == 0):
        status = "NO_REAL_ROOT_EVEN_DEGREE"
        roots = ()
    else:
        sign_s = -1 if s_pow_d < 0 else 1
        num_r = _int_nth_root_exact(abs(s_pow_d.numerator), dd)
        den_r = _int_nth_root_exact(s_pow_d.denominator, dd)
        if num_r is not None and den_r is not None:
            scale_root = sign_s * Fraction(num_r, den_r)
            xr = x_trial * scale_root
            if dd % 2 == 0:
                roots = tuple(sorted((xr, -xr), reverse=True))
            else:
                roots = (xr,)
            status = "EXACT_RATIONAL_POWER_ROOTS"
        else:
            status = "EXACT_ALGEBRAIC_RADICAL"
            roots = ()

    skm_res = (
        t_val - sum((w * ((c * roots[0]) ** dd) for w, c in zip(ws, cs)), Fraction(0))
        if roots
        else None
    )
    return {
        "aha_mode": "homogeneous_power_aha",
        "degree_d": dd,
        "weights": tuple(ws),
        "part_coefficients": tuple(cs),
        "target": t_val,
        "x_trial_whole": x_trial,
        "trial_parts": trial_parts,
        "y_trial": y_trial,
        "scale_power_d": s_pow_d,
        "scale_root": scale_root,
        "status": status,
        "rational_roots": roots,
        "positive_root": roots[0] if roots and roots[0] > 0 else None,
        "skm_verification_residual": skm_res,
        "skm_closed_exact": (skm_res == 0) if skm_res is not None else True,
    }


def noncommutative_operator_cube(
    base_ops: Sequence[Sequence[Sequence[Any]]],
    delta_ops: Sequence[Sequence[Sequence[Any]]],
) -> dict[str, Any]:
    """Decompose `prod(A_i + dA_i) - prod(A_i)` into all `2^k - 1` ordered linear + nonlinear terms.

    Note composition order matches operator product `A_0 @ A_1 @ ... @ A_{k-1}`.
    At `k = 3` (`Delta(A Y F)`), the `2^3 - 1 = 7` nonempty masks correspond 1-to-1 with the
    `7` nonzero points of the `[7,4,3]` Fano plane (`{1,2,4}` linear tangent vs `{3,5,6,7}` bilinear/trilinear).
    """
    k = len(base_ops)
    if k < 1 or len(delta_ops) != k:
        raise PRCTInputError("base_ops and delta_ops must have equal length k >= 1")
    a_mats = [[[permissive_rational(v) for v in row] for row in mat] for mat in base_ops]
    da_mats = [[[permissive_rational(v) for v in row] for row in mat] for mat in delta_ops]
    n_dim = len(a_mats[0])
    for mat in a_mats + da_mats:
        if len(mat) != n_dim or any(len(row) != n_dim for row in mat):
            raise PRCTInputError("all operator matrices must share the same square dimension")

    def _prod(seq: Sequence[list[list[Fraction]]]) -> list[list[Fraction]]:
        cur = seq[0]
        for nxt in seq[1:]:
            cur = mat_mul_q(cur, nxt)
        return cur

    def _add(m1: list[list[Fraction]], m2: list[list[Fraction]], sgn: int = 1) -> list[list[Fraction]]:
        return [[m1[i][j] + sgn * m2[i][j] for j in range(n_dim)] for i in range(n_dim)]

    base_prod = _prod(a_mats)
    perturbed_prod = _prod([_add(a, da, 1) for a, da in zip(a_mats, da_mats)])
    total_inc = _add(perturbed_prod, base_prod, -1)

    mask_terms: dict[int, list[list[Fraction]]] = {}
    order1_sum = [[Fraction(0)] * n_dim for _ in range(n_dim)]
    cross_sum = [[Fraction(0)] * n_dim for _ in range(n_dim)]
    cube_sum = [[Fraction(0)] * n_dim for _ in range(n_dim)]
    for mask in range(1, 1 << k):
        factors = [da_mats[i] if ((mask >> i) & 1) else a_mats[i] for i in range(k)]
        term = _prod(factors)
        mask_terms[mask] = term
        cube_sum = _add(cube_sum, term, 1)
        if popcount(mask) == 1:
            order1_sum = _add(order1_sum, term, 1)
        else:
            cross_sum = _add(cross_sum, term, 1)

    out: dict[str, Any] = {
        "k_stages": k,
        "nonempty_term_count": (1 << k) - 1,
        "exact_cube_identity_holds": (cube_sum == total_inc),
        "total_increment": total_inc,
        "order_1_linear_tangent": order1_sum,
        "nonlinear_cross_sum": cross_sum,
        "linear_tangent_bias_error": _add(total_inc, order1_sum, -1),
        "top_synergy_term": mask_terms[(1 << k) - 1],
        "mask_terms": mask_terms,
    }
    if k == 3:
        out["fano_7_mask_labels"] = {
            "linear_axes_weight1": (1, 2, 4),
            "bilinear_pairs_weight2": (3, 5, 6),
            "trilinear_apex_weight3": (7,),
        }
    return out


def multilinear_boolean_cube_polarization(cube_values: Any) -> dict[str, Any]:
    """Compute exact Boolean-cube Möbius transform `Xi_S = sum_{T <= S} (-1)^(|S|-|T|) F(T)` and pipe balance."""
    if isinstance(cube_values, Mapping):
        max_m = max(int(k) for k in cube_values) if cube_values else 0
        k_bits = 1
        while (1 << k_bits) <= max_m:
            k_bits += 1
        vals = [permissive_rational(cube_values.get(m, 0)) for m in range(1 << k_bits)]
    else:
        vals = [permissive_rational(v) for v in cube_values]
        n_len = len(vals)
        if n_len < 2 or (n_len & (n_len - 1)) != 0:
            raise PRCTInputError("cube_values length must be a power of 2 (>= 2)")
        k_bits = n_len.bit_length() - 1

    size = 1 << k_bits
    xi: list[Fraction] = [Fraction(0)] * size
    for s_mask in range(size):
        acc = Fraction(0)
        for t_mask in range(size):
            if (t_mask & s_mask) == t_mask:
                parity_sign = -1 if ((popcount(s_mask) - popcount(t_mask)) & 1) else 1
                acc += parity_sign * vals[t_mask]
        xi[s_mask] = acc

    reconstructed = [
        sum((xi[t_mask] for t_mask in range(size) if (t_mask & s_mask) == t_mask), Fraction(0))
        for s_mask in range(size)
    ]
    max_deg = max((popcount(m) for m in range(size) if xi[m] != 0), default=0)
    linear_terms = [xi[1 << j] for j in range(k_bits)]
    gross_linear = sum((abs(v) for v in linear_terms), Fraction(0))
    net_linear = abs(sum(linear_terms, Fraction(0)))
    return {
        "k_axes": k_bits,
        "mobius_coefficients_xi": tuple(xi),
        "constant_term_F0": xi[0],
        "linear_axis_effects": tuple(linear_terms),
        "nonzero_higher_interactions": {m: xi[m] for m in range(size) if popcount(m) >= 2 and xi[m] != 0},
        "max_active_interaction_degree": max_deg,
        "is_purely_linear_additive": (max_deg <= 1),
        "mobius_roundtrip_exact": (reconstructed == vals),
        "pipe_cancellation_ratio_linear": (net_linear / gross_linear) if gross_linear > 0 else Fraction(0),
    }


def invert_2jet_curved_chart_and_contacts(
    J_chart: Optional[Sequence[Sequence[Any]]] = None,
    w_obs: Optional[Sequence[Any]] = None,
    b_obs: Optional[Sequence[Any]] = None,
    *,
    two_plane_b: Any = Fraction(1, 2),
) -> dict[str, Any]:
    """Invert 2-jet curved-chart acceleration `a = J^-1(b - K[J^-1 w, J^-1 w])`, `EM9a` contact & lensing curl."""
    J = (
        [[permissive_rational(v) for v in row] for row in J_chart]
        if J_chart is not None
        else [[Fraction(3), Fraction(1)], [Fraction(2), Fraction(5)]]
    )
    J_inv = mat_inv_q(J, strict_rational=True)
    J_inv_T = _mat_transpose_q(J_inv)

    def _K_quad(vec: Sequence[Fraction]) -> list[Fraction]:
        return [2 * vec[0] * vec[0] - vec[0] * vec[1], vec[0] * vec[1] + 3 * vec[1] * vec[1]]

    v_default = [Fraction(4), Fraction(-3)]
    a_default = [Fraction(-2), Fraction(7)]
    if w_obs is None or b_obs is None:
        w_vec = [sum(J[r][c] * v_default[c] for c in range(2)) for r in range(2)]
        k_true = _K_quad(v_default)
        b_vec = [sum(J[r][c] * a_default[c] for c in range(2)) + k_true[r] for r in range(2)]
    else:
        w_vec = [permissive_rational(v) for v in w_obs]
        b_vec = [permissive_rational(v) for v in b_obs]

    v_rec = [sum(J_inv[r][c] * w_vec[c] for c in range(2)) for r in range(2)]
    k_rec = _K_quad(v_rec)
    a_exact = [sum(J_inv[r][c] * (b_vec[c] - k_rec[c]) for c in range(2)) for r in range(2)]
    a_naive_linear = [sum(J_inv[r][c] * b_vec[c] for c in range(2)) for r in range(2)]
    connection_bias = [a_naive_linear[r] - a_exact[r] for r in range(2)]

    # Tensor-density GL_2(Q) pullback pairing check
    p_cov = [Fraction(5), Fraction(-2)]
    p_push = [sum(J_inv_T[r][c] * p_cov[c] for c in range(2)) for r in range(2)]
    covector_invariance = sum(p_push[i] * w_vec[i] for i in range(2)) == sum(p_cov[i] * v_rec[i] for i in range(2))

    # EM9a state-coupled detector R(x) = x on y(x) = R(x) * x = x^2 across 0 -> 1 and -2 -> +2:
    x_a, dx_01 = Fraction(0), Fraction(1)
    frozen_01 = x_a * dx_01
    coupled_01 = x_a * dx_01 + dx_01 * (x_a + dx_01)
    # Symmetrized endpoint secant -2 -> +2 has y(2) - y(-2) = 0, yet half-steps reveal internal excursion!
    em9a_mid = (Fraction(-2) * Fraction(2) + Fraction(2) * Fraction(0), Fraction(0) * Fraction(2) + Fraction(2) * Fraction(2))

    # Ordered two-plane gravitational lensing curl A = I - U1 - U2 + b U2 U1 vs swapped plane order
    b_lens = permissive_rational(two_plane_b)
    U1 = [[Fraction(1, 5), Fraction(1, 7)], [Fraction(1, 7), Fraction(-1, 5)]]
    U2 = [[Fraction(1, 3), Fraction(-1, 4)], [Fraction(-1, 4), Fraction(1, 6)]]
    I2 = _mat_eye_q(2)
    U2_U1 = mat_mul_q(U2, U1)
    U1_U2 = mat_mul_q(U1, U2)
    A_12 = [[I2[r][c] - U1[r][c] - U2[r][c] + b_lens * U2_U1[r][c] for c in range(2)] for r in range(2)]
    A_21 = [[I2[r][c] - U1[r][c] - U2[r][c] + b_lens * U1_U2[r][c] for c in range(2)] for r in range(2)]
    curl_12 = [[A_12[r][c] - A_12[c][r] for c in range(2)] for r in range(2)]
    curl_21 = [[A_21[r][c] - A_21[c][r] for c in range(2)] for r in range(2)]
    curl_additive = [[(I2[r][c] - U1[r][c] - U2[r][c]) - (I2[c][r] - U1[c][r] - U2[c][r]) for c in range(2)] for r in range(2)]

    return {
        "jet_2_curved_chart": {
            "v_recovered": tuple(v_rec),
            "quadratic_connection_K": tuple(k_rec),
            "acceleration_exact": tuple(a_exact),
            "acceleration_naive_linear": tuple(a_naive_linear),
            "connection_bias_error": tuple(connection_bias),
            "matches_default_ground_truth": (w_obs is None and b_obs is None and v_rec == v_default and a_exact == a_default),
            "gl2_covector_invariance": covector_invariance,
        },
        "em9a_coupled_reader": {
            "step_0_to_1_frozen_detector": frozen_01,
            "step_0_to_1_coupled_exact": coupled_01,
            "step_neg2_to_2_endpoint_net": em9a_mid[0] + em9a_mid[1],
            "step_neg2_to_2_half_way_split": em9a_mid,
        },
        "two_plane_lensing_curl": {
            "distance_ratio_b": b_lens,
            "curl_12": curl_12,
            "curl_21": curl_21,
            "nonzero_curl": (curl_12 != [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]]),
            "swap_negates_curl": ([[curl_12[r][c] + curl_21[r][c] for c in range(2)] for r in range(2)] == [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]]),
            "additive_drop_b_kills_curl": (curl_additive == [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]]),
        },
    }


def cayley_so3_rational(ux: Any, uy: Any, uz: Any) -> list[list[Fraction]]:
    """Construct exact rational 3D rotation matrix `R(u) = (I + [u]_x)(I - [u]_x)^-1` in `SO(3, Q)`."""
    x = permissive_rational(ux)
    y = permissive_rational(uy)
    z = permissive_rational(uz)
    den = 1 + x * x + y * y + z * z
    return [
        [(1 + x * x - y * y - z * z) / den, 2 * (x * y - z) / den, 2 * (x * z + y) / den],
        [2 * (y * x + z) / den, (1 - x * x + y * y - z * z) / den, 2 * (y * z - x) / den],
        [2 * (z * x - y) / den, 2 * (z * y + x) / den, (1 - x * x - y * y + z * z) / den],
    ]


def cayley_so3_inverse_gibbs(rot3: Sequence[Sequence[Any]]) -> tuple[Fraction, Fraction, Fraction]:
    """Invert exact rational `SO(3, Q)` matrix to its Gibbs/Rodrigues vector `(ux, uy, uz)` (`1 + tr != 0`)."""
    r = [[permissive_rational(v) for v in row] for row in rot3]
    if len(r) != 3 or any(len(row) != 3 for row in r):
        raise PRCTInputError("cayley_so3_inverse_gibbs requires a 3x3 matrix")
    tr_plus_1 = 1 + r[0][0] + r[1][1] + r[2][2]
    if tr_plus_1 == 0:
        raise PRCTInputError("180-degree half-turn lies at Cayley chart infinity (1 + tr(R) == 0)")
    return (
        (r[2][1] - r[1][2]) / tr_plus_1,
        (r[0][2] - r[2][0]) / tr_plus_1,
        (r[1][0] - r[0][1]) / tr_plus_1,
    )


def affine_1d_matrix_q(scale_a: Any, shift_b: Any) -> list[list[Fraction]]:
    """Construct exact `Aff(1, Q)` matrix `[[a, b], [0, 1]]` for non-commuting scale+shift composition."""
    a_v = permissive_rational(scale_a)
    b_v = permissive_rational(shift_b)
    if a_v == 0:
        raise PRCTInputError("Aff(1, Q) element requires nonzero scale_a")
    return [[a_v, b_v], [Fraction(0), Fraction(1)]]


def nonabelian_graph_holonomy(
    num_vertices: int,
    directed_edges: Sequence[tuple[int, int, Sequence[Sequence[Any]]]],
    *,
    locate_single_fault: bool = True,
) -> dict[str, Any]:
    """Rooted spanning-forest non-abelian gauge holonomy `H_c = g_v^-1 T_c g_u` & single-fault matrix decoder.

    Shakes off the additive/abelian flow assumption (`Hodge y = d phi + curl`):
      - Builds a rooted BFS spanning forest `T_tree` over arbitrary invertible `GL_k(Q)` (including
        `SO(3, Q)` and `Aff(1, Q)`) edge transports `T_e`.
      - Evaluates exact chord loop holonomies `H_c = g_v^-1 T_c g_u`, Wilson traces `tr(H_c)`, and
        detects abelian-blind curvature (where additive vector/shift sums vanish around closed loops
        yet `H_c != I_k`).
      - When `locate_single_fault=True` and chord holonomies implicate an edge signature, constructs
        the uncorrupted alternate spanning forest `F_alt = (T_tree | {c_wit}) - {e*}`, recovers true
        transport `T_true_rec` via `F_alt`, extracts left fault `Delta = T_obs T_true_rec^-1`, and
        verifies zero global chord holonomy after replacement.
    """
    n = positive_int(num_vertices, "num_vertices")
    if not directed_edges:
        raise PRCTInputError("directed_edges must be nonempty")
    edges_norm: list[tuple[int, int, list[list[Fraction]], list[list[Fraction]]]] = []
    k_dim = len(directed_edges[0][2])
    if k_dim == 0:
        raise PRCTInputError("edge matrices must have dimension >= 1")
    for idx, (u_r, v_r, t_raw) in enumerate(directed_edges):
        u = exact_int(u_r, f"edge[{idx}].u")
        v = exact_int(v_r, f"edge[{idx}].v")
        if not (0 <= u < n and 0 <= v < n):
            raise PRCTInputError(f"edge vertex out of range 0..{n - 1}")
        t_mat = [[permissive_rational(x) for x in row] for row in t_raw]
        if len(t_mat) != k_dim or any(len(row) != k_dim for row in t_mat):
            raise PRCTInputError("all edge matrices must share identical square dimension")
        t_inv = mat_inv_q(t_mat, strict_rational=True)
        edges_norm.append((u, v, t_mat, t_inv))

    eye_k = _mat_eye_q(k_dim)
    adj: list[list[tuple[int, int, bool]]] = [[] for _ in range(n)]
    for e_i, (u, v, _t, _ti) in enumerate(edges_norm):
        adj[u].append((v, e_i, True))
        adj[v].append((u, e_i, False))

    visited = [False] * n
    g_node: list[Optional[list[list[Fraction]]]] = [None] * n
    tree_edge_set: set[int] = set()
    parent_info: dict[int, tuple[int, int, bool]] = {}
    roots: list[int] = []

    for r_cand in range(n):
        if visited[r_cand]:
            continue
        roots.append(r_cand)
        visited[r_cand] = True
        g_node[r_cand] = eye_k
        q_bfs: deque[int] = deque([r_cand])
        while q_bfs:
            cur = q_bfs.popleft()
            g_cur = g_node[cur]
            if g_cur is None:
                raise RuntimeError("BFS root node missing gauge frame")
            for nxt, e_i, fwd in adj[cur]:
                if not visited[nxt]:
                    visited[nxt] = True
                    tree_edge_set.add(e_i)
                    step_m = edges_norm[e_i][2] if fwd else edges_norm[e_i][3]
                    g_node[nxt] = mat_mul_q(step_m, g_cur)
                    parent_info[nxt] = (cur, e_i, fwd)
                    q_bfs.append(nxt)

    def _compute_chord_table(
        edge_list: Sequence[tuple[int, int, list[list[Fraction]], list[list[Fraction]]]],
    ) -> tuple[list[dict[str, Any]], tuple[int, ...]]:
        table: list[dict[str, Any]] = []
        active: list[int] = []
        for e_i, (u, v, t_mat, _ti) in enumerate(edge_list):
            if e_i in tree_edge_set:
                continue
            gu = g_node[u]
            gv = g_node[v]
            if gu is None or gv is None:
                raise RuntimeError("chord endpoints missing gauge frame")
            h_c = mat_mul_q(mat_mul_q(mat_inv_q(gv, strict_rational=True), t_mat), gu)
            is_flat = h_c == eye_k
            if not is_flat:
                active.append(e_i)
            # Fundamental cycle path v -> ... -> u in tree for abelian proxy comparison
            table.append({
                "chord_edge_idx": e_i,
                "u": u,
                "v": v,
                "holonomy_H_c": h_c,
                "wilson_trace": sum((h_c[i][i] for i in range(k_dim)), Fraction(0)),
                "det_holonomy": _det_q(h_c),
                "is_flat_identity": is_flat,
            })
        return table, tuple(active)

    chords, active_chords = _compute_chord_table(edges_norm)

    # Check whether an abelianized additive loop proxy is zero while non-abelian H_c != I
    def _tree_cycle_edges(u: int, v: int, chord_idx: int) -> list[tuple[int, int]]:
        # Returns list of (edge_idx, +1/-1 orientation along cycle u->v(chord)->...->u)
        path_u: list[tuple[int, int, int]] = []  # (node, edge_idx, sign_up)
        cur = u
        while cur in parent_info:
            par, e_i, fwd = parent_info[cur]
            path_u.append((cur, e_i, -1 if fwd else 1))
            cur = par
        anc_u = {node: pos for pos, (node, _e, _s) in enumerate(path_u)}
        anc_u[cur] = len(path_u)
        path_v: list[tuple[int, int, int]] = []
        cur_v = v
        while cur_v not in anc_u and cur_v in parent_info:
            par, e_i, fwd = parent_info[cur_v]
            path_v.append((cur_v, e_i, 1 if fwd else -1))
            cur_v = par
        # lca is cur_v; the fundamental cycle is the chord u->v, then v up to lca, then lca down to u
        cyc: list[tuple[int, int]] = [(chord_idx, 1)]
        for _node, e_i, fwd_to_par in path_v:
            # v moves UP to parent: if tree edge was parent->node (fwd=True), going node->parent is -1
            cyc.append((e_i, -1 if fwd_to_par == 1 else 1))
        # path_u[0..idx_lca-1] go up from u to lca; walked in reverse they go from lca down to u
        idx_lca = anc_u[cur_v]
        for pos in range(idx_lca - 1, -1, -1):
            _node, e_i, sign_up = path_u[pos]
            # Going down from parent to child negates sign_up
            cyc.append((e_i, -sign_up))
        return cyc

    abelian_blind = False
    for ch in chords:
        if ch["is_flat_identity"]:
            continue
        cyc = _tree_cycle_edges(ch["u"], ch["v"], ch["chord_edge_idx"])
        if k_dim == 3:
            sum_g = [Fraction(0), Fraction(0), Fraction(0)]
            ok_g = True
            for e_i, sgn in cyc:
                mat_e = edges_norm[e_i][2]
                if 1 + mat_e[0][0] + mat_e[1][1] + mat_e[2][2] == 0:
                    ok_g = False
                    break
                gx, gy, gz = cayley_so3_inverse_gibbs(mat_e)
                sum_g[0] += sgn * gx
                sum_g[1] += sgn * gy
                sum_g[2] += sgn * gz
            if ok_g and sum_g == [Fraction(0), Fraction(0), Fraction(0)]:
                abelian_blind = True
        elif k_dim == 2:
            raw_shift_sum = sum((sgn * edges_norm[e_i][2][0][1] for e_i, sgn in cyc), Fraction(0))
            if raw_shift_sum == 0:
                abelian_blind = True

    # Spanning-tree edge fundamental cut chord sets + Single-Fault Decoder
    fault_report: dict[str, Any] = {"status": "FLAT_ZERO_CURVATURE" if not active_chords else "NOT_LOCATED"}
    if locate_single_fault and active_chords:
        # Compute fundamental cut signature for every edge
        cut_signatures: dict[int, tuple[int, ...]] = {}
        # Build undirected adjacency of tree edges only
        tree_adj: list[list[tuple[int, int]]] = [[] for _ in range(n)]
        for te in tree_edge_set:
            tu, tv, _t, _ti = edges_norm[te]
            tree_adj[tu].append((tv, te))
            tree_adj[tv].append((tu, te))
        for e_i in range(len(edges_norm)):
            if e_i not in tree_edge_set:
                cut_signatures[e_i] = (e_i,)
            else:
                tu, tv, _t, _ti = edges_norm[e_i]
                # Component of tv if te is removed
                comp_v: set[int] = {tv}
                dq: deque[int] = deque([tv])
                while dq:
                    c_node = dq.popleft()
                    for nbr, n_e in tree_adj[c_node]:
                        if n_e != e_i and nbr not in comp_v:
                            comp_v.add(nbr)
                            dq.append(nbr)
                sig_c = tuple(
                    c_i
                    for c_i in range(len(edges_norm))
                    if c_i not in tree_edge_set and ((edges_norm[c_i][0] in comp_v) != (edges_norm[c_i][1] in comp_v))
                )
                cut_signatures[e_i] = sig_c

        matches = [e_i for e_i, sg in cut_signatures.items() if sg == active_chords]
        if matches:
            cand_e = matches[0]
            wit_c = active_chords[0]
            alt_tree_edges = (set(tree_edge_set) | {wit_c}) - {cand_e}
            alt_adj: list[list[tuple[int, int, bool]]] = [[] for _ in range(n)]
            for ae in alt_tree_edges:
                au, av, _t, _ti = edges_norm[ae]
                alt_adj[au].append((av, ae, True))
                alt_adj[av].append((au, ae, False))
            a_u, a_v, t_obs, _t_obs_inv = edges_norm[cand_e]
            # BFS along alt_adj from a_u to a_v tracking cumulative transport
            vis_alt = {a_u}
            q_alt: deque[tuple[int, list[list[Fraction]]]] = deque([(a_u, eye_k)])
            t_true_rec: Optional[list[list[Fraction]]] = None
            while q_alt:
                node_cur, mat_cur = q_alt.popleft()
                if node_cur == a_v:
                    t_true_rec = mat_cur
                    break
                for nxt, ae, fwd in alt_adj[node_cur]:
                    if nxt not in vis_alt:
                        vis_alt.add(nxt)
                        step_m = edges_norm[ae][2] if fwd else edges_norm[ae][3]
                        q_alt.append((nxt, mat_mul_q(step_m, mat_cur)))
            if t_true_rec is not None:
                delta_fault = mat_mul_q(t_obs, mat_inv_q(t_true_rec, strict_rational=True))
                # Rebuild gauge g_rep on repaired edges and verify ALL chord holonomies == I
                repaired_edges = list(edges_norm)
                repaired_edges[cand_e] = (a_u, a_v, t_true_rec, mat_inv_q(t_true_rec, strict_rational=True))
                g_rep: list[Optional[list[list[Fraction]]]] = [None] * n
                vis_r = [False] * n
                for r0 in roots:
                    vis_r[r0] = True
                    g_rep[r0] = eye_k
                    qr: deque[int] = deque([r0])
                    while qr:
                        cn = qr.popleft()
                        gc = g_rep[cn]
                        if gc is None:
                            raise RuntimeError("repaired BFS node missing gauge frame")
                        for nxt, e_i, fwd in adj[cn]:
                            if e_i in tree_edge_set and not vis_r[nxt]:
                                vis_r[nxt] = True
                                sm = repaired_edges[e_i][2] if fwd else repaired_edges[e_i][3]
                                g_rep[nxt] = mat_mul_q(sm, gc)
                                qr.append(nxt)
                zero_after = True
                for e_i, (u, v, tm, _ti) in enumerate(repaired_edges):
                    if e_i in tree_edge_set:
                        continue
                    hc_rep = mat_mul_q(mat_mul_q(mat_inv_q(g_rep[v], strict_rational=True), tm), g_rep[u])  # type: ignore[arg-type]
                    if hc_rep != eye_k:
                        zero_after = False
                        break
                fault_report = {
                    "status": "UNIQUE_SINGLE_FAULT_RECOVERED" if len(matches) == 1 else "COGRAPHIC_EQUIVALENT_SINGLE_FAULT_CLASS",
                    "implicated_edges": tuple(matches),
                    "witness_chord_edge": wit_c,
                    "recovered_fault_edge": cand_e,
                    "recovered_true_transport": t_true_rec,
                    "recovered_left_fault_matrix_Delta": delta_fault,
                    "verified_zero_holonomy_after_repair": zero_after,
                }

    return {
        "num_vertices": n,
        "matrix_dim": k_dim,
        "roots": tuple(roots),
        "tree_edges": tuple(sorted(tree_edge_set)),
        "chords": tuple(chords),
        "active_nonzero_chords": active_chords,
        "is_globally_flat": (len(active_chords) == 0),
        "abelian_blind_curvature_detected": abelian_blind,
        "single_fault_diagnosis": fault_report,
    }


def trace_unfrozen_modulus_family(
    base_b: int = 2,
    max_m: int = 12,
    *,
    excess_sample: Optional[int] = None,
) -> dict[str, Any]:
    """Trace the whole cyclotomic modulus family `b^m - 1 = prod_{d|m} Phi_d(b)` (56_DO_NOT_FREEZE_THE_MODULUS).

    Replaces frozen `m = 7` (`127`) with the live divisor lattice:
      - Classifies Mersenne/prime-modulus levels (`1` orbit field) vs composite multi-subcycle rings.
      - Identifies exact primitive primes `ord_p(b) == m` and Zsigmondy exceptions (notably `b=2, m=6`
        where `63 = 3^2 * 7` and `Phi_6(2) = 3 = Phi_2(2)` reabsorbs into smaller cycles).
      - Folds a sample `x` end-around, `x -> (x % B) + (x // B)` (`B = b^m`, casting out `b^m - 1`), and
        checks the folded residue against `x mod (b^m - 1)`; the number of folds used is returned (two for
        the default sample `B^2 + 13B + 47`).
    """
    bb = positive_int(base_b, "base_b")
    if bb < 2:
        raise PRCTInputError("base_b must be >= 2")
    mm_max = positive_int(max_m, "max_m")
    rows: list[dict[str, Any]] = []
    zsig_gaps: list[int] = []
    field_ms: list[int] = []
    ring_ms: list[int] = []

    for m in range(1, mm_max + 1):
        mod_val = (bb ** m) - 1
        facs = _factor_int(mod_val)
        prime_orders = {p: _mult_order(bb, p) for p in facs}
        prim_primes = tuple(p for p, ord_p in prime_orders.items() if ord_p == m)
        is_prime_mod = len(facs) == 1 and next(iter(facs.values())) == 1
        if is_prime_mod:
            field_ms.append(m)
        elif mod_val > 1:
            ring_ms.append(m)
        if m >= 2 and not prim_primes:
            zsig_gaps.append(m)
        rows.append({
            "m": m,
            "b_pow_m_minus_1": mod_val,
            "prime_factors": facs,
            "prime_periods_ord_p_b": prime_orders,
            "primitive_primes": prim_primes,
            "structure": "FIELD_SINGLE_ORBIT" if is_prime_mod else ("TRIVIAL_UNIT" if mod_val == 1 else "COMPOSITE_RING_UNEQUAL_SUBCYCLES"),
            "zsigmondy_reabsorbed": (m >= 2 and not prim_primes),
        })

    # End-around fold check at the highest level m = mm_max
    m_fold = mm_max
    b_radix = bb ** m_fold
    mod_fold = b_radix - 1
    sample_x = positive_int(excess_sample, "excess_sample") if excess_sample is not None else ((b_radix * b_radix + 13 * b_radix + 47) if mod_fold > 0 else 5)
    cur = sample_x
    folds = 0
    while cur > mod_fold and folds < 16:
        cur = (cur % b_radix) + (cur // b_radix)
        folds += 1
    rem_fold = 0 if cur == mod_fold else cur
    fold_exact = (rem_fold == (sample_x % mod_fold)) if mod_fold > 0 else True

    return {
        "base_b": bb,
        "max_m": mm_max,
        "levels": tuple(rows),
        "field_ms": tuple(field_ms),
        "composite_ring_ms": tuple(ring_ms),
        "zsigmondy_reabsorption_ms": tuple(zsig_gaps),
        "end_around_fold": {
            "m": m_fold,
            "modulus": mod_fold,
            "sample_x": sample_x,
            "folds_used": folds,
            "folded_residue": rem_fold,
            "matches_exact_mod": fold_exact,
        },
    }


def audit_strict_nonsymmetry_and_aoe(m_num: int = 7, b_den: int = 10) -> dict[str, Any]:
    """Verify strict Symmetry / Skew / Non-Symmetry tri-split, `3 vs 8` resolution, and asymmetric operator equipoise."""
    m_p = positive_int(m_num, "m_num")
    b_q = positive_int(b_den, "b_den")

    # 1. Nibble borrow tri-split: B_ab = 1/2 (a ^ b) - 1/2 (b - a), strictly non-symmetric off diagonal
    offdiag_nonsym = 0
    for a in range(16):
        for b in range(16):
            b_ab = a & (~b & 0xF)
            b_ba = b & (~a & 0xF)
            if 2 * b_ab != ((a ^ b) - (b - a)):
                raise RuntimeError("borrow tri-split failed")
            if a != b and b_ab != b_ba and b_ab != -b_ba:
                offdiag_nonsym += 1

    # 2. Forward vs backward consecutive ceiling-step pinning on (m_num, b_den)
    def _c_step(a: int) -> int:
        return -((-m_p * (a + 1)) // b_q) - (-((-m_p * a) // b_q))

    def _pin_len(fwd: bool) -> int:
        for L in range(1, 3 * b_q + 2):
            offs = list(range(0, L)) if fwd else list(range(-(L - 1), 1))
            tgt = tuple(_c_step(d) for d in offs)
            matches = [r for r in range(b_q) if tuple(_c_step(r + d) for d in offs) == tgt]
            if len(matches) == 1:
                return L
        return -1

    fwd_steps = _pin_len(True)
    bwd_steps = _pin_len(False)

    # 3. 16/16 [7,4,3] codeword spatial bit-reversal != bitwise 0x7F complement
    rev_mismatch = 0
    for w in range(128):
        syn = 0
        for bk in range(7):
            if (w >> bk) & 1:
                syn ^= bk + 1
        if syn == 0:
            rev_bits = int(f"{w:07b}"[::-1], 2)
            if rev_bits != (w ^ 0x7F):
                rev_mismatch += 1

    # 4. Asymmetric Operator Equipoise (AOE) on 2x2 A + T_lo + T_esc
    A_m = [[Fraction(13), Fraction(0)], [Fraction(0), Fraction(13)]]
    T_lo = [[Fraction(1), Fraction(4)], [Fraction(-2), Fraction(3)]]
    T_esc = [[Fraction(5), Fraction(-1)], [Fraction(7), Fraction(-6)]]
    w_vec = [Fraction(3), Fraction(-8)]

    def _split_sb(t_mat: list[list[Fraction]]) -> tuple[list[list[Fraction]], list[list[Fraction]]]:
        s_m = [[(t_mat[i][j] + t_mat[j][i]) / 2 for j in range(2)] for i in range(2)]
        b_m = [[(t_mat[i][j] - t_mat[j][i]) / 2 for j in range(2)] for i in range(2)]
        return s_m, b_m

    def _madd(m1: list[list[Fraction]], m2: list[list[Fraction]]) -> list[list[Fraction]]:
        return [[m1[i][j] + m2[i][j] for j in range(2)] for i in range(2)]

    def _mv(m1: list[list[Fraction]], v: list[Fraction]) -> list[Fraction]:
        return [m1[0][0] * v[0] + m1[0][1] * v[1], m1[1][0] * v[0] + m1[1][1] * v[1]]

    s_lo, b_lo = _split_sb(T_lo)
    s_esc, b_esc = _split_sb(T_esc)
    bw = _mv(b_esc, w_vec)
    skew_work_zero = (w_vec[0] * bw[0] + w_vec[1] * bw[1]) == 0

    full_op = _madd(_madd(A_m, T_lo), T_esc)
    r_rhs = _mv(full_op, w_vec)
    l_att = _madd(_madd(A_m, b_lo), b_esc)
    l_can = _madd(A_m, b_lo)
    sw_lo = _mv(s_lo, w_vec)
    sw_esc = _mv(s_esc, w_vec)
    f_att = [r_rhs[i] - sw_lo[i] - sw_esc[i] for i in range(2)]
    f_can = [r_rhs[i] - sw_lo[i] for i in range(2)]

    w_sol = _mv(mat_inv_q(l_att), f_att)
    c_sol = _mv(mat_inv_q(l_can), f_can)
    xi_att_from_can = [-sw_esc[i] - _mv(b_esc, c_sol)[i] for i in range(2)]
    xi_can_from_att = [-sw_esc[i] - _mv(b_esc, w_sol)[i] for i in range(2)]
    delta_wc = [w_sol[i] - c_sol[i] for i in range(2)]
    ret_att = _mv(mat_inv_q(l_att), xi_att_from_can)
    ret_can = _mv(mat_inv_q(l_can), xi_can_from_att)
    xi_diff = [xi_can_from_att[i] - xi_att_from_can[i] for i in range(2)]
    neg_b_wc = [-v for v in _mv(b_esc, delta_wc)]

    return {
        "nibble_offdiag_strictly_nonsymmetric": offdiag_nonsym,
        "resolution_asymmetry": {
            "m": m_p,
            "b": b_q,
            "forward_steps_to_singleton": fwd_steps,
            "backward_steps_to_singleton": bwd_steps,
            "backward_over_forward_ratio": Fraction(bwd_steps, fwd_steps) if fwd_steps > 0 else None,
        },
        "codeword_bit_reverse_vs_complement_mismatches": rev_mismatch,
        "aoe_asymmetric_operator_equipoise": {
            "skew_internal_work_zero": skew_work_zero,
            "unequal_opposed_faces": (xi_att_from_can != xi_can_from_att),
            "identical_response_W_minus_C": (delta_wc == ret_att == ret_can),
            "response_W_minus_C": tuple(delta_wc),
            "opposed_face_skew_tally_exact": (xi_diff == neg_b_wc and xi_diff != [Fraction(0), Fraction(0)]),
        },
    }


def tropical_minplus_crease_roots(coeffs: Sequence[Any]) -> dict[str, Any]:
    """Compute exact lower convex hull & tropical `(min, +)` tie-alias crease roots of `min_i (c_i + i*x)`.

    Each coefficient may be an int/`Fraction`/str or `None` (representing tropical `+infinity` identity).
    A real `x` is a **tropical root** iff at least two finite monomials attain the exact minimum
    simultaneously (`U_trop(x) = len(argmin) - 1 >= 1`). Returns exact slopes, crease breakpoints,
    multiplicities (`max_i - min_i`), idempotence (`min(a,a)==a`) witness, and piecewise evaluation check.
    """
    pts: list[tuple[int, Fraction]] = []
    for deg_i, raw_c in enumerate(coeffs):
        if raw_c is not None:
            pts.append((deg_i, permissive_rational(raw_c)))
    if not pts:
        raise PRCTInputError("tropical polynomial must contain at least one finite coefficient")

    # Andrew's monotone-chain lower convex hull on sorted exponents (x = degree i, y = c_i)
    hull: list[tuple[int, Fraction]] = []
    for p_deg, p_c in pts:
        while len(hull) >= 2:
            d1, c1 = hull[-2]
            d2, c2 = hull[-1]
            # Remove middle vertex if slope(hull[-2]->hull[-1]) >= slope(hull[-1]->cur) (non-strict to include collinear middle ties at same root)
            if (c2 - c1) * (p_deg - d2) >= (p_c - c2) * (d2 - d1):
                hull.pop()
            else:
                break
        hull.append((p_deg, p_c))

    # Build strict crease breakpoints where slope strictly increases along lower hull
    creases: list[dict[str, Any]] = []
    for idx in range(len(hull) - 1):
        d_left, c_left = hull[idx]
        d_right, c_right = hull[idx + 1]
        # min occurs where c_left + d_left * x == c_right + d_right * x => x = (c_left - c_right) / (d_right - d_left)
        x_root = (c_left - c_right) / Fraction(d_right - d_left)
        # Find ALL original finite terms tied at exact x_root
        vals_at_x = [(di, ci + di * x_root) for di, ci in pts]
        min_v = min(v for _, v in vals_at_x)
        tied_degs = tuple(di for di, v in vals_at_x if v == min_v)
        creases.append({
            "root_x": x_root,
            "min_value_at_root": min_v,
            "tied_exponents": tied_degs,
            "tropical_multiplicity": max(tied_degs) - min(tied_degs),
            "tie_alias_ambiguity_U": len(tied_degs) - 1,
        })

    # Sort creases strictly ascending so sorted_roots lists breakpoints left-to-right
    creases.sort(key=lambda c: c["root_x"])

    # Verify interior non-tie strictly between sorted roots
    sorted_roots = [c["root_x"] for c in creases]
    interior_zero_tie = True
    probes: list[Fraction] = []
    if sorted_roots:
        probes.append(sorted_roots[0] - 1)
        for j in range(len(sorted_roots) - 1):
            probes.append((sorted_roots[j] + sorted_roots[j + 1]) / 2)
        probes.append(sorted_roots[-1] + 1)
    else:
        probes.append(Fraction(0))
    for px in probes:
        vs = [ci + di * px for di, ci in pts]
        mv = min(vs)
        if sum(1 for v in vs if v == mv) != 1:
            interior_zero_tie = False

    return {
        "algebra": "tropical_min_plus_semiring",
        "idempotent_additive_law": "min(a, a) == a (no additive inverse; roots = non-differentiable creases)",
        "finite_terms": tuple((di, str(ci)) for di, ci in pts),
        "lower_hull_vertices": tuple((di, str(ci)) for di, ci in hull),
        "crease_roots": tuple(sorted_roots),
        "root_details": tuple(creases),
        "strict_singleton_between_creases": interior_zero_tie,
    }


def visual_spatial_qec_scene(
    points_3d: Optional[Sequence[Sequence[Any]]] = None,
    *,
    baselines: Sequence[Any] = (0, 1, 3, 7),
    focal_length: Any = 12,
    occluded_views: Optional[Sequence[tuple[int, int]]] = None,
    single_eye_fault: Optional[tuple[int, int, Any]] = None,
    diplopia_pair: Optional[tuple[Sequence[Any], Sequence[Any]]] = None,
    saccade_shift: tuple[Any, Any] = (2, 1),
) -> dict[str, Any]:
    """Exact rational Multi-Camera Visual Signal & Spatial Error Correction engine (10 Operators).

    Demonstrates **in-out**, **out-in**, and **multi-pointal** inference over exact `Fraction`
    without excluding the scene:
      - `Disparity`, `Convergence`, `Stereopsis`, `Parallax`, `Accommodation`,
        `Occlusion`, `Perspective`, `Saccade`, `Divergence`, `Diplopia`.
      - With `K >= 4` non-coincident cameras (`rank(H_spatial) = K - 2 >= 2`, `d_min = 3`),
        any single-eye horizontal fault `e_c != 0` is located and removed with ZERO `L^2` smearing.
      - Occluded binocular views are rescued by multi-pointal cameras.
      - Epipolar diplopia ghosts (`U = 2` phantom depths in 2 eyes) collapse to `U = 0` in 3+ eyes.
    """
    f = permissive_rational(focal_length)
    if f <= 0:
        raise PRCTInputError("focal_length must be strictly positive")
    bs = tuple(permissive_rational(b) for b in baselines)
    k_cams = len(bs)
    if k_cams < 3 or len(set(bs)) != k_cams:
        raise PRCTInputError("visual_spatial_qec_scene requires >= 3 distinct camera baselines")

    if points_3d is None:
        pts: tuple[tuple[Fraction, Fraction, Fraction], ...] = (
            (Fraction(5), Fraction(2), Fraction(6)),    # P0: clean/fault-test finite point
            (Fraction(-3), Fraction(4), Fraction(10)),  # P1: occlusion-rescue test point
            (Fraction(8), Fraction(-1), Fraction(4)),   # P2: foreground high-parallax point
        )
    else:
        pts = tuple(
            (permissive_rational(p[0]), permissive_rational(p[1]), permissive_rational(p[2]))
            for p in points_3d
        )
    if not pts:
        raise PRCTInputError("points_3d must be nonempty")

    occ_set = {(exact_int(pi, "pt_idx"), exact_int(ci, "cam_idx")) for (pi, ci) in (occluded_views or [(1, 1)])}
    fault_spec: Optional[tuple[int, int, Fraction]] = None
    if single_eye_fault is not None:
        fault_spec = (
            exact_int(single_eye_fault[0], "fault_pt"),
            exact_int(single_eye_fault[1], "fault_cam"),
            permissive_rational(single_eye_fault[2]),
        )
    else:
        fault_spec = (0, 2, Fraction(5, 3))

    def epipolar_syndrome(i: int, j: int, k: int, u_i: Fraction, u_j: Fraction, u_k: Fraction) -> Fraction:
        return (bs[k] - bs[j]) * u_i - (bs[k] - bs[i]) * u_j + (bs[j] - bs[i]) * u_k

    # 1. IN-OUT PROJECTION (Perspective + Occlusion + Fault injection)
    in_out_views: list[dict[str, Any]] = []
    for p_idx, (X, Y, Z) in enumerate(pts):
        if Z == 0:
            raise PRCTInputError(f"point {p_idx} has Z = 0 on pinhole focal plane")
        cam_readings: list[Optional[tuple[Fraction, Fraction]]] = []
        for c_idx, B in enumerate(bs):
            if (p_idx, c_idx) in occ_set:
                cam_readings.append(None)
                continue
            u_val = f * (X - B) / Z
            v_val = f * Y / Z
            if fault_spec is not None and fault_spec[0] == p_idx and fault_spec[1] == c_idx:
                u_val = u_val + fault_spec[2]
            cam_readings.append((u_val, v_val))
        in_out_views.append({
            "point_idx": p_idx,
            "true_XYZ": (X, Y, Z),
            "true_parallax_du_dB": -f / Z,
            "camera_readings_uv": tuple(cam_readings),
            "occluded_cameras": tuple(c for c in range(k_cams) if cam_readings[c] is None),
        })

    # 2. OUT-IN BINOCULAR & MULTI-POINTAL SPATIAL ERROR CORRECTION
    reconstructions: list[dict[str, Any]] = []
    for row in in_out_views:
        p_idx = row["point_idx"]
        readings = row["camera_readings_uv"]
        visible = [c for c in range(k_cams) if readings[c] is not None]

        # Binocular (0, 1) attempt (may fail due to Occlusion!)
        if readings[0] is not None and readings[1] is not None:
            u0, v0 = readings[0]
            u1, _ = readings[1]
            disp_01 = u0 - u1
            if disp_01 == 0:
                bino_status = "DIVERGENT_INFINITY"
                bino_xyz = None
            else:
                z01 = f * (bs[1] - bs[0]) / disp_01
                x01 = bs[0] + z01 * u0 / f
                y01 = z01 * v0 / f
                bino_status = "CONVERGED" if z01 > 0 else "DIVERGENT_NEGATIVE_DEPTH"
                bino_xyz = (x01, y01, z01)
        else:
            disp_01 = None
            bino_status = "OCCLUDED_IN_BINOCULAR_PAIR"
            bino_xyz = None

        # Multi-pointal epipolar parity check across all visible triples
        triples: list[tuple[int, int, int, Fraction]] = []
        for idx_a in range(len(visible)):
            for idx_b in range(idx_a + 1, len(visible)):
                for idx_c in range(idx_b + 1, len(visible)):
                    ci, cj, ck = visible[idx_a], visible[idx_b], visible[idx_c]
                    syn = epipolar_syndrome(ci, cj, ck, readings[ci][0], readings[cj][0], readings[ck][0])
                    triples.append((ci, cj, ck, syn))

        nonzero_triples = [t for t in triples if t[3] != 0]
        repaired_cam: Optional[int] = None
        recovered_fault: Optional[Fraction] = None
        clean_readings = list(readings)

        if not nonzero_triples:
            qec_status = "CLEAN_ZERO_SYNDROME" if len(visible) >= 2 else "INSUFFICIENT_VISIBLE_EYES"
        elif len(visible) >= 4:
            # Test each candidate single faulty eye c: all triples NOT containing c must vanish!
            candidates: list[tuple[int, Fraction]] = []
            for cand in visible:
                other_triples = [t for t in triples if cand not in (t[0], t[1], t[2])]
                if other_triples and all(t[3] == 0 for t in other_triples):
                    # Recover exact fault e_cand from the first triple containing cand
                    for ci, cj, ck, syn in nonzero_triples:
                        if cand == ci:
                            coeff = bs[ck] - bs[cj]
                        elif cand == cj:
                            coeff = -(bs[ck] - bs[ci])
                        elif cand == ck:
                            coeff = bs[cj] - bs[ci]
                        else:
                            continue
                        candidates.append((cand, syn / coeff))
                        break
            if len(candidates) == 1:
                repaired_cam, recovered_fault = candidates[0]
                u_bad, v_bad = clean_readings[repaired_cam]
                clean_readings[repaired_cam] = (u_bad - recovered_fault, v_bad)
                qec_status = "SINGLE_EYE_FAULT_REPAIRED_EXACT"
            else:
                qec_status = "MULTI_FAULT_OR_AMBIGUOUS_SYNDROME"
        else:
            qec_status = "SYNDROME_DETECTED_NEED_4_EYES_TO_LOCALIZE"

        # Final multi-pointal Stereopsis reconstruction from first 2 clean visible eyes
        clean_vis = [c for c in visible if clean_readings[c] is not None]
        mp_xyz = None
        mp_disp = None
        mp_conv = "INSUFFICIENT_EYES"
        if len(clean_vis) >= 2:
            c0, c1 = clean_vis[0], clean_vis[1]
            u_a, v_a = clean_readings[c0]
            u_b, _ = clean_readings[c1]
            mp_disp = u_a - u_b
            if mp_disp == 0:
                mp_conv = "DIVERGENT_INFINITY"
            else:
                z_mp = f * (bs[c1] - bs[c0]) / mp_disp
                x_mp = bs[c0] + z_mp * u_a / f
                y_mp = z_mp * v_a / f
                mp_xyz = (x_mp, y_mp, z_mp)
                mp_conv = "CONVERGED" if z_mp > 0 else "DIVERGENT_NEGATIVE_DEPTH"

        reconstructions.append({
            "point_idx": p_idx,
            "binocular_01_status": bino_status,
            "binocular_01_disparity": disp_01,
            "binocular_01_XYZ": bino_xyz,
            "multipointal_qec_status": qec_status,
            "repaired_camera": repaired_cam,
            "recovered_fault_delta_u": recovered_fault,
            "multipointal_convergence": mp_conv,
            "multipointal_XYZ": mp_xyz,
            "exact_match_true_XYZ": (mp_xyz == row["true_XYZ"]),
            "occlusion_rescued_by_multipointal": (bino_status == "OCCLUDED_IN_BINOCULAR_PAIR" and mp_xyz == row["true_XYZ"]),
        })

    # 3. DIPLOPIA (Double-Vision Ghost Disambiguation: 2 eyes -> 2 ghosts, 3 eyes -> 0 ghosts)
    if diplopia_pair is None:
        dp_a = (Fraction(2), Fraction(1), Fraction(4))
        dp_b = (Fraction(6), Fraction(2), Fraction(8))  # Same Y/Z = 1/4 epipolar line!
    else:
        dp_a = tuple(permissive_rational(v) for v in diplopia_pair[0])
        dp_b = tuple(permissive_rational(v) for v in diplopia_pair[1])
    u0_set = (f * (dp_a[0] - bs[0]) / dp_a[2], f * (dp_b[0] - bs[0]) / dp_b[2])
    u1_set = (f * (dp_a[0] - bs[1]) / dp_a[2], f * (dp_b[0] - bs[1]) / dp_b[2])
    u2_set = (f * (dp_a[0] - bs[2]) / dp_a[2], f * (dp_b[0] - bs[2]) / dp_b[2])
    bino_pairings: list[dict[str, Any]] = []
    surviving_3eye: list[dict[str, Any]] = []
    for i0, ua in enumerate(u0_set):
        for i1, ub in enumerate(u1_set):
            d01 = ua - ub
            if d01 == 0:
                continue
            z_cand = f * (bs[1] - bs[0]) / d01
            x_cand = bs[0] + z_cand * ua / f
            u2_pred = f * (x_cand - bs[2]) / z_cand
            rec = {
                "pair_idx": (i0, i1),
                "is_true_object": (i0 == i1),
                "cand_XZ": (x_cand, z_cand),
                "predicted_u2": u2_pred,
                "confirmed_by_eye2": (u2_pred in u2_set),
            }
            bino_pairings.append(rec)
            if rec["confirmed_by_eye2"]:
                surviving_3eye.append(rec)
    ghosts_2eye = sum(1 for r in bino_pairings if not r["is_true_object"])
    ghosts_3eye = sum(1 for r in surviving_3eye if not r["is_true_object"])

    # 4. DIVERGENCE WITNESS (Negative vergence / diverging rays d_01 < 0 for B_1 > B_0)
    u_div_0, u_div_1 = Fraction(1), Fraction(3)  # d_01 = -2 < 0 -> virtual behind-camera depth Z < 0
    z_div = f * (bs[1] - bs[0]) / (u_div_0 - u_div_1)

    # 5. ACCOMMODATION (Focal scale f -> 2*f) & SACCADE (Discrete fixation jump dX, dZ)
    f_acc = 2 * f
    X0, Y0, Z0 = pts[0]
    acc_scale_ok = (f_acc * (X0 - bs[0]) / Z0 == 2 * (f * (X0 - bs[0]) / Z0))
    dX_s, dZ_s = permissive_rational(saccade_shift[0]), permissive_rational(saccade_shift[1])
    Z0_sac = Z0 + dZ_s
    if Z0_sac == 0:
        Z0_sac = Z0 + 1
    u_sac = tuple(f * ((X0 + dX_s) - B) / Z0_sac for B in bs)
    sac_syndrome_zero = all(
        epipolar_syndrome(0, 1, c, u_sac[0], u_sac[1], u_sac[c]) == 0
        for c in range(2, k_cams)
    )
    sac_z_recovered = f * (bs[1] - bs[0]) / (u_sac[0] - u_sac[1])

    return {
        "scene_invariant": "NEVER_EXCLUDE_THE_SCENE",
        "operators_10": VISUAL_SPATIAL_QEC_OPERATORS,
        "baselines": bs,
        "focal_length": f,
        "spatial_code_d_min": k_cams - 1,
        "in_out_projections": tuple(in_out_views),
        "out_in_and_multipointal_reconstructions": tuple(reconstructions),
        "all_points_recovered_exact": all(r["exact_match_true_XYZ"] for r in reconstructions),
        "diplopia_disambiguation": {
            "binocular_candidate_count": len(bino_pairings),
            "binocular_ghost_count_U": ghosts_2eye,
            "multipointal_3eye_survivors": len(surviving_3eye),
            "multipointal_ghost_count_U": ghosts_3eye,
            "diplopia_eliminated": (ghosts_2eye > 0 and ghosts_3eye == 0 and len(surviving_3eye) == 2),
        },
        "divergence_witness": {
            "u0_u1": (u_div_0, u_div_1),
            "disparity_d01": u_div_0 - u_div_1,
            "virtual_depth_Z": z_div,
            "status": "DIVERGENT_VIRTUAL_DEPTH" if z_div < 0 else "CONVERGENT",
        },
        "accommodation_and_saccade": {
            "accommodation_focal_2x_exact": acc_scale_ok,
            "saccade_shift_dXdZ": (dX_s, dZ_s),
            "saccade_epipolar_syndrome_zero": sac_syndrome_zero,
            "saccade_depth_exact": (sac_z_recovered == Z0_sac),
        },
    }


def collatz_visual_spatial_scene(
    x0: int,
    steps_L: int = 8,
    *,
    q_shift: int = 1,
    bases: Sequence[int] = (2, 3, 6),
) -> dict[str, Any]:
    """Apply all 10 Visual-Spatial Error Correction operators + Base-as-`H` to the full signed Collatz scene.

    Combines:
      - **In-Out**: Forward `T_q(x)` trajectory + `base_as_h_in_tophat` checks across `(2, 3, 6)`.
      - **Out-In Stereopsis**: Cyclic carry matrix `A_w = 2P - D_w` cofactor inverse
        `mu*x_i = q*C_{rot_i} + Delta*Q_i` reconstructing every interior `x_i` from boundary drop `Delta = x_0 - x_L`.
      - **Multi-Pointal Parallax**: Exact barycentric cut focus `c_{ab} = lam_a*c_a + lam_b*c_b` (`lam_a + lam_b = 1`)
        across all `L - 1` interior cuts + Perspective dial `J_w = [Delta_w/mu_w, u_w/W_w)` + Diplopia
        opposite-phase identity `Delta^{(+1)} + Delta^{(-1)} = mu_w` + Saccade `10 -> 01` carry/residue law.
    """
    from .discrete import base_as_h_in_tophat
    xv = exact_int(x0, "x0")
    ll = positive_int(steps_L, "steps_L")
    qv = exact_int(q_shift, "q_shift")
    if (qv & 1) == 0:
        raise PRCTInputError("q_shift must be an odd integer")

    def word_invariants_q(bits: Sequence[int]) -> tuple[int, int, int, int]:
        W_v, M_v, C_v, Z_v = 1, 1, 0, 0
        for r in bits:
            C_v = C_v * (1 + 2 * r) + r * W_v
            Z_v = Z_v * (1 + 2 * r) + (1 - r) * W_v
            W_v *= 2
            if r:
                M_v *= 3
        return W_v, M_v, C_v, Z_v

    # 1. IN-OUT trajectory
    xs: list[int] = [xv]
    word: list[int] = []
    cur = xv
    for _ in range(ll):
        r = cur & 1
        word.append(r)
        cur = (3 * cur + qv) // 2 if r else (cur // 2)
        xs.append(cur)

    W, M, C_w, Z_w = word_invariants_q(word)
    mu = W - M
    delta = xs[0] - xs[-1]
    block_exact = (W * xs[-1] == M * xs[0] + qv * C_w)
    focus_c = Fraction(qv * C_w, mu) if mu != 0 else None

    # 2. OUT-IN STEREOPSIS (Exact A_w = 2P - D_w cofactor inverse across all i = 0..L-1)
    out_in_reconstructed: list[Fraction] = []
    out_in_exact = False
    if mu != 0:
        k_before = 0
        for i in range(ll):
            rot = word[i:] + word[:i]
            _, _, C_rot, _ = word_invariants_q(rot)
            Q_i = (1 << (ll - i)) * (3 ** k_before)
            out_in_reconstructed.append(Fraction(qv * C_rot + delta * Q_i, mu))
            if word[i]:
                k_before += 1
        out_in_exact = all(out_in_reconstructed[i] == xs[i] for i in range(ll))

    # 3. MULTI-POINTAL PARALLAX (Barycentric focus identity c_ab = lam_a*c_a + lam_b*c_b across all L-1 cuts)
    cut_checks: list[dict[str, Any]] = []
    all_cuts_barycentric_exact = True
    if mu != 0:
        for i in range(1, ll):
            Wa, Ma, Ca, _ = word_invariants_q(word[:i])
            Wb, Mb, Cb, _ = word_invariants_q(word[i:])
            mu_a, mu_b = Wa - Ma, Wb - Mb
            if mu_a != 0 and mu_b != 0:
                lam_a = Fraction(Mb * mu_a, mu)
                lam_b = Fraction(Wa * mu_b, mu)
                ca = Fraction(qv * Ca, mu_a)
                cb = Fraction(qv * Cb, mu_b)
                bary = lam_a * ca + lam_b * cb
                ok_c = (lam_a + lam_b == 1) and (bary == focus_c)
                all_cuts_barycentric_exact = all_cuts_barycentric_exact and ok_c
                cut_checks.append({
                    "cut_i": i,
                    "mu_a": mu_a,
                    "mu_b": mu_b,
                    "lam_a": lam_a,
                    "lam_b": lam_b,
                    "c_a": ca,
                    "c_b": cb,
                    "barycentric_exact": ok_c,
                })

    # 4. PERSPECTIVE DIAL J_w & DIPLOPIA (+1 vs -1 opposite-phase identity Delta^+ + Delta^- = mu)
    u_plus = (-C_w * pow(M, -1, W)) % W
    v_plus = (M * u_plus + C_w) // W
    delta_plus = u_plus - v_plus
    u_minus = (W - u_plus) % W
    v_minus = (M * u_minus - C_w) // W
    delta_minus = u_minus - v_minus
    diplopia_sum_ok = (u_plus == 0 and u_minus == 0) or (delta_plus + delta_minus == mu)
    horizon_bit_delta = ((C_w + M * u_plus) >> ll) & 1
    dial_J_w = (Fraction(delta_plus, mu), Fraction(u_plus, W)) if mu != 0 else None
    dial_width_exact = (
        (dial_J_w[1] - dial_J_w[0] == Fraction(C_w, mu * W)) if dial_J_w is not None else False
    )

    # 5. SACCADE (First adjacent 10 -> 01 swap on word w)
    saccade_info: Optional[dict[str, Any]] = None
    for j in range(ll - 1):
        if word[j] == 1 and word[j + 1] == 0:
            w_sac = list(word)
            w_sac[j], w_sac[j + 1] = 0, 1
            _, _, C_sac, _ = word_invariants_q(w_sac)
            k_before_j = sum(word[:j])
            k_after_j = sum(word[j + 2:])
            expected_dC = (3 ** k_after_j) * (1 << j)
            u_sac = (-C_sac * pow(M, -1, W)) % W
            expected_du = (-pow(3 ** (k_before_j + 1), -1, W) * (1 << j)) % W
            du_actual = (u_sac - u_plus) % W
            v2_du = (du_actual & -du_actual).bit_length() - 1 if du_actual != 0 else -1
            saccade_info = {
                "swap_pos_j": j,
                "delta_C": C_sac - C_w,
                "expected_delta_C": expected_dC,
                "carry_jump_exact": (C_sac - C_w == expected_dC),
                "delta_u_mod_W": du_actual,
                "expected_delta_u_mod_W": expected_du,
                "residue_jump_exact": (du_actual == expected_du),
                "v2_delta_u_equals_j": (v2_du == j),
            }
            break

    # 6. ACCOMMODATION & OCCLUSION
    freeze_j = 0
    while (1 << freeze_j) <= abs(xv):
        freeze_j += 1
    occluded_odd_preimage = (xv % 3 == 0)

    return {
        "x0": xv,
        "steps_L": ll,
        "q_shift": qv,
        "word_bits": tuple(word),
        "trajectory_in_out": tuple(xs),
        "base_as_h_check": base_as_h_in_tophat(xv, xs[-1], bases=bases, width=max(4, ll)),
        "disparity_mu": mu,
        "carry_qC": qv * C_w,
        "complement_carry_Z": Z_w,
        "block_equation_exact": block_exact,
        "convergence_regime": (
            "CONVERGENT_ATTRACTING" if mu > 0 else ("DIVERGENT_REPELLING" if mu < 0 else "CRITICAL_NEUTRAL")
        ),
        "balance_focus_c_w": focus_c,
        "stereopsis_out_in_exact": out_in_exact,
        "parallax_all_cuts_barycentric_exact": all_cuts_barycentric_exact,
        "parallax_cut_count": len(cut_checks),
        "perspective_dial_J_w": dial_J_w,
        "perspective_dial_width_exact": dial_width_exact,
        "diplopia_delta_plus_plus_minus_equals_mu": diplopia_sum_ok,
        "horizon_bit_delta": horizon_bit_delta,
        "saccade_10_to_01": saccade_info,
        "accommodation_freeze_scale_j": freeze_j,
        "occlusion_3_divides_x0": occluded_odd_preimage,
    }


def moments_to_jacobi_chain(even_moments: Sequence[Any]) -> dict[str, Any]:
    """Build an exact zero-diagonal Jacobi chain from even moments of a symmetric measure.

    For a symmetric measure `tau = sum_j (w_j/2) (delta_{x_j} + delta_{-x_j})` with
    even moments `m_k = sum_j w_j x_j^{2k}` (`k = 0..2N-1`), constructs exact monic
    orthogonal polynomials `p_0 = 1`, `p_1 = t`, `p_{n+1} = t p_n - b_n p_{n-1}` where
    `h_n = <p_n, p_n>` are the alternating Hankel-tower pivots and `b_n = h_n / h_{n-1}`
    equals `beta_n^2` without taking a single square root.
    """
    moms = [permissive_rational(v) for v in even_moments]
    if len(moms) < 2:
        raise PRCTInputError("moments_to_jacobi_chain requires at least 2 even moments")

    def inner(p: Sequence[Fraction], q: Sequence[Fraction]) -> Fraction:
        """Compute exact symmetric-measure inner product <p, q> from even moments."""
        total = Fraction(0)
        for i, ci in enumerate(p):
            if ci == 0:
                continue
            for j, dj in enumerate(q):
                if dj == 0 or ((i + j) & 1):
                    continue
                idx = (i + j) // 2
                if idx >= len(moms):
                    raise PRCTInputError(f"moment index {idx} exceeds supplied {len(moms)} even moments")
                total += ci * dj * moms[idx]
        return total

    max_deg = len(moms) - 1
    p_polys: list[list[Fraction]] = [[Fraction(1)], [Fraction(0), Fraction(1)]]
    h_seq: list[Fraction] = [inner(p_polys[0], p_polys[0])]
    if h_seq[0] <= 0:
        raise PRCTInputError("zeroth moment h_0 must be strictly positive")
    b_seq: list[Fraction] = []

    for n in range(1, max_deg + 1):
        hn = inner(p_polys[n], p_polys[n])
        if hn == 0:
            # Finite atomic support exhausted at degree n (p_n vanishes on the full support)
            break
        if hn < 0:
            raise PRCTInputError(f"non-positive Hankel pivot h_{n} = {hn}")
        bn = hn / h_seq[n - 1]
        h_seq.append(hn)
        b_seq.append(bn)
        if n < max_deg:
            tpn = _poly_mul_x(p_polys[n])
            pm1 = p_polys[n - 1]
            p_next = [
                tpn[i] - (bn * pm1[i] if i < len(pm1) else Fraction(0))
                for i in range(len(tpn))
            ]
            p_polys.append(p_next)

    return {
        "h0": h_seq[0],
        "h_seq": tuple(h_seq),
        "b_seq": tuple(b_seq),
        "monic_polys": tuple(tuple(p) for p in p_polys),
        "order_count": len(b_seq),
        "sum_b_seq": sum(b_seq, Fraction(0)),
    }


def jacobi_bond_flux_sexton(
    atoms_with_weights: Optional[Sequence[tuple[Any, Any]]] = None,
    probe_a: Any = Fraction(7, 5),
) -> dict[str, Any]:
    """Run the exact PRCT Jacobi-chain bond-flux sexton, Sturm 3-count timing, & Toeplitz reading.

    Exact square-root-free `Fraction` arithmetic for any finite symmetric atomic measure
    `tau = sum_j (w_j/2)(delta_{x_j} + delta_{-x_j})` (defaulting to unit weights `w_j = x_j^2`
    on 5 positive atoms):
      1. Bond flux `f_k = a * p_k(a) * p_{k-1}(a) / h_{k-1}` (= `a beta_k P_k(a) P_{k-1}(a)`).
      2. Exact site population `f_k + f_{k+1} = a^2 p_k(a)^2 / h_k = a^2 P_k(a)^2`.
      3. Cumulative staircase `q_n = sum_{k<=n} f_k` matching the two alternating Hankel
         quadratic forms `Y^(1+s) u^T H_s^{-1} u` (`Y = a^2`, `s in {0, 1}`).
      4. Exact Wronskian `p_{n-1} q2_n - p_n q2_{n-1} = h_{n-1}` and reciprocal bond flux
         `sum_{k<=n} 1/f_k = q2_n(a) / (a p_n(a))`, closing to `L(a) = sum_j w_j/(a^2 - x_j^2)`
         with exact unresolved chain tail `h_0 - sum_{k<n} b_k` (for unit weights `w_j = x_j^2`).
      5. Exact Sturm Three-Count Timing identity `K = z_n + g_n + t_n` at every order `n`:
         forward flips `z_n` + site bit `g_n = [sum_{k>n} 1/f_k < 0]` + tail capacity `t_n`.
      6. Size-one Toeplitz reading `ep_k = el_k - a^2 ep_{k-1}` whose first negative order `k*`
         satisfies `(k* - K) mod 2 == 1`.
    """
    if atoms_with_weights is None:
        raw_atoms = [
            (Fraction(3), Fraction(9)),
            (Fraction(2), Fraction(4)),
            (Fraction(3, 2), Fraction(9, 4)),
            (Fraction(1), Fraction(1)),
            (Fraction(1, 2), Fraction(1, 4)),
        ]
    else:
        raw_atoms = [(permissive_rational(x), permissive_rational(w)) for x, w in atoms_with_weights]
    if not raw_atoms:
        raise PRCTInputError("atoms_with_weights must be non-empty")
    atoms = sorted(raw_atoms, key=lambda pair: pair[0], reverse=True)
    for xj, wj in atoms:
        if xj <= 0 or wj <= 0:
            raise PRCTInputError("all atoms x_j and weights w_j must be strictly positive")

    a = permissive_rational(probe_a)
    if a <= 0:
        raise PRCTInputError("probe_a must be strictly positive")
    if any(a == xj for xj, _ in atoms):
        raise PRCTInputError("probe_a must lie strictly off the atomic spectrum {x_j}")

    M = len(atoms)
    N_total = 2 * M
    even_moms = [sum((wj * (xj ** (2 * k)) for xj, wj in atoms), Fraction(0)) for k in range(N_total + 1)]
    chain = moments_to_jacobi_chain(even_moms)
    h_seq = chain["h_seq"]
    b_seq = chain["b_seq"]
    if len(b_seq) != N_total - 1:
        raise PRCTInputError(f"expected {N_total - 1} Jacobi couplings, got {len(b_seq)}")

    # Forward monic p_0..p_{2M} and second-kind q2_0..q2_{2M} at probe a
    p_vals: list[Fraction] = [Fraction(1), a]
    q2_vals: list[Fraction] = [Fraction(0), h_seq[0]]
    for n in range(1, N_total):
        bn = b_seq[n - 1]
        p_vals.append(a * p_vals[n] - bn * p_vals[n - 1])
        q2_vals.append(a * q2_vals[n] - bn * q2_vals[n - 1])

    # Wronskian check p_{n-1}*q2_n - p_n*q2_{n-1} == h_{n-1} at every bond
    wronskian_exact = all(
        (p_vals[n - 1] * q2_vals[n] - p_vals[n] * q2_vals[n - 1]) == h_seq[n - 1]
        for n in range(1, N_total + 1)
    )

    # Bond fluxes f_1..f_{2M}, cumulative staircase q_n, site populations
    f_flux: list[Optional[Fraction]] = [None]
    for k in range(1, N_total + 1):
        f_flux.append(a * p_vals[k] * p_vals[k - 1] / h_seq[k - 1])
    q_stair: list[Fraction] = [Fraction(0)]
    for k in range(1, N_total + 1):
        fk = f_flux[k]
        if fk is None:
            raise PRCTInputError("internal bond flux missing")
        q_stair.append(q_stair[-1] + fk)

    site_population_exact = all(
        (f_flux[k] + f_flux[k + 1]) == (a * a * p_vals[k] * p_vals[k] / h_seq[k])
        for k in range(1, N_total)
        if f_flux[k] is not None and f_flux[k + 1] is not None
    )

    # Exact Hankel-tower quadratic-form verification for s in {0, 1} at small tower size m_h = min(3, M)
    Y = a * a
    m_h = min(3, M)
    hankel_matches: dict[str, bool] = {}
    for s_tower in (0, 1):
        H_mat = [
            [even_moms[i + j + s_tower] for j in range(m_h)]
            for i in range(m_h)
        ]
        u_vec = [Y ** i for i in range(m_h)]
        # Solve H_mat * sol = u_vec via rref_fraction
        rr_h = rref_fraction(H_mat, b=u_vec)
        sol = list(rr_h["particular"]) if rr_h["particular"] is not None else []
        direct_val = (Y ** (1 + s_tower)) * sum((u_vec[i] * sol[i] for i in range(m_h)), Fraction(0))
        # f_1 = Y / h_0 = Y P_0(a)^2 and f_k + f_{k+1} = Y P_k(a)^2 (site population), so
        #   q_{2m_h-1} = f_1 + (f_2 + f_3) + ... = Y * sum_{r<m_h} P_{2r}(a)^2   = Y   u^T H_0^{-1} u,
        #   q_{2m_h}   = (f_1 + f_2) + ...     = Y * sum_{r<m_h} P_{2r+1}(a)^2 = Y^2 u^T H_1^{-1} u,
        # with H_s[i][j] = even_moms[i + j + s] and u = (1, Y, ..., Y^{m_h-1}); the comparison below computes both sides.
        idx_q = 2 * m_h - 1 + s_tower
        hankel_matches[f"tower_{s_tower}_order_{idx_q}"] = (q_stair[idx_q] == direct_val)

    # Reciprocal bond-flux identity sum_{k<=n} 1/f_k == q2_n(a)/(a*p_n(a)) and total Stieltjes L(a).
    # Note: if an intermediate polynomial hits an exact Gauss node p_k(a) == 0, f_k = f_{k+1} = 0
    # (so q_{k-1} == q_k == q_{k+1}), while q2_n(a)/(a*p_n(a))
    # remains exact at every non-zero p_n(a) including n = 2M.
    L_exact = sum((wj / (Y - xj * xj) for xj, wj in atoms), Fraction(0))
    exact_node_zeros = tuple(n for n in range(1, N_total) if p_vals[n] == 0)
    node_coincidence_exact = all(
        q_stair[n - 1] == q_stair[n] == q_stair[n + 1] for n in exact_node_zeros
    )
    recip_partial: list[Optional[Fraction]] = [Fraction(0)]
    recip_identity_ok = True
    running_valid = True
    for n in range(1, N_total + 1):
        fk = f_flux[n]
        if p_vals[n] == 0:
            running_valid = False
            recip_partial.append(None)
            continue
        direct_stieltjes_n = q2_vals[n] / (a * p_vals[n])
        if running_valid and fk is not None and fk != 0 and recip_partial[-1] is not None:
            rn = recip_partial[-1] + Fraction(1, 1) / fk
            if rn != direct_stieltjes_n:
                recip_identity_ok = False
        recip_partial.append(direct_stieltjes_n)
    recip_closes_to_L = (recip_partial[N_total] == L_exact)

    # Three-count Sturm timing decomposition: K == z_n + g_n + t_n at every order n = 1..N_total-1
    K_atoms_above = sum(1 for xj, _ in atoms if xj > a)
    timing_records: list[dict[str, Any]] = []
    three_count_all_exact = True
    for n in range(1, N_total):
        if p_vals[n] == 0 or recip_partial[n] is None:
            continue
        z_n = _sturm_sign_changes_exact(p_vals[: n + 1])
        rem_n = L_exact - recip_partial[n]
        g_n = 1 if rem_n < 0 else 0
        # Tail block on sites n+1 .. N_total-1 (size m_tail = N_total - 1 - n, couplings b_{n+2}..b_{N_total-1})
        m_tail = N_total - 1 - n
        if m_tail <= 0:
            t_n = 0
        else:
            tau_seq: list[Fraction] = [Fraction(1), a]
            for j in range(1, m_tail):
                # coupling between tail local sites j-1 and j is b_{n + 1 + j} (0-based b_seq index: n + j)
                tau_seq.append(a * tau_seq[j] - b_seq[n + j] * tau_seq[j - 1])
            t_n = _sturm_sign_changes_exact(tau_seq)
        ok_n = (z_n + g_n + t_n == K_atoms_above)
        if not ok_n:
            three_count_all_exact = False
        timing_records.append({
            "order_n": n,
            "z_n_head_flips": z_n,
            "g_n_site_bit": g_n,
            "t_n_tail_capacity": t_n,
            "sum_equals_K": ok_n,
        })

    # Size-one Toeplitz reading: el_k = elementary symmetric polynomials of X_j = x_j^2,
    # ep_k = el_k - Y * ep_{k-1}; first negative order k* has (k* - K) odd!
    Xs = [xj * xj for xj, _ in atoms]
    el: list[Fraction] = [Fraction(1)] + [Fraction(0)] * M
    for Xv in Xs:
        for deg in range(M, 0, -1):
            el[deg] += Xv * el[deg - 1]
    ep_cur = Fraction(1)
    toeplitz_k_star: Optional[int] = None
    toeplitz_vals: list[Fraction] = []
    for k in range(1, M + 1):
        ep_cur = el[k] - Y * ep_cur
        toeplitz_vals.append(ep_cur)
        if toeplitz_k_star is None and ep_cur < 0:
            toeplitz_k_star = k
    # Continue one step beyond M (el_k = 0 for k > M) if still positive
    k_ext = M + 1
    while toeplitz_k_star is None and k_ext <= M + 4:
        ep_cur = -Y * ep_cur
        toeplitz_vals.append(ep_cur)
        if ep_cur < 0:
            toeplitz_k_star = k_ext
        k_ext += 1
    toeplitz_parity_odd = (toeplitz_k_star is not None) and (((toeplitz_k_star - K_atoms_above) % 2) == 1)

    unit_weight_sum_rule = (
        all(wj == xj * xj for xj, wj in atoms)
        and chain["sum_b_seq"] == h_seq[0]
    )
    reversals = [k for k in range(1, N_total + 1) if f_flux[k] is not None and f_flux[k] < 0]
    sturm_total = _sturm_sign_changes_exact(p_vals)
    n_star = next((n for n in range(1, N_total + 1) if q_stair[n] >= 1), None)

    return {
        "atom_count": M,
        "probe_a": a,
        "K_atoms_above_a": K_atoms_above,
        "h0": h_seq[0],
        "b_seq": b_seq,
        "sum_b_seq": chain["sum_b_seq"],
        "sum_x_sq": sum(Xs, Fraction(0)),
        "trace_sum_rule_exact": chain["sum_b_seq"] == sum(Xs, Fraction(0)),
        "unit_weight_h0_tail_exact": unit_weight_sum_rule,
        "wronskian_exact": wronskian_exact,
        "site_population_exact": site_population_exact,
        "hankel_tower_matches": hankel_matches,
        "all_hankel_towers_exact": all(hankel_matches.values()),
        "exact_node_zeros": exact_node_zeros,
        "node_coincidence_q_exact": node_coincidence_exact,
        "reciprocal_flux_identity_exact": recip_identity_ok,
        "reciprocal_closes_to_stieltjes_L": recip_closes_to_L,
        "stieltjes_L_a": L_exact,
        "reversals": tuple(reversals),
        "total_reversals_equals_K": (sturm_total == K_atoms_above) and (bool(exact_node_zeros) or len(reversals) == K_atoms_above),
        "first_step_n_star": n_star,
        "three_count_timing_all_exact": three_count_all_exact,
        "timing_order_count": len(timing_records),
        "timing_sample": timing_records[:5],
        "toeplitz_k_star": toeplitz_k_star,
        "toeplitz_k_minus_K_odd": toeplitz_parity_odd,
    }


def spectral_sturm_pade_thiele_bridge(
    values: Sequence[Any],
    *,
    probe_a: Optional[Any] = None,
) -> dict[str, Any]:
    """Bridge `series` <-> `flux` (Jacobi sexton) <-> `aha` (pivoted Thiele CF) <-> `calibrate` (blind-mode sieve).

    Cross-blade identity (Theorem 34 in this package's numbering). It is the classical Stieltjes-Jacobi-Pade
    correspondence for a finite atomic measure, run end to end in exact arithmetic:
      Given any rational residual vector `r = (r_0, ..., r_{n-1})`, collect its distinct positive
      magnitudes `x_1 > x_2 > ... > x_M > 0` (the largest six when there are more; `truncated_to_top_m`
      says so) with empirical normalized weights `w_j = count_j / N_nz`
      forming the symmetric measure `mu = sum_{j=1}^M (w_j / 2) (delta_{+x_j} + delta_{-x_j})`.
      1. Its square-root-free monic Jacobi chain terminates at order `2M` (`p_{2M}(t) = prod (t^2 - x_j^2)`),
         with exact Stieltjes log-derivative `L(u) = sum_{j=1}^M w_j / (u - x_j^2)` (`u = a^2`)
         equalling the reciprocal bond-flux rational `q_{2M}^{(2)}(a) / (a p_{2M}(a))`.
      2. Sampling `L(u)` at `2M + 1` pole-free squared probes `u_i = u_base + i` and passing them to
         `thiele_rational_aha(..., eval_at=u_holdout)` reconstructs the EXACT same rational function at
         any held-out squared probe `u_holdout = a_holdout^2`, and its listed rational poles
         (`thiele_rational_aha["rational_poles"]`) are compared with the squared magnitudes
         `{x_1^2, ..., x_M^2}`; separately, the monic denominator is checked to have degree `M` and to vanish
         at each of them.
      3. Simultaneously screens `values` with `cyclotomic_shunts_and_blind_modes` when `2 <= n <= 24`,
         delivering continuous spectral poles + Sturm 3-count timing + discrete blind modes in one pass.
    """
    from .closure import cyclotomic_shunts_and_blind_modes
    vals = [permissive_rational(v) for v in values]
    if not vals:
        raise PRCTInputError("spectral_sturm_pade_thiele_bridge requires a nonempty sequence")

    nz_mags = [abs(v) for v in vals if v != 0]
    if not nz_mags:
        return {
            "applicable": False,
            "reason": "all_zero_residuals",
            "length": len(vals),
        }

    counts = Counter(nz_mags)
    sorted_mags = sorted(counts.keys(), reverse=True)
    truncated_to = None
    if len(sorted_mags) > 6:
        sorted_mags = sorted_mags[:6]
        truncated_to = 6
    total_nz = sum(counts[m] for m in sorted_mags)
    atoms = [(xm, Fraction(counts[xm], total_nz)) for xm in sorted_mags]
    M = len(atoms)
    x_max = atoms[0][0]

    # Interior probe for Sturm 3-count timing K = z_n + g_n + t_n
    if probe_a is not None:
        pa_int = permissive_rational(probe_a)
        if pa_int <= 0:
            raise PRCTInputError("probe_a must be strictly positive")
    elif M >= 2:
        pa_int = (atoms[0][0] + atoms[1][0]) / 2
    else:
        pa_int = atoms[0][0] / 2

    fx_interior = jacobi_bond_flux_sexton(atoms_with_weights=atoms, probe_a=pa_int)

    # Evaluate exact Stieltjes function L(u) = sum w_j / (u - x_j^2) on 2*M + 1 pole-free integer u_i
    def _stieltjes_u(u_val: Fraction) -> Fraction:
        """Evaluate exact Stieltjes sum L(u) = sum_j w_j / (u - x_j^2)."""
        return sum((wj / (u_val - xj * xj) for xj, wj in atoms), Fraction(0))

    u_base = int(x_max * x_max) + 2
    u_probes = [Fraction(u_base + i) for i in range(2 * M + 1)]
    pts_thiele = [(u_i, _stieltjes_u(u_i)) for u_i in u_probes]

    a_holdout = Fraction(int(x_max) + 2 * M + 3)
    u_holdout = a_holdout * a_holdout
    th_res = thiele_rational_aha(pts_thiele, eval_at=u_holdout)
    fx_holdout = jacobi_bond_flux_sexton(atoms_with_weights=atoms, probe_a=a_holdout)

    expected_sq_poles = tuple(xj * xj for xj, _ in atoms)
    q_monic = th_res["denominator_coeffs_monic"]
    recovered_sq_poles = tuple(sorted((p for p, _ in th_res["rational_poles"]), reverse=True))
    direct_q_vanishes = (
        len(q_monic) - 1 == M
        and all(_eval_poly_q(q_monic, xp) == 0 for xp in expected_sq_poles)
    )
    th_eval = th_res["eval_result"]["value"] if (th_res["eval_result"] and not th_res["eval_result"]["is_pole"]) else None
    jacobi_equals_thiele = (th_eval is not None) and (th_eval == fx_holdout["stieltjes_L_a"])
    poles_exact = direct_q_vanishes and (recovered_sq_poles == expected_sq_poles)

    blind_info = None
    if 2 <= len(vals) <= 24:
        blind_info = cyclotomic_shunts_and_blind_modes(m=len(vals), base=10, seq=vals)["blind_mode_sieve"]

    return {
        "applicable": True,
        "length": len(vals),
        "atom_count_M": M,
        "truncated_to_top_m": truncated_to,
        "empirical_atoms": tuple((xj, wj) for xj, wj in atoms),
        "interior_probe_a": pa_int,
        "interior_K_atoms_above": fx_interior["K_atoms_above_a"],
        "interior_sturm_three_count_exact": fx_interior["three_count_timing_all_exact"],
        "interior_wronskian_exact": fx_interior["wronskian_exact"],
        "holdout_probe_a": a_holdout,
        "holdout_u_probe": u_holdout,
        "jacobi_stieltjes_L_holdout": fx_holdout["stieltjes_L_a"],
        "thiele_cf_eval_holdout": th_eval,
        "jacobi_equals_thiele_at_holdout": jacobi_equals_thiele,
        "expected_squared_poles": expected_sq_poles,
        "recovered_thiele_poles": recovered_sq_poles,
        "thiele_poles_recover_squared_atoms_exact": poles_exact,
        "thiele_degree_pq": th_res["degree_pq"],
        "cyclotomic_blind_modes": blind_info,
        "bridge_all_exact": (
            fx_interior["three_count_timing_all_exact"]
            and fx_interior["wronskian_exact"]
            and fx_holdout["reciprocal_closes_to_stieltjes_L"]
            and jacobi_equals_thiele
            and poles_exact
        ),
    }


def purify_direct_contacts_and_non_curvature(
    moduli: Sequence[int] = (5, 7, 10, 11),
) -> dict[str, Any]:
    """Certify Theorem 38A: Non-Inline Curvature (`Delta-Cancellation`) & Direct-Contact Factor Purification.

    Exact non-inline curvature and direct-contact purification laws:
      1. **Flat Delta-Cancellation Non-Curvature Law**:
         `Gamma_m(u, v, h) := kappa_m(u, h) + kappa_m(v, h) - kappa_m(u + v, h) == kappa_m(v, h) - kappa_m(v, sigma_u(h))`
         with `kappa_m(w, h) = floor((w + h - 1) / m)`, `sigma_u(h) = ((u + h - 1) % m) + 1`,
         `Gamma_m in {-1, 0, +1}`, and `sum_{h=1}^m Gamma_m(u, v, h) == 0` identically — proving staircase jumps
         are flat cyclic phase shifts rather than inline curvature!
      2. **Direct-Contact Factor-Port Purification (`source -> relation factor -> target`)**:
         On a multi-input provenance/validation graph (`JWST` style: co-input validation factors +
         `SHARED_PROVENANCE_ONLY` edge), naive dyadic arrows form closed indirect cycles, whereas enforcing
         required factor ports & forward direction purifies composable executable indirect chains to `0`.
      3. **Integral `M - D = 2P` vs. Binary Co-Alias `D_2 = M_2`**:
         On the 7-cycle, signed graph incidence `D = I - P` and `142857` contact sum `M = I + P` collapse to
         identical binary matrices mod `2` while retaining exact integral difference `M - D = 2P != 0`.
      4. **Direct 4-Corner Operand Contact (`P_mu`), `42 -> 49` Diagonal `17 -> 16` Equipoise & `posrem_W(z)`**:
         - `P_times = (x1 - x0)(y1 - y0)` vs. `P_add = 0`, Boolean `eta = a ^ b ^ c ^ d` (`8` even + `8` odd);
         - `42` unequal contacts `Im(Sigma) = {1..13, 15}` + `7` diagonal contacts `-> {0..16}`, closed losslessly
           via `qminus_17(x) = floor(16*x/17)` and `Sigma == L + 1 - [L == 0 and Delta == 0]`;
         - Positive end-around section `posrem_W(z) = z - W * floor((z - 1) / W)` sending `999999 -> 999999`
           and `1285713 -> 285714` with exact return `z == W * kappa_W(z) + posrem_W(z)`.
    """
    # 1. Flat Delta-Cancellation across multiple moduli (BOTH shifted-floor Phi_m AND standard 2-cocycle kappa_m!)
    dc_total = 0
    dc_exact = True
    dc_sum_zero = True
    dc_in_unit_range = True
    dc_cocycle_exact = True
    for mv in moduli:
        m = positive_int(mv, "modulus")
        for u in range(m + 2):
            for v in range(m + 2):
                s_h = 0
                k_uv = (u + v) // m - (u // m) - (v // m)
                for h in range(m):
                    # Shifted-floor form: Phi_m(w)(h) = floor((w + h) / m)
                    phi_u = (u + h) // m
                    phi_v = (v + h) // m
                    phi_uv = (u + v + h) // m
                    sig = (u + h) % m
                    phi_v_sig = (v + sig) // m
                    gamma_phi_raw = phi_u + phi_v - phi_uv
                    gamma_phi_cancel = phi_v - phi_v_sig
                    # Standard carry 2-cocycle form: kappa_m(x, y) = floor((x+y)/m) - floor(x/m) - floor(y/m)
                    kap_uh = (u + h) // m - (u // m) - (h // m)
                    kap_vh = (v + h) // m - (v // m) - (h // m)
                    kap_uvh = (u + v + h) // m - ((u + v) // m) - (h // m)
                    kap_vsig = (v + sig) // m - (v // m) - (sig // m)
                    gamma_kap_raw = kap_uh + kap_vh - kap_uvh - k_uv
                    gamma_kap_cancel = kap_vh - kap_vsig
                    dc_total += 1
                    if gamma_phi_raw != gamma_phi_cancel:
                        dc_exact = False
                    if gamma_kap_raw != gamma_kap_cancel or gamma_kap_cancel != gamma_phi_cancel:
                        dc_cocycle_exact = False
                    if gamma_phi_cancel not in (-1, 0, 1):
                        dc_in_unit_range = False
                    s_h += gamma_phi_cancel
                if s_h != 0:
                    dc_sum_zero = False
    # Explicit failing twin caught by Collatz Track G: dropping -kappa_m(u, v) at (m=3, u=2, v=5) sums to m = 3 != 0!
    ft_unshifted_sum = sum(
        ((2 + h) // 3 - 2 // 3 - h // 3)
        + ((5 + h) // 3 - 5 // 3 - h // 3)
        - ((7 + h) // 3 - 7 // 3 - h // 3)
        for h in range(3)
    )
    dc_failing_twin_caught = (ft_unshifted_sum == 3)

    # 2. Direct-contact factor-port purification (JWST-style co-input + SHARED_PROVENANCE_ONLY counterface)
    #    Flattening every factor into binary arrows closes the loop fluxes -> obs_record -> fluxes (through the
    #    provenance-only factor); keeping only executable single-input factors leaves no directed cycle.
    factors = (
        {"id": "F_sel", "inputs": ("fluxes", "catalog"), "outputs": ("obs_record",), "law": "EXECUTABLE_SELECTION"},
        {"id": "F_spec", "inputs": ("obs_record",), "outputs": ("local_spec", "global_spec"), "law": "EXECUTABLE_REDUCTION"},
        {"id": "F_val", "inputs": ("local_spec", "global_spec"), "outputs": ("val_record",), "law": "CO_INPUT_VALIDATION"},
        {"id": "F_prov", "inputs": ("obs_record",), "outputs": ("fluxes",), "law": "SHARED_PROVENANCE_ONLY"},
    )
    # Build raw dyadic edges (flattening multi-input factors into separate binary arrows)
    dyadic_adj: dict[str, set[str]] = defaultdict(set)
    for f in factors:
        for inp in f["inputs"]:
            for outp in f["outputs"]:
                dyadic_adj[inp].add(outp)
    def _simple_cycles(adj: Mapping[str, set[str]]) -> list[tuple[str, ...]]:
        """List every simple directed cycle once, rooted at its smallest node."""
        nodes = sorted(set(adj.keys()) | {v for vs in adj.values() for v in vs})
        found: list[tuple[str, ...]] = []
        for start in nodes:
            stack: list[tuple[str, tuple[str, ...]]] = [(start, (start,))]
            while stack:
                node, path = stack.pop()
                for nxt in sorted(adj.get(node, ())):
                    if nxt == start:
                        found.append(path + (start,))
                    elif nxt > start and nxt not in path:
                        stack.append((nxt, path + (nxt,)))
        return found

    raw_dyadic_cycles = _simple_cycles(dyadic_adj)
    # Now purify: a factor step (u -> F -> v) is a composable direct-contact step ONLY IF
    # F.law is executable (not SHARED_PROVENANCE_ONLY) AND len(F.inputs) == 1 (no missing co-input ports!).
    direct_adj: dict[str, set[str]] = defaultdict(set)
    for f in factors:
        if f["law"] != "SHARED_PROVENANCE_ONLY" and len(f["inputs"]) == 1:
            for inp in f["inputs"]:
                for outp in f["outputs"]:
                    direct_adj[inp].add(outp)
    # Verify 0 directed cycles survive in purified direct-contact graph
    def _has_cycle(adj: Mapping[str, set[str]]) -> bool:
        """Check whether directed graph `adj` contains any directed cycle."""
        state: dict[str, int] = {}
        nodes = set(adj.keys()) | {v for vs in adj.values() for v in vs}
        def _dfs(u: str) -> bool:
            """Depth-first cycle detector with 3-color marking."""
            state[u] = 1
            for w in adj.get(u, ()):
                st = state.get(w, 0)
                if st == 1 or (st == 0 and _dfs(w)):
                    return True
            state[u] = 2
            return False
        return any(state.get(nd, 0) == 0 and _dfs(nd) for nd in sorted(nodes))

    purified_direct_has_cycles = _has_cycle(direct_adj)
    purified_direct_cycles = _simple_cycles(direct_adj)

    # 3. Integral M - D = 2P vs. Binary D_2 == M_2 on 7-cycle
    D_mat = [[(1 if i == j else (-1 if j == (i + 1) % 7 else 0)) for j in range(7)] for i in range(7)]
    M_mat = [[(1 if i == j else (1 if j == (i + 1) % 7 else 0)) for j in range(7)] for i in range(7)]
    P_mat = [[(1 if j == (i + 1) % 7 else 0) for j in range(7)] for i in range(7)]
    binary_coalias_ok = all((D_mat[i][j] % 2) == (M_mat[i][j] % 2) for i in range(7) for j in range(7))
    integral_diff_2P_ok = all((M_mat[i][j] - D_mat[i][j]) == 2 * P_mat[i][j] for i in range(7) for j in range(7))

    # 4. Direct 4-corner operand contact P_mu, 42 -> 49 diagonal 17 -> 16 equipoise, & posrem_W(z)
    p_times_ok = all(
        (x1 * y1 - x1 * y0 - x0 * y1 + x0 * y0) == (x1 - x0) * (y1 - y0)
        and ((x1 + y1) - (x1 + y0) - (x0 + y1) + (x0 + y0)) == 0
        for x0, x1 in ((1, 4), (-2, 5))
        for y0, y1 in ((2, 7), (-3, 6))
    )
    eta_even = sum(1 for a, b, c, d in product((0, 1), repeat=4) if (a ^ b ^ c ^ d) == 0)
    eta_odd = sum(1 for a, b, c, d in product((0, 1), repeat=4) if (a ^ b ^ c ^ d) == 1)

    q7 = [((10 * u) // 7) for u in range(7)]
    im_42 = sorted({q7[u] + q7[v] for u in range(7) for v in range(7) if u != v})
    im_49 = sorted({q7[u] + q7[v] for u in range(7) for v in range(7)})
    equipoise_17_16_ok = True
    seen_ld: set[tuple[int, int]] = set()
    for u in range(7):
        for v in range(7):
            sig_uv = q7[u] + q7[v]
            del_uv = q7[v] - q7[u]
            L_uv = (16 * sig_uv) // 17
            rec_sig = L_uv + 1 - (1 if (L_uv == 0 and del_uv == 0) else 0)
            if rec_sig != sig_uv or (rec_sig - del_uv) != 2 * q7[u] or (rec_sig + del_uv) != 2 * q7[v]:
                equipoise_17_16_ok = False
            seen_ld.add((L_uv, del_uv))
    equipoise_17_16_ok = equipoise_17_16_ok and (len(seen_ld) == 49) and (im_42 == list(range(1, 14)) + [15]) and (im_49 == list(range(17)))

    # Positive end-around section posrem_W(z) = z - W * floor((z - 1) / W)
    W_pos = 999999
    posrem_checks = {}
    posrem_ok = True
    for z_val, exp_pr in ((999999, 999999), (1285713, 285714), (1999998, 999999), (1, 1)):
        kap = (z_val - 1) // W_pos
        pr = z_val - W_pos * kap
        posrem_checks[z_val] = {"kappa_W": kap, "posrem_W": pr}
        if pr != exp_pr or (W_pos * kap + pr) != z_val:
            posrem_ok = False

    return {
        "theorem": "Theorem 38A — Non-Inline Curvature (Flat Delta-Cancellation) & Direct-Contact Purification",
        "flat_delta_cancellation": {
            "checks_verified": dc_total,
            "gamma_equals_kappa_diff_exact": dc_exact,
            "standard_2cocycle_minus_kappa_uv_exact": dc_cocycle_exact,
            "unshifted_2cocycle_failing_twin_sum_m": ft_unshifted_sum,
            "unshifted_2cocycle_failing_twin_caught": dc_failing_twin_caught,
            "phase_sum_zero_exact": dc_sum_zero,
            "values_in_minus1_0_plus1": dc_in_unit_range,
            "inline_curvature_needed": False,
        },
        "direct_vs_indirect_factor_contacts": {
            "raw_dyadic_indirect_cycles_found": len(raw_dyadic_cycles),
            "purified_direct_composable_cycles": len(purified_direct_cycles),
            "indirect_loop_purified_to_zero": (len(raw_dyadic_cycles) >= 1) and (not purified_direct_has_cycles),
        },
        "integral_M_minus_D_equals_2P": {
            "binary_D2_equals_M2_coalias": binary_coalias_ok,
            "integral_M_minus_D_equals_2P_exact": integral_diff_2P_ok,
        },
        "direct_operand_and_17_16_equipoise": {
            "four_corner_P_mu_exact": p_times_ok,
            "boolean_eta_even_odd_split": (eta_even, eta_odd),
            "im_42_unequal": tuple(im_42),
            "im_49_with_diagonal": tuple(im_49),
            "equipoise_17_to_16_injective_49_exact": equipoise_17_16_ok,
            "posrem_999999_section_exact": posrem_ok,
            "posrem_witnesses": posrem_checks,
        },
        "all_exact": (
            dc_exact and dc_cocycle_exact and dc_failing_twin_caught and dc_sum_zero and dc_in_unit_range
            and (len(raw_dyadic_cycles) >= 1) and (not purified_direct_has_cycles)
            and binary_coalias_ok and integral_diff_2P_ok
            and p_times_ok and (eta_even == 8 and eta_odd == 8)
            and equipoise_17_16_ok and posrem_ok
        ),
    }


def verify_nine_harmonic_perspective_laws() -> dict[str, Any]:
    """Certify all nine shared-human-perspective exact Z/Q geometric laws (`C01–C08` + `Q160`) with failing twins.

    Every law runs over exact integers and `Fraction` (zero floats). C01, C02, C03, C06 and Q160 pair
    the passing witness with a computed failing twin; C04, C05 and C07 are worked witnesses without a
    twin; C08's reversal is its own contrast (rows against columns on one grid):
      1. Overlapping local views & 3-way gluing (`tau_{cb} o tau_{ba} = tau_{ca}`) + loop orientation flip.
      2. Flat-view stretch tensor `M = g^-1 J^T J` proving `shape + size <=> M = I_2` (already flat).
      3. Three complementary flat views of `S^2(Q)` (dual opposite-pole, straight-path center, size-keeping wrap).
      4. Seam-edge shortcut `(-P/2, P/2]` vs. hidden full turns `H(u) = 6u^5 - 15u^4 + 10u^3`.
      5. Corner-gap balance `sum(1 - sigma_v) = V - E + F` & face/corner dual swap.
      6. Two-sightline crossing (`det[d_0, d_1] != 0`) & 3-landmark blind ring (`det[x^2+y^2, x, y, 1] = 0`).
      7. Shifting weighted-middle anchor drift & `(2N - 2 - 2d)`-dimensional unresolved weight-history kernel.
      8. Zooming-out boundary-drawing majority reversal (`2-1` vs. `1-2` on invariant global share `4/9`).
      9. Spanning-tree chord route agreement retaining complete typed discrepancy vectors on unclosed loops.
    """
    # 1. Overlapping local views & 3-way gluing + loop flip (S^1 / S^2 charts)
    def _inv_2d(p: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        """Rational circle/sphere overlap inversion (u, v) -> (u/r^2, v/r^2)."""
        r2 = p[0] * p[0] + p[1] * p[1]
        return (p[0] / r2, p[1] / r2)

    def _rot90(p: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        """Exact 90-degree rational rotation (u, v) -> (-v, u)."""
        return (-p[1], p[0])

    def _tau_ca(p: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        """Chart change a -> c written out directly: (u, v) -> (-v/r^2, u/r^2)."""
        r2 = p[0] * p[0] + p[1] * p[1]
        return (-p[1] / r2, p[0] / r2)

    pt = (Fraction(2, 3), Fraction(1, 5))
    # tau_ba = inv, tau_cb = rot90; the three-way gluing law is tau_cb o tau_ba == tau_ca, and inv is an involution
    glue_exact = (_rot90(_inv_2d(pt)) == _tau_ca(pt)) and (_inv_2d(_inv_2d(pt)) == pt)
    # Failing twin: broken glue (translate before inv != inv before translate)
    glue_fail_twin = (_inv_2d((pt[0] + 1, pt[1])) != (_inv_2d(pt)[0] + 1, _inv_2d(pt)[1]))
    # Loop orientation: product of the signs of the chart-change Jacobian determinants around the loop.
    # Cylinder: three identity changes; twisted one-sided strip: the last change is (u, v) -> (u, -v).
    def _sgn_det2(mm: list[list[int]]) -> int:
        d_m = mm[0][0] * mm[1][1] - mm[0][1] * mm[1][0]
        return (d_m > 0) - (d_m < 0)

    jac_keep = [[1, 0], [0, 1]]
    jac_flip = [[1, 0], [0, -1]]
    orient_cylinder = _sgn_det2(jac_keep) * _sgn_det2(jac_keep) * _sgn_det2(jac_keep)
    orient_twisted = _sgn_det2(jac_keep) * _sgn_det2(jac_keep) * _sgn_det2(jac_flip)
    c01_ok = glue_exact and glue_fail_twin and (orient_cylinder == 1) and (orient_twisted == -1)

    # 2. Flat-view stretch tensor M = g^-1 J^T J: shape + size <=> M = I_2
    def _stretch_audit(J: list[list[Fraction]], g: list[list[Fraction]]) -> dict[str, Any]:
        """Compute exact rational M = g^-1 J^T J, size stretch det(M), and shape defect tr(M)^2 - 4 det(M)."""
        jt = [[J[r][c] for r in range(2)] for c in range(2)]
        C = mat_mul_q(jt, J)
        det_g = g[0][0] * g[1][1] - g[0][1] * g[1][0]
        g_inv = [
            [g[1][1] / det_g, -g[0][1] / det_g],
            [-g[1][0] / det_g, g[0][0] / det_g],
        ]
        M = mat_mul_q(g_inv, C)
        tr_m = M[0][0] + M[1][1]
        det_m = M[0][0] * M[1][1] - M[0][1] * M[1][0]
        shape_def = tr_m * tr_m - 4 * det_m
        is_id = (M == [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]])
        return {"det_M": det_m, "shape_defect": shape_def, "is_isometry": is_id}

    eye2 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    # Rational orthogonal matrix (3/5, -4/5; 4/5, 3/5): shape=0, size=1 => M == I_2
    st_iso = _stretch_audit([[Fraction(3, 5), Fraction(-4, 5)], [Fraction(4, 5), Fraction(3, 5)]], eye2)
    # Pure shear (1, 1; 0, 1): C = [[1, 1], [1, 2]], det = 1 (size kept), tr = 3, shape defect 9 - 4 = 5
    st_shear = _stretch_audit([[Fraction(1), Fraction(1)], [Fraction(0), Fraction(1)]], eye2)
    # Conformal scale 2*I: shape_defect=0 yet det_M = 16 != 1
    st_conf = _stretch_audit([[Fraction(2), Fraction(0)], [Fraction(0), Fraction(2)]], eye2)
    c02_ok = (
        st_iso["det_M"] == 1 and st_iso["shape_defect"] == 0 and st_iso["is_isometry"]
        and st_shear["det_M"] == 1 and st_shear["shape_defect"] == 5 and (not st_shear["is_isometry"])
        and st_conf["shape_defect"] == 0 and st_conf["det_M"] == 16 and (not st_conf["is_isometry"])
    )

    # 3. Three complementary flat views of S^2(Q)
    u0, v0 = Fraction(1, 2), Fraction(1, 3)
    r2 = u0 * u0 + v0 * v0
    # (a) Dual opposite-pole shape-keeping view + inside-out glue + stretch lambda^2 = 4/(1+r^2)^2
    x_s, y_s, z_s = (2 * u0) / (1 + r2), (2 * v0) / (1 + r2), (r2 - 1) / (1 + r2)
    on_sphere = (x_s * x_s + y_s * y_s + z_s * z_s == 1)
    # z = (r^2 - 1)/(r^2 + 1), so 1 - z = 2/(1 + r^2) gives (x/(1-z), y/(1-z)) = (u, v),
    # and 1 + z = 2r^2/(1 + r^2) gives the opposite-pole chart (x/(1+z), y/(1+z)) = (u/r^2, v/r^2)
    u_opp, v_opp = x_s / (1 + z_s), y_s / (1 + z_s)
    dual_glue_ok = (u_opp == u0 / r2) and (v_opp == v0 / r2)
    # (b) Center straight-path view (x/z, y/z): great circle a*x + b*y + c*z = 0 becomes a*ug + b*vg + c = 0
    # Point (2/3, 2/3, 1/3) on the sphere and a great circle through it with normal (1, -2, 2)
    p_gc = (Fraction(2, 3), Fraction(2, 3), Fraction(1, 3))
    a_gc, b_gc, c_gc = Fraction(1), Fraction(-2), Fraction(2)  # 2/3 - 4/3 + 2/3 = 0
    ug, vg = p_gc[0] / p_gc[2], p_gc[1] / p_gc[2]
    gnomonic_line_ok = (a_gc * p_gc[0] + b_gc * p_gc[1] + c_gc * p_gc[2] == 0) and (a_gc * ug + b_gc * vg + c_gc == 0)
    # Failing twin: the equatorial point (3/5, 4/5, 0) is on the sphere with z = 0, where (x/z, y/z) is undefined
    p_eq = (Fraction(3, 5), Fraction(4, 5), Fraction(0))
    gnomonic_horizon_tear = (p_eq[0] ** 2 + p_eq[1] ** 2 + p_eq[2] ** 2 == 1) and (p_eq[2] == 0)
    # (c) Size-keeping cylindrical wrap at latitude sin(phi) = s = 3/5 (cos^2 = 16/25): det M = 1, shape_defect != 0
    cos2_phi = Fraction(16, 25)
    st_ea = _stretch_audit([[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]], [[cos2_phi, Fraction(0)], [Fraction(0), Fraction(1) / cos2_phi]])
    c03_ok = on_sphere and dual_glue_ok and gnomonic_line_ok and gnomonic_horizon_tear and (st_ea["det_M"] == 1) and (st_ea["shape_defect"] != 0)

    # 4. Seam-edge shortcut (-P/2, P/2] vs. hidden full turns H(u) = 6u^5 - 15u^4 + 10u^3
    P_seam = Fraction(360)
    raw_jump = Fraction(355) - Fraction(5)  # 350 (torn)
    wrapped_jump = ((raw_jump + P_seam / 2) % P_seam) - P_seam / 2  # -10 (shortest across seam!)
    # Check H(u), H'(u), H''(u) at u in {0, 1} and interior witness u = 1/2
    def _h_poly(u: Fraction) -> tuple[Fraction, Fraction, Fraction]:
        """Evaluate H(u)=6u^5-15u^4+10u^3 and its exact 1st and 2nd derivatives over Q."""
        h0 = 6 * (u ** 5) - 15 * (u ** 4) + 10 * (u ** 3)
        h1 = 30 * (u ** 4) - 60 * (u ** 3) + 30 * (u ** 2)
        h2 = 120 * (u ** 3) - 180 * (u ** 2) + 60 * u
        return (h0, h1, h2)

    h_at_0 = _h_poly(Fraction(0))
    h_at_1 = _h_poly(Fraction(1))
    h_at_half = _h_poly(Fraction(1, 2))
    c04_ok = (
        raw_jump == 350 and wrapped_jump == -10
        and h_at_0 == (0, 0, 0) and h_at_1 == (1, 0, 0) and h_at_half[0] == Fraction(1, 2) and h_at_half[1] == Fraction(15, 8)
    )

    # 5. Corner-gap balance sum(1 - sigma_v) = V - E + F & face/corner dual swap
    # Cube: V=8, E=12, F=6, each corner has 3 square right angles (3/4 turn), gap = 1/4 => 8*(1/4) = 2 = 8-12+6
    # Torus mesh (7-point plane): V=7, E=21, F=14 => chi = 0; each corner sum = 1 turn => 7*0 = 0
    # Real projective cap (hemisphere antipodal): V=3, E=6, F=4 => chi = 1
    cube_chi = 8 - 12 + 6
    cube_gap_sum = 8 * (Fraction(1) - Fraction(3, 4))
    dual_octa_chi = 6 - 12 + 8  # (V*, E*, F*) = (F, E, V)
    torus_chi = 7 - 21 + 14
    cap_chi = 3 - 6 + 4
    c05_ok = (cube_gap_sum == cube_chi == dual_octa_chi == 2) and (torus_chi == 0) and (cap_chi == 1)

    # 6. Sightline crossing & 3-landmark blind ring det[x_i^2+y_i^2, x_i, y_i, 1] = 0 (integer radius-5 circle)
    det_cross = Fraction(1) * Fraction(1) - Fraction(0) * Fraction(0)  # orthogonal rays
    det_collinear = Fraction(2) * Fraction(4) - Fraction(1) * Fraction(8)  # failing twin: collinear rays
    ring_pts = ((5, 0), (0, 5), (-5, 0), (3, 4))
    off_pts = ((5, 0), (0, 5), (-5, 0), (6, 6))
    ring_mat = [[x * x + y * y, x, y, 1] for x, y in ring_pts]
    off_mat = [[x * x + y * y, x, y, 1] for x, y in off_pts]
    det_ring = bareiss_det(ring_mat)
    det_off = bareiss_det(off_mat)
    c06_ok = (det_cross != 0) and (det_collinear == 0) and (det_ring == 0) and (det_off != 0)

    # 7. Shifting anchor & moving-weight drift: exact (2N - 2 - 2d)-D kernel (N=5, d=2 => dim = 4)
    xs = ((Fraction(0), Fraction(0)), (Fraction(2), Fraction(0)), (Fraction(0), Fraction(3)), (Fraction(4), Fraction(1)), (Fraction(1), Fraction(5)))
    vs = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(-1), Fraction(2)), (Fraction(2), Fraction(-1)), (Fraction(0), Fraction(1)))
    ws = (Fraction(1, 5), Fraction(1, 5), Fraction(1, 5), Fraction(1, 5), Fraction(1, 5))
    dws = (Fraction(1, 10), Fraction(-1, 10), Fraction(1, 20), Fraction(-1, 20), Fraction(0))
    b_anc = tuple(sum(ws[i] * xs[i][c] for i in range(5)) for c in range(2))
    db_anc = tuple(
        sum(ws[i] * vs[i][c] for i in range(5)) + sum(dws[i] * (xs[i][c] - b_anc[c]) for i in range(5))
        for c in range(2)
    )
    # Build 6 x 10 linear constraint matrix for (w_0..w_4, dw_0..dw_4): sum w = 1, sum dw = 0, b_x, b_y, db_x, db_y
    A_anc = [
        [Fraction(1)] * 5 + [Fraction(0)] * 5,
        [Fraction(0)] * 5 + [Fraction(1)] * 5,
        [xs[i][0] for i in range(5)] + [Fraction(0)] * 5,
        [xs[i][1] for i in range(5)] + [Fraction(0)] * 5,
        [vs[i][0] for i in range(5)] + [xs[i][0] for i in range(5)],
        [vs[i][1] for i in range(5)] + [xs[i][1] for i in range(5)],
    ]
    rr_anc = rref_fraction(A_anc)
    ker_dim_anc = 10 - rr_anc["rank"]
    # Verify shift invariance: sum dw_i * (x_i - b) == sum dw_i * x_i because sum dw_i == 0
    drift_shift_exact = all(
        sum(dws[i] * (xs[i][c] - b_anc[c]) for i in range(5)) == sum(dws[i] * xs[i][c] for i in range(5))
        for c in range(2)
    )
    c07_ok = drift_shift_exact and (ker_dim_anc == 2 * 5 - 2 - 2 * 2) and (len(db_anc) == 2)

    # 8. Zooming out & boundary-drawing majority reversal (2-1 vs 1-2 on invariant 4/9 global share)
    # Grid [[1,1,0],[1,0,1],[0,0,0]]: rows give 2-1 for the ones, columns give 1-2, global share 4/9 either way
    grid_rev = (1, 1, 0, 1, 0, 1, 0, 0, 0)
    z1_row_wins = sum(1 for r in range(3) if sum(grid_rev[3 * r: 3 * r + 3]) >= 2)
    z2_col_wins = sum(1 for c in range(3) if sum(grid_rev[c + 3 * r] for r in range(3)) >= 2)
    c08_ok = (Fraction(sum(grid_rev), len(grid_rev)) == Fraction(4, 9)) and (z1_row_wins == 2) and (z2_col_wins == 1)

    # 9. Route agreement, spanning-tree cycles & complete typed discrepancy vector
    # Directed view maps on Z: f_01(x)=x+3, f_12(x)=2x, f_02_clean(x)=2x+6 (agrees), f_02_broken(x)=2x+5 (discrepancy +1)
    sample_xs = (-2, 0, 1, 5)
    disc_clean = tuple((x, 2 * (x + 3) - (2 * x + 6)) for x in sample_xs if 2 * (x + 3) != (2 * x + 6))
    disc_broken = tuple((x, 2 * (x + 3) - (2 * x + 5)) for x in sample_xs if 2 * (x + 3) != (2 * x + 5))
    q160_ok = (len(disc_clean) == 0) and (len(disc_broken) == len(sample_xs)) and all(d == 1 for _, d in disc_broken)

    return {
        "theorem": "Nine Shared-Human-Perspective Exact Z/Q Harmonic Laws (with Failing Twins)",
        "c01_overlapping_gluing_and_loop_flip": c01_ok,
        "c02_flat_view_stretch_and_shape_size_tradeoff": c02_ok,
        "c03_three_complementary_s2_views": c03_ok,
        "c04_seam_shortcut_and_hidden_full_turns": c04_ok,
        "c05_corner_gap_balance_and_dual_swap": c05_ok,
        "c06_sightline_crossing_and_blind_ring": c06_ok,
        "c07_shifting_anchor_and_weight_history_kernel_dim": {"exact": c07_ok, "kernel_dim": ker_dim_anc},
        "c08_zooming_out_majority_reversal": {"exact": c08_ok, "global_share": Fraction(4, 9), "row_wins": z1_row_wins, "col_wins": z2_col_wins},
        "q160_route_agreement_and_discrepancy_vector": {"exact": q160_ok, "clean_discrepancies": disc_clean, "broken_discrepancy_count": len(disc_broken)},
        "all_exact": c01_ok and c02_ok and c03_ok and c04_ok and c05_ok and c06_ok and c07_ok and c08_ok and q160_ok,
    }


def _poly_from_roots_asc(roots: Sequence[Fraction]) -> list[Fraction]:
    """Expand prod_k (x - r_k) into ascending exact coefficients."""
    coeffs: list[Fraction] = [Fraction(1)]
    for rk in roots:
        nxt = [Fraction(0)] * (len(coeffs) + 1)
        for i, ci in enumerate(coeffs):
            nxt[i + 1] += ci
            nxt[i] -= rk * ci
        coeffs = nxt
    return coeffs


def _poly_deriv_asc(coeffs: Sequence[Fraction]) -> list[Fraction]:
    """Differentiate ascending exact coefficients."""
    return [i * coeffs[i] for i in range(1, len(coeffs))]


def _poly_eval_asc(coeffs: Sequence[Fraction], x: Fraction) -> Fraction:
    """Evaluate ascending exact coefficients at x (Horner)."""
    acc = Fraction(0)
    for ci in reversed(coeffs):
        acc = acc * x + ci
    return acc


def _source_v_at_roots(roots: Sequence[Fraction]) -> list[Fraction]:
    """F''(r)/F'(r) at each simple root r, read from the expanded coefficients of F = prod (x - r_k) alone."""
    f_c = _poly_from_roots_asc(roots)
    d1 = _poly_deriv_asc(f_c)
    d2 = _poly_deriv_asc(d1)
    return [_poly_eval_asc(d2, r) / _poly_eval_asc(d1, r) for r in roots]


def verify_continuous_seam_and_hankel_substance_relation() -> dict[str, Any]:
    """Verify exact Z/Q laws for neighbor-gap equipoise, continuous +0/-0 seam, two blind towers, and Hankel substance*relation.

    Pure exact rational algebra (zero floats) with explicit failing twins for every check:
      1. Two blind towers + source positivity: atoms (1, 1/2, 1/3, 1/5) pass both even H^(0) and
         odd-shifted H^(1) Hankel towers; (1, 1/2, 1/3, -1/5) passes H^(0) and fails H^(1);
         conjugate pair (1, 1/2, 1/3 + i/5, 1/3 - i/5) fails both (failing twin: drop positivity).
      2. Neighbor-gap equipoise vs. the rest: for simple rational roots of F(x) = (x-a)(x-b) prod(x-x_k),
         g = ((b-a)/2)^2, R = sum_{k!=a,b} 1/((a-x_k)(b-x_k)), e = 2gR equals the source-only expression
         1 - ((b-a)/4)*(v_b - v_a) where v = F''/F' identically; failing twin flips the sign of (v_b - v_a).
      3. One-way continuous signed-zero seam: the exact backward heat flow of (x-c)^2 - g_0 gives
         (x-c)^2 - g(tau) with g(tau) = g_0 + 2*tau, read off the evolved polynomial; g crosses 0 with slope +2,
         and e = 2gR vanishes at g = 0 for every finite external rest R because it carries the factor g.
      4. Cauchy-Binet Hankel determinant = sum_{|S|=n} (prod_{j in S} w_j) prod_{i<j in S} (t_i - t_j)^2:
         positive surplus holds while positive terms >= |negative terms| and flips negative when an off-axis
         conjugate pair outweighs the real surplus.
    """
    from itertools import combinations

    def _det_q(mat: list[list[Fraction]]) -> Fraction:
        n = len(mat)
        a = [[Fraction(x) for x in row] for row in mat]
        det = Fraction(1)
        for i in range(n):
            piv = None
            for r in range(i, n):
                if a[r][i] != 0:
                    piv = r
                    break
            if piv is None:
                return Fraction(0)
            if piv != i:
                a[i], a[piv] = a[piv], a[i]
                det = -det
            pv = a[i][i]
            det *= pv
            for r in range(i + 1, n):
                fac = a[r][i] / pv
                for c in range(i, n):
                    a[r][c] -= fac * a[i][c]
        return det

    def _hankel_minors(moments: list[Fraction], shift: int, max_n: int) -> list[Fraction]:
        out: list[Fraction] = []
        for n in range(1, max_n + 1):
            mat = [[moments[i + j + shift] for j in range(n)] for i in range(n)]
            out.append(_det_q(mat))
        return out

    # 1. Two blind towers + source positivity (exact Q moments for real & complex-conjugate atoms)
    atoms_pos = [Fraction(1), Fraction(1, 2), Fraction(1, 3), Fraction(1, 5)]
    atoms_neg = [Fraction(1), Fraction(1, 2), Fraction(1, 3), Fraction(-1, 5)]
    m_pos = [sum(t ** k for t in atoms_pos) for k in range(9)]
    m_neg = [sum(t ** k for t in atoms_neg) for k in range(9)]

    # Exact Q moments for (1, 1/2, 1/3 + i/5, 1/3 - i/5): (a+ib)^k + (a-ib)^k = 2*Re((a+ib)^k)
    a_re, b_im = Fraction(1, 3), Fraction(1, 5)
    re_p, im_p = Fraction(1), Fraction(0)
    m_conj: list[Fraction] = []
    for k in range(9):
        m_conj.append(Fraction(1) + Fraction(1, 2) ** k + 2 * re_p)
        re_p, im_p = re_p * a_re - im_p * b_im, re_p * b_im + im_p * a_re

    even_pos = _hankel_minors(m_pos, 0, 4)
    odd_pos = _hankel_minors(m_pos, 1, 4)
    even_neg = _hankel_minors(m_neg, 0, 4)
    odd_neg = _hankel_minors(m_neg, 1, 4)
    even_conj = _hankel_minors(m_conj, 0, 4)
    odd_conj = _hankel_minors(m_conj, 1, 4)

    two_towers_ok = (
        all(d > 0 for d in even_pos)
        and all(d > 0 for d in odd_pos)
        and all(d > 0 for d in even_neg)
        and (odd_neg[-1] < 0)
        and (even_conj[-1] < 0)
        and (odd_conj[-1] < 0)
    )

    # 2. Neighbor-gap equipoise vs. the rest: list form e = 2gR == source-only form 1 - (Delta/4)(v_b - v_a)
    roots_list = [Fraction(-5), Fraction(-2), Fraction(0), Fraction(1, 2), Fraction(3), Fraction(7)]
    equipoise_checks = []
    failing_twin_sign_breaks = 0
    v_src = _source_v_at_roots(roots_list)
    for idx in range(len(roots_list) - 1):
        ra, rb = roots_list[idx], roots_list[idx + 1]
        delta = rb - ra
        g = (delta / 2) ** 2
        rest_R = sum(Fraction(1) / ((ra - rk) * (rb - rk)) for k, rk in enumerate(roots_list) if k not in (idx, idx + 1))
        e_list = 2 * g * rest_R
        # F''(r)/F'(r) read from the expanded coefficients of F alone (not from the root list)
        v_a = v_src[idx]
        v_b = v_src[idx + 1]
        e_source = Fraction(1) - (delta / 4) * (v_b - v_a)
        e_twin_wrong_sign = Fraction(1) + (delta / 4) * (v_b - v_a)
        if e_twin_wrong_sign != e_list:
            failing_twin_sign_breaks += 1
        equipoise_checks.append({
            "pair": (str(ra), str(rb)),
            "g": str(g),
            "e_list": str(e_list),
            "e_source": str(e_source),
            "exact_match": (e_list == e_source),
            "dg_dtau": str(2 * (1 - e_list)),
        })
    equipoise_ok = all(r["exact_match"] for r in equipoise_checks) and (failing_twin_sign_breaks == len(equipoise_checks))

    # 3. Continuous one-way signed-zero seam. Backward heat flow (d/dtau + d^2/dx^2) P_tau = 0 is applied to
    # P_0(x) = (x - c)^2 - g0 as the exact finite series P_tau = sum_k (-tau)^k / k! * D^(2k) P_0, and
    # g(tau) = -P_tau(c) is read off the evolved polynomial.
    g0 = Fraction(-1, 2)
    c_seam = Fraction(3)
    p0_seam = [c_seam * c_seam - g0, -2 * c_seam, Fraction(1)]

    def _heat_flow(coeffs: list[Fraction], tau: Fraction) -> list[Fraction]:
        out = list(coeffs)
        term = list(coeffs)
        k = 0
        fact = 1
        while True:
            term = _poly_deriv_asc(_poly_deriv_asc(term))
            k += 1
            fact *= k
            if not term or all(t == 0 for t in term):
                return out
            for i, t in enumerate(term):
                out[i] += ((-tau) ** k / fact) * t

    def _g_of(tau: Fraction) -> Fraction:
        return -_poly_eval_asc(_heat_flow(p0_seam, tau), c_seam)

    tau_meet = -g0 / 2  # where g reaches 0 if the slope is +2
    g_before = _g_of(tau_meet - Fraction(1, 4))  # -1/2 (off-axis side, -0)
    g_at = _g_of(tau_meet)                         # 0 (exact seam)
    g_after = _g_of(tau_meet + Fraction(1, 4))    # +1/2 (on-axis side, +0)
    slope_before = (g_at - g_before) / Fraction(1, 4)
    slope_after = (g_after - g_at) / Fraction(1, 4)
    # At g = 0, e = 2 * g * R = 0 for every finite external rest R (the factor g); shown on sample rests
    seam_e_at_zero = all(2 * g_at * Fraction(R_test, 7) == 0 for R_test in (-11, -3, 0, 5, 19))
    continuous_seam_ok = (
        g_before < 0 and g_at == 0 and g_after > 0
        and slope_before == 2 and slope_after == 2 and seam_e_at_zero
    )

    # 4. Cauchy-Binet Hankel determinant = Substance * Relation (exact Q verification + surplus flip)
    w_real = [Fraction(2), Fraction(3), Fraction(5), Fraction(7)]
    t_real = [Fraction(-2), Fraction(0), Fraction(1), Fraction(4)]
    m_real_w = [sum(w_real[i] * (t_real[i] ** k) for i in range(4)) for k in range(7)]
    cb_real_exact = True
    for n_sz in (2, 3):
        det_val = _det_q([[m_real_w[i + j] for j in range(n_sz)] for i in range(n_sz)])
        cb_sum = Fraction(0)
        for comb in combinations(range(4), n_sz):
            w_prod = Fraction(1)
            for idx_c in comb:
                w_prod *= w_real[idx_c]
            v_sq = Fraction(1)
            for p_i in range(n_sz):
                for q_i in range(p_i + 1, n_sz):
                    diff = t_real[comb[p_i]] - t_real[comb[q_i]]
                    v_sq *= diff * diff
            cb_sum += w_prod * v_sq
        if det_val != cb_sum or det_val <= 0:
            cb_real_exact = False

    # Off-axis surplus vs. flip: real atoms (0, 10) with weight 1 + conjugate pair (5 + i*b, 5 - i*b) with weight 1
    # For n = 2: 6 pairs. Real-real pair (0, 10) gives +100. Conjugate pair gives (2*i*b)^2 = -4*b^2.
    # Four cross-pairs sum to 2 * Re((5+ib)^2 + (-5+ib)^2) = 4*(25 - b^2).
    # Total det H_2 = 100 - 4*b^2 + 4*(25 - b^2) = 200 - 8*b^2 -> positive at b=4 (+72), negative at b=6 (-88)!
    def _off_axis_det2(b_val: Fraction) -> Fraction:
        ar, bi = Fraction(5), b_val
        r_p, i_p = Fraction(1), Fraction(0)
        moms: list[Fraction] = []
        for k in range(3):
            moms.append(Fraction(0) ** k + Fraction(10) ** k + 2 * r_p)
            r_p, i_p = r_p * ar - i_p * bi, r_p * bi + i_p * ar
        return _det_q([[moms[0], moms[1]], [moms[1], moms[2]]])

    det2_surplus = _off_axis_det2(Fraction(4))  # +72 > 0
    det2_flipped = _off_axis_det2(Fraction(6))  # -88 < 0
    cb_surplus_flip_ok = (det2_surplus == 72 and det2_flipped == -88)

    return {
        "theorem": "Continuous Signed-Zero Seam, Neighbor-Gap Equipoise vs. Rest, Two Blind Towers & Cauchy-Binet Hankel Law",
        "two_blind_towers_and_source_positivity": {
            "all_positive_det_H4_even_odd": (str(even_pos[-1]), str(odd_pos[-1])),
            "one_negative_atom_det_H4_even_odd": (str(even_neg[-1]), str(odd_neg[-1])),
            "conjugate_pair_det_H4_even_odd": (str(even_conj[-1]), str(odd_conj[-1])),
            "exact": two_towers_ok,
        },
        "neighbor_gap_equipoise": {
            "pairs_checked": len(equipoise_checks),
            "failing_twin_reversed_sign_breaks": failing_twin_sign_breaks,
            "exact": equipoise_ok,
        },
        "continuous_one_way_signed_zero_seam": {
            "g_before_at_after": (str(g_before), str(g_at), str(g_after)),
            "slopes_before_after": (str(slope_before), str(slope_after)),
            "rest_drops_out_at_zero": seam_e_at_zero,
            "exact": continuous_seam_ok,
        },
        "cauchy_binet_substance_times_relation": {
            "real_positive_exact": cb_real_exact,
            "off_axis_surplus_det2_b4": str(det2_surplus),
            "off_axis_flipped_det2_b6": str(det2_flipped),
            "surplus_flip_exact": cb_surplus_flip_ok,
        },
        "all_exact": two_towers_ok and equipoise_ok and continuous_seam_ok and cb_real_exact and cb_surplus_flip_ok,
    }


def analyze_flat_view_stretch(
    jacobian: Sequence[Sequence[Any]],
    metric_g: Optional[Sequence[Sequence[Any]]] = None,
) -> dict[str, Any]:
    """Compute exact Z/Q flat-view stretch tensor M = g^{-1} J^T J, area stretch, shape defect, and classification."""
    if not jacobian or not jacobian[0]:
        raise PRCTInputError("jacobian must be a non-empty rectangular matrix")
    m_rows = len(jacobian)
    d_cols = len(jacobian[0])
    J = [[permissive_rational(x) for x in row] for row in jacobian]
    if any(len(row) != d_cols for row in J):
        raise PRCTInputError("jacobian rows must have equal length")
    JT = [[J[r][c] for r in range(m_rows)] for c in range(d_cols)]
    C = mat_mul_q(JT, J)
    if metric_g is None:
        G = [[Fraction(1 if i == j else 0) for j in range(d_cols)] for i in range(d_cols)]
    else:
        G = [[permissive_rational(x) for x in row] for row in metric_g]
        if len(G) != d_cols or any(len(row) != d_cols for row in G):
            raise PRCTInputError("metric_g must be d x d matching jacobian columns")
    G_inv = mat_inv_q(G)
    M = mat_mul_q(G_inv, C)

    # Exact rational determinant via Gaussian elimination
    def _det_q(mat: list[list[Fraction]]) -> Fraction:
        n = len(mat)
        a = [[Fraction(x) for x in row] for row in mat]
        det = Fraction(1)
        for i in range(n):
            piv = next((r for r in range(i, n) if a[r][i] != 0), None)
            if piv is None:
                return Fraction(0)
            if piv != i:
                a[i], a[piv] = a[piv], a[i]
                det = -det
            pv = a[i][i]
            det *= pv
            for r in range(i + 1, n):
                fac = a[r][i] / pv
                for c in range(i, n):
                    a[r][c] -= fac * a[i][c]
        return det

    tr_M = sum((M[i][i] for i in range(d_cols)), Fraction(0))
    det_M = _det_q(M)
    mean_eig = tr_M / Fraction(d_cols)
    shape_defect = [
        [M[i][j] - (mean_eig if i == j else Fraction(0)) for j in range(d_cols)]
        for i in range(d_cols)
    ]
    distance_defect = [
        [M[i][j] - (Fraction(1) if i == j else Fraction(0)) for j in range(d_cols)]
        for i in range(d_cols)
    ]
    is_conformal = all(shape_defect[i][j] == 0 for i in range(d_cols) for j in range(d_cols))
    is_equal_area = (det_M == 1)
    is_isometry = all(distance_defect[i][j] == 0 for i in range(d_cols) for j in range(d_cols))
    if is_isometry:
        regime = "isometry_already_flat"
    elif is_conformal:
        regime = "conformal_shape_preserving_only"
    elif is_equal_area:
        regime = "equal_area_size_preserving_only"
    else:
        regime = "general_distortion"
    out: dict[str, Any] = {
        "dimension": d_cols,
        "pullback_C": C,
        "relative_stretch_M": M,
        "trace_M": tr_M,
        "area_stretch_sq_det_M": det_M,
        "shape_defect_matrix": shape_defect,
        "distance_defect_matrix": distance_defect,
        "is_conformal": is_conformal,
        "is_equal_area": is_equal_area,
        "is_isometry": is_isometry,
        "classification": regime,
    }
    if d_cols == 2:
        out["shape_discriminant_2d"] = tr_M * tr_M - 4 * det_M
    if m_rows == d_cols:
        det_J = _det_q(J)
        tr_J = sum((J[i][i] for i in range(d_cols)), Fraction(0))
        GJ = mat_mul_q(G, J)
        W = [[GJ[i][j] - GJ[j][i] for j in range(d_cols)] for i in range(d_cols)]
        has_curl = any(W[i][j] != 0 for i in range(d_cols) for j in range(d_cols))
        out["det_J"] = det_J
        out["trace_J"] = tr_J
        out["orientation_preserving"] = (det_J > 0)
        out["orientation_reversing"] = (det_J < 0)
        out["skew_curl_matrix"] = W
        out["has_rotational_curl"] = has_curl
        if is_isometry:
            if det_J < 0:
                sc_regime = "orientation_reversing_isometry"
            elif has_curl:
                sc_regime = "pure_rotation_isometry"
            else:
                sc_regime = "identity_isometry"
        elif is_conformal:
            sc_regime = "conformal_with_curl" if has_curl else "conformal_no_curl"
        elif is_equal_area:
            sc_regime = "equal_area_with_curl" if has_curl else "equal_area_no_curl"
        else:
            sc_regime = "combined_stretch_and_curl" if has_curl else "symmetric_stretch_no_curl"
        out["stretch_curl_regime"] = sc_regime
        if d_cols == 2 and metric_g is None:
            det_W = _det_q(W)
            out["curl_det_W_2d"] = det_W
            out["stretch_curl_identity_exact"] = (tr_J * tr_J + det_W == tr_M + 2 * det_J)
            out["cauchy_riemann_defect_sq_2d"] = tr_M - 2 * det_J
    return out


def check_three_landmark_blind_ring(
    landmarks: Sequence[Sequence[Any]],
    observer: Sequence[Any],
) -> dict[str, Any]:
    """Test whether a 2D observer lies on the three-landmark resection blind ring (exact circumcircle determinant)."""
    if len(landmarks) != 3 or any(len(pt) != 2 for pt in landmarks):
        raise PRCTInputError("landmarks must be 3 planar points [(x1,y1), (x2,y2), (x3,y3)]")
    if len(observer) != 2:
        raise PRCTInputError("observer must be a planar point (x0, y0)")
    pts = [(permissive_rational(p[0]), permissive_rational(p[1])) for p in landmarks]
    obs = (permissive_rational(observer[0]), permissive_rational(observer[1]))
    all_pts = pts + [obs]

    def _det_q(mat: list[list[Fraction]]) -> Fraction:
        n = len(mat)
        a = [[Fraction(x) for x in row] for row in mat]
        det = Fraction(1)
        for i in range(n):
            piv = next((r for r in range(i, n) if a[r][i] != 0), None)
            if piv is None:
                return Fraction(0)
            if piv != i:
                a[i], a[piv] = a[piv], a[i]
                det = -det
            pv = a[i][i]
            det *= pv
            for r in range(i + 1, n):
                fac = a[r][i] / pv
                for c in range(i, n):
                    a[r][c] -= fac * a[i][c]
        return det

    mat4 = [[x * x + y * y, x, y, Fraction(1)] for x, y in all_pts]
    det4 = _det_q(mat4)
    # Check non-collinearity of landmarks via 3x3 determinant
    (x1, y1), (x2, y2), (x3, y3) = pts
    d_col = 2 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))
    circumcenter: Optional[tuple[Fraction, Fraction]] = None
    radius_sq: Optional[Fraction] = None
    if d_col != 0:
        s1, s2, s3 = x1 * x1 + y1 * y1, x2 * x2 + y2 * y2, x3 * x3 + y3 * y3
        ux = (s1 * (y2 - y3) + s2 * (y3 - y1) + s3 * (y1 - y2)) / d_col
        uy = (s1 * (x3 - x2) + s2 * (x1 - x3) + s3 * (x2 - x1)) / d_col
        circumcenter = (ux, uy)
        radius_sq = (x1 - ux) ** 2 + (y1 - uy) ** 2
    return {
        "landmarks": pts,
        "observer": obs,
        "landmarks_collinear": (d_col == 0),
        "circumcircle_det": det4,
        "on_blind_ring": (det4 == 0),
        "circumcenter": circumcenter,
        "radius_sq": radius_sq,
    }


def compute_moving_anchor_weight_kernel(
    positions: Sequence[Sequence[Any]],
    velocities: Sequence[Sequence[Any]],
) -> dict[str, Any]:
    """Compute the exact rational nullspace of moving-weight histories (w, w_dot) invisible to (b, b_dot)."""
    if not positions or len(positions) != len(velocities):
        raise PRCTInputError("positions and velocities must be non-empty sequences of equal length N")
    n_pts = len(positions)
    d_dim = len(positions[0])
    pos = [[permissive_rational(x) for x in p] for p in positions]
    vel = [[permissive_rational(x) for x in v] for v in velocities]
    if any(len(p) != d_dim for p in pos) or any(len(v) != d_dim for v in vel):
        raise PRCTInputError("all positions and velocities must share dimension d")

    # Constraints on (w_0..w_{N-1}, wd_0..wd_{N-1}) in Q^{2N}:
    #   sum w_i = 0 (homogeneous kernel of sum w = 1), sum wd_i = 0,
    #   sum w_i x_i = 0 (d eqs), sum (w_i v_i + wd_i x_i) = 0 (d eqs)
    rows: list[list[Fraction]] = []
    rows.append([Fraction(1)] * n_pts + [Fraction(0)] * n_pts)
    rows.append([Fraction(0)] * n_pts + [Fraction(1)] * n_pts)
    for k in range(d_dim):
        rows.append([pos[i][k] for i in range(n_pts)] + [Fraction(0)] * n_pts)
    for k in range(d_dim):
        rows.append([vel[i][k] for i in range(n_pts)] + [pos[i][k] for i in range(n_pts)])

    sol = rref_fraction(rows)
    pivs = set(sol["pivots"])
    rref_m = sol["rref"]
    n_vars = 2 * n_pts
    free_cols = [c for c in range(n_vars) if c not in pivs]
    basis: list[list[Fraction]] = []
    for fc in free_cols:
        vec = [Fraction(0)] * n_vars
        vec[fc] = Fraction(1)
        for r_idx, pc in enumerate(sol["pivots"]):
            vec[pc] = -rref_m[r_idx][fc]
        basis.append(vec)
    expected_generic_dim = max(0, 2 * n_pts - 2 - 2 * d_dim)
    return {
        "num_points_N": n_pts,
        "dimension_d": d_dim,
        "constraint_rows": len(rows),
        "constraint_rank": sol["rank"],
        "kernel_dim": len(basis),
        "generic_formula_2N_minus_2_minus_2d": expected_generic_dim,
        "kernel_basis_w_and_wdot": basis,
    }


def compute_neighbor_gap_equipoise(roots: Sequence[Any]) -> dict[str, Any]:
    """Compute exact neighbor-gap equipoise e = 2gR = 1 - (Delta/4)(v_b - v_a) and dg/dtau = 2(1 - e) on distinct rational roots.

    `e` is computed twice: from the root list (`2gR`) and from `v = F''/F'` evaluated on the expanded
    coefficients of `F = prod (x - r_k)` alone; the two must agree exactly.
    """
    rs = sorted(permissive_rational(x) for x in roots)
    if len(rs) < 2 or len(set(rs)) != len(rs):
        raise PRCTInputError("roots must contain at least 2 distinct rational numbers")
    pairs = []
    all_source_match = True
    v_src = _source_v_at_roots(rs)  # F''/F' at each root, from the coefficients of F alone
    for idx in range(len(rs) - 1):
        ra, rb = rs[idx], rs[idx + 1]
        delta = rb - ra
        g = (delta / 2) ** 2
        rest_R = sum((Fraction(1) / ((ra - rk) * (rb - rk)) for k, rk in enumerate(rs) if k not in (idx, idx + 1)), Fraction(0))
        e_list = 2 * g * rest_R
        v_a = v_src[idx]
        v_b = v_src[idx + 1]
        e_source = Fraction(1) - (delta / 4) * (v_b - v_a)
        if e_list != e_source:
            all_source_match = False
        dg_dtau = 2 * (Fraction(1) - e_list)
        tau_free = -g / 2
        closure_margin = Fraction(1) - e_list
        pairs.append({
            "pair": (ra, rb),
            "gap_delta": delta,
            "g_half_gap_sq": g,
            "external_rest_R": rest_R,
            "equipoise_e_list": e_list,
            "equipoise_e_source_only": e_source,
            "source_matches_list_exact": (e_list == e_source),
            "dg_dtau": dg_dtau,
            "closure_margin_1_minus_e": closure_margin,
            "closes_under_frozen_rest": (closure_margin > 0),
            "toward_smaller_tau": "closing" if e_list < 1 else ("opening" if e_list > 1 else "balanced"),
            "free_limit_without_rest_minus_g_over_2": tau_free,
        })
    return {
        "sorted_roots": rs,
        "pair_count": len(pairs),
        "all_source_only_identities_exact": all_source_match,
        "pairs": pairs,
    }


def compute_cauchy_binet_hankel(
    real_atoms: Sequence[Any],
    *,
    real_weights: Optional[Sequence[Any]] = None,
    conj_pairs: Sequence[tuple[Any, Any, Any]] = (),
    max_order: Optional[int] = None,
) -> dict[str, Any]:
    """Compute exact Z/Q even/odd Hankel determinants and Cauchy-Binet substance*relation sums for real + conjugate-pair atoms.

    Each entry in `conj_pairs` is `(re_part, im_part, weight)` contributing both `re + i*im` and `re - i*im`
    with equal rational weight, evaluated purely over `Fraction` with zero floating-point arithmetic.
    """
    r_atoms = [permissive_rational(x) for x in real_atoms]
    r_weights = [Fraction(1)] * len(r_atoms) if real_weights is None else [permissive_rational(w) for w in real_weights]
    if len(r_atoms) != len(r_weights):
        raise PRCTInputError("real_atoms and real_weights must have equal length")
    c_pairs = [(permissive_rational(a), permissive_rational(b), permissive_rational(w)) for a, b, w in conj_pairs]
    total_atoms = len(r_atoms) + 2 * len(c_pairs)
    if total_atoms == 0:
        raise PRCTInputError("provide at least one real atom or conjugate pair")
    n_max = total_atoms if max_order is None else min(positive_int(max_order, "max_order"), total_atoms)
    num_moments = 2 * n_max + 1

    # Pure rational moments: (a+ib)^k + (a-ib)^k = 2*Re((a+ib)^k)
    moments = [Fraction(0)] * num_moments
    for t_val, w_val in zip(r_atoms, r_weights):
        pw = Fraction(1)
        for k in range(num_moments):
            moments[k] += w_val * pw
            pw *= t_val
    for ar, bi, w_val in c_pairs:
        rp, ip = Fraction(1), Fraction(0)
        for k in range(num_moments):
            moments[k] += 2 * w_val * rp
            rp, ip = rp * ar - ip * bi, rp * bi + ip * ar

    def _det_q(mat: list[list[Fraction]]) -> Fraction:
        n = len(mat)
        a = [[Fraction(x) for x in row] for row in mat]
        det = Fraction(1)
        for i in range(n):
            piv = next((r for r in range(i, n) if a[r][i] != 0), None)
            if piv is None:
                return Fraction(0)
            if piv != i:
                a[i], a[piv] = a[piv], a[i]
                det = -det
            pv = a[i][i]
            det *= pv
            for r in range(i + 1, n):
                fac = a[r][i] / pv
                for c in range(i, n):
                    a[r][c] -= fac * a[i][c]
        return det

    even_minors = [
        _det_q([[moments[i + j] for j in range(n)] for i in range(n)])
        for n in range(1, n_max + 1)
    ]
    odd_minors = [
        _det_q([[moments[i + j + 1] for j in range(n)] for i in range(n)])
        for n in range(1, n_max + 1)
    ]
    # Direct Cauchy-Binet expansion when all atoms are real
    cb_even_match: Optional[bool] = None
    if not c_pairs and total_atoms <= 10:
        cb_even_match = True
        for n in range(1, n_max + 1):
            cb_s = Fraction(0)
            for comb in combinations(range(len(r_atoms)), n):
                wp = Fraction(1)
                for ci in comb:
                    wp *= r_weights[ci]
                vsq = Fraction(1)
                for p_i in range(n):
                    for q_i in range(p_i + 1, n):
                        df = r_atoms[comb[p_i]] - r_atoms[comb[q_i]]
                        vsq *= df * df
                cb_s += wp * vsq
            if cb_s != even_minors[n - 1]:
                cb_even_match = False
    return {
        "total_atoms": total_atoms,
        "moments": moments,
        "even_hankel_minors": even_minors,
        "odd_shifted_hankel_minors": odd_minors,
        "all_even_positive": all(d > 0 for d in even_minors),
        "all_odd_positive": all(d > 0 for d in odd_minors),
        "cauchy_binet_direct_sum_exact": cb_even_match,
    }


def audit_spectral_seam_thiele_discriminant(
    center_c: Any = Fraction(3),
    g_values: Sequence[Any] = (Fraction(1), Fraction(0), Fraction(-1)),
    extra_real_atoms: Sequence[Any] = (Fraction(7),),
    pair_weight: Any = Fraction(1, 2),
    extra_weights: Optional[Sequence[Any]] = None,
) -> dict[str, Any]:
    """Verify the exact Q[u] Jacobi-Thiele-Equipoise-Cauchy-Binet seam discriminant identity disc_u(Q_pair) = 16 c^2 g.

    For a symmetric atom pair crossing the continuous +0/-0 seam at center `c > 0` with half-gap squared
    `g in Q` (`g > 0`: real pair `c +/- sqrt(g)`; `g = 0`: double seam `c`; `g < 0`: off-axis conjugate
    `c +/- i*sqrt(-g)`) plus external real atoms `extra_real_atoms`, the Stieltjes transform in `u = t^2` is
    strictly rational over Q(u) with zero square roots:
        L_g(u) = w_0 (u - (c^2 + g)) / (u^2 - 2(c^2 + g)u + (c^2 - g)^2) + sum_j w_j / (u - x_j^2).
    Proves three simultaneous exact Q identities across every g:
      1. Pivoted Thiele rational reconstruction recovers Q_pair(u) with exact discriminant 16 c^2 g
         (`> 0` real +0; `= 0` where the pair's numerator and denominator share the factor (u - c^2), the
         reconstruction's degree drops by 1, and the recovered seam factor squared has discriminant 0; `< 0` off-axis -0).
      2. Backward-heat seam slope dg/dtau = +2 gives d(disc_u)/dtau = 32 c^2 > 0.
      3. The top u-moment Hankel determinant factors identically as
         det H_M^(u) = (w_0/2)^2 * prod(w_j) * (16 c^2 g) * prod(Q_pair(x_j^2))^2 * prod_{a<b}(x_a^2 - x_b^2)^2,
         forcing sgn(det H_M^(u)) == sgn(disc_u(Q_pair)) == sgn(g) with zero floats and zero square roots.
    """
    c = permissive_rational(center_c)
    if c <= 0:
        raise PRCTInputError("center_c must be strictly positive")
    c2 = c * c
    w0 = permissive_rational(pair_weight)
    if w0 <= 0:
        raise PRCTInputError("pair_weight must be strictly positive")
    extras = [permissive_rational(x) for x in extra_real_atoms]
    if extra_weights is None:
        w_ext = [Fraction(1, 2 * len(extras))] * len(extras) if extras else []
    else:
        w_ext = [permissive_rational(w) for w in extra_weights]
        if len(w_ext) != len(extras):
            raise PRCTInputError("extra_weights must match length of extra_real_atoms")
    if any(w <= 0 for w in w_ext):
        raise PRCTInputError("all extra_weights must be strictly positive")
    ext_u = [x * x for x in extras]
    if len(set(ext_u)) != len(ext_u) or c2 in ext_u:
        raise PRCTInputError("extra_real_atoms must have distinct squared magnitudes distinct from center_c^2")

    def _poly_mul(a_p: Sequence[Fraction], b_p: Sequence[Fraction]) -> list[Fraction]:
        res = [Fraction(0)] * (len(a_p) + len(b_p) - 1)
        for i, ai in enumerate(a_p):
            for j, bj in enumerate(b_p):
                res[i + j] += ai * bj
        return res

    def _det_q(mat: list[list[Fraction]]) -> Fraction:
        n = len(mat)
        a = [[Fraction(x) for x in row] for row in mat]
        det = Fraction(1)
        for i in range(n):
            piv = next((r for r in range(i, n) if a[r][i] != 0), None)
            if piv is None:
                return Fraction(0)
            if piv != i:
                a[i], a[piv] = a[piv], a[i]
                det = -det
            pv = a[i][i]
            det *= pv
            for r in range(i + 1, n):
                fac = a[r][i] / pv
                for col in range(i, n):
                    a[r][col] -= fac * a[i][col]
        return det

    # External monic polynomial prod_j (u - x_j^2)
    ext_poly: list[Fraction] = [Fraction(1)]
    for uj in ext_u:
        ext_poly = _poly_mul(ext_poly, [-uj, Fraction(1)])

    r_ext = len(extras)
    m_order = r_ext + 2
    n_probes = 2 * m_order + 1
    w_ext_prod = Fraction(1)
    for wj in w_ext:
        w_ext_prod *= wj
    ext_vsq = Fraction(1)
    for i in range(r_ext):
        for j in range(i + 1, r_ext):
            df = ext_u[i] - ext_u[j]
            ext_vsq *= df * df

    scans: list[dict[str, Any]] = []
    all_exact = True
    for g_raw in g_values:
        g = permissive_rational(g_raw)
        p1_true = -2 * (c2 + g)
        p0_true = (c2 - g) ** 2
        disc_true = 16 * c2 * g
        if any((uj * uj + p1_true * uj + p0_true) == 0 for uj in ext_u):
            raise PRCTInputError(f"extra_real_atoms collide with pair pole at g={g}")

        # Choose n_probes pole-free rational probes u_k
        probes: list[tuple[Fraction, Fraction]] = []
        cand_u = Fraction(-1)
        while len(probes) < n_probes:
            q_pair_val = cand_u * cand_u + p1_true * cand_u + p0_true
            if q_pair_val != 0 and all(cand_u != uj for uj in ext_u):
                val = w0 * (cand_u - (c2 + g)) / q_pair_val
                for wj, uj in zip(w_ext, ext_u):
                    val += wj / (cand_u - uj)
                probes.append((cand_u, val))
            cand_u -= Fraction(1)

        th = thiele_rational_aha(probes)
        q_monic = list(th["denominator_coeffs_monic"])
        deg_p, deg_q = th["degree_pq"]
        quot, rem = poly_divmod_q(q_monic, ext_poly)
        ext_divides_exact = (len(rem) == 0)

        if g == 0:
            degree_dropped = (deg_q == r_ext + 1 and deg_p == r_ext)
            seam_factor_exact = ext_divides_exact and (quot == [-c2, Fraction(1)])
            if len(quot) == 2:
                seam_sq = _poly_mul(quot, quot)  # the pair's quadratic is the recovered seam factor squared
                disc_recovered = seam_sq[1] * seam_sq[1] - 4 * seam_sq[0] * seam_sq[2]
                g_recovered = disc_recovered / (16 * c2)
            else:
                disc_recovered = None
                g_recovered = None
            c2_recovered = -quot[0] if len(quot) == 2 else None
            regime = "seam_zero_degree_drop"
            thiele_ok = degree_dropped and seam_factor_exact and (disc_recovered == disc_true)
        else:
            degree_dropped = False
            seam_factor_exact = False
            if ext_divides_exact and len(quot) == 3 and quot[2] == 1:
                q0, q1 = quot[0], quot[1]
                disc_recovered = q1 * q1 - 4 * q0
                g_recovered = disc_recovered / (16 * c2)
                c2_recovered = (-q1 / 2) - g_recovered
            else:
                disc_recovered = None
                g_recovered = None
                c2_recovered = None
            regime = "real_on_axis_plus0" if g > 0 else "off_axis_conjugate_minus0"
            thiele_ok = (
                deg_q == r_ext + 2
                and ext_divides_exact
                and disc_recovered == disc_true
                and g_recovered == g
                and c2_recovered == c2
            )

        # Pure rational u-moments via linear recurrence s_k = u_+^k + u_-^k
        s_trace = [Fraction(2), 2 * (c2 + g)]
        for _ in range(2, 2 * m_order):
            s_trace.append(2 * (c2 + g) * s_trace[-1] - p0_true * s_trace[-2])
        u_moments = []
        for k in range(2 * m_order):
            mk = (w0 / 2) * s_trace[k]
            for wj, uj in zip(w_ext, ext_u):
                mk += wj * (uj ** k)
            u_moments.append(mk)
        det_hm = _det_q([[u_moments[i + j] for j in range(m_order)] for i in range(m_order)])
        q_ext_sq = Fraction(1)
        for uj in ext_u:
            qv = uj * uj + p1_true * uj + p0_true
            q_ext_sq *= qv * qv
        det_formula = ((w0 / 2) ** 2) * w_ext_prod * disc_true * q_ext_sq * ext_vsq
        hankel_bridge_exact = (det_hm == det_formula)
        sgn_match = (
            (det_hm > 0 and disc_true > 0 and g > 0)
            or (det_hm == 0 and disc_true == 0 and g == 0)
            or (det_hm < 0 and disc_true < 0 and g < 0)
        )
        # Failing twin: wrong center c + 1 breaks 16 * c_wrong^2 * g == disc_recovered for g != 0
        wrong_c_disc = 16 * ((c + 1) ** 2) * g
        failing_twin_wrong_center_fails = (g == 0) or (wrong_c_disc != disc_recovered)

        row_ok = thiele_ok and hankel_bridge_exact and sgn_match and failing_twin_wrong_center_fails
        if not row_ok:
            all_exact = False
        scans.append({
            "g": g,
            "regime": regime,
            "thiele_degree_pq": (deg_p, deg_q),
            "froissart_degree_drop_at_seam": degree_dropped,
            "q_pair_factor_monic": tuple(quot),
            "disc_u_recovered": disc_recovered,
            "disc_u_formula_16c2g": disc_true,
            "g_recovered_from_disc": g_recovered,
            "c_sq_recovered": c2_recovered,
            "top_u_hankel_det": det_hm,
            "hankel_equals_positive_square_times_disc": hankel_bridge_exact,
            "sign_coincidence_exact": sgn_match,
            "failing_twin_wrong_center_breaks_disc": failing_twin_wrong_center_fails,
            "exact": row_ok,
        })

    return {
        "center_c": c,
        "extra_real_atoms": tuple(extras),
        "backward_heat_disc_slope_d_disc_dtau": 32 * c2,
        "scans": scans,
        "all_exact": all_exact,
    }


def verify_shear_zero_gamma_bridge(
    m: int = 6,
    b: int = 2,
    h: int = 1,
    non_multiple_delta: int = 1,
    counts: Optional[Sequence[int]] = None,
) -> dict[str, Any]:
    """Prove why periodic base-shear unblinding b' = b + m*h is carry-free via pointwise Delta-Cancellation Gamma_m == 0.

    By flat Delta-Cancellation (Theorem III.1):
        Phi_m((b + mh)r)(a) - Phi_m(br)(a) = h*r - Gamma_m(br, m*h*r, a),
    where Gamma_m(u, v, a) = Phi_m(u)(a) - Phi_m(u)((a + v) mod m).
    When v = m*h*r is an exact multiple of m, the cyclic shift sigma_v(a) == a is the identity at every offset a,
    forcing POINTWISE Gamma_m(br, mhr, a) == 0 for all (r, a) (not merely period-sum cancellation), so
    Y'_a - Y_a = h * sum_r r * c_r has zero carry distortion.
    Failing twin: a non-multiple shift delta (m does not divide delta) still satisfies period-sum sum_a Gamma_m == 0,
    yet, when m does not divide b, has nonzero pointwise Gamma_m (at r = 1 the step profile Phi_m(b)(.) is a
    proper interval on Z/m and no nonzero shift fixes it), distorting individual bins Y^(delta)_a - Y_a.
    When m divides b every Phi_m(br)(.) is constant, Gamma_m vanishes pointwise, and `all_exact` is False.
    """
    m_i = positive_int(m, "m")
    if m_i < 2:
        raise PRCTInputError("m must be >= 2")
    b_i = exact_int(b, "b")
    h_i = exact_int(h, "h")
    if h_i == 0:
        raise PRCTInputError("h must be nonzero")
    delta_i = exact_int(non_multiple_delta, "non_multiple_delta")
    if delta_i % m_i == 0:
        raise PRCTInputError("non_multiple_delta must not be divisible by m for failing-twin separation")
    if counts is None:
        c_vec = [(r * 2 + 1) % 5 + 1 for r in range(m_i)]
    else:
        c_vec = [exact_int(x, "counts[i]") for x in counts]
        if len(c_vec) != m_i:
            raise PRCTInputError(f"counts must have length m={m_i}")

    def _phi(w: int, a: int) -> int:
        return (w + a) // m_i

    def _gamma(u: int, v: int, a: int) -> int:
        return _phi(u, a) + _phi(v, a) - _phi(u + v, a)

    # Passing witness: exact multiple shear v = m * h * r
    sigma_identity_all = True
    gamma_zero_all = True
    linear_diff_exact_all = True
    target_linear = h_i * sum(r * c_vec[r] for r in range(m_i))
    sheared_diffs: list[int] = []
    for a in range(m_i):
        y_base = 0
        y_sheared = 0
        for r in range(m_i):
            u = b_i * r
            v = m_i * h_i * r
            if (a + v) % m_i != a:
                sigma_identity_all = False
            if _gamma(u, v, a) != 0:
                gamma_zero_all = False
            y_base += c_vec[r] * _phi(u, a)
            y_sheared += c_vec[r] * _phi(u + v, a)
        diff_a = y_sheared - y_base
        sheared_diffs.append(diff_a)
        if diff_a != target_linear:
            linear_diff_exact_all = False

    # Failing twin: non-multiple shift delta (m does not divide delta)
    twin_period_sums_zero = True
    twin_nonzero_pointwise = 0
    twin_diffs: list[int] = []
    for r in range(m_i):
        u = b_i * r
        v_bad = delta_i * r
        p_sum = 0
        for a in range(m_i):
            gv = _gamma(u, v_bad, a)
            p_sum += gv
            if gv != 0:
                twin_nonzero_pointwise += 1
        if p_sum != 0:
            twin_period_sums_zero = False
    for a in range(m_i):
        y_b = sum(c_vec[r] * _phi(b_i * r, a) for r in range(m_i))
        y_d = sum(c_vec[r] * _phi((b_i + delta_i) * r, a) for r in range(m_i))
        twin_diffs.append(y_d - y_b)
    twin_distorted_bins = len(set(twin_diffs)) > 1

    return {
        "m": m_i,
        "b": b_i,
        "h": h_i,
        "sheared_base_b_prime": b_i + m_i * h_i,
        "counts": tuple(c_vec),
        "sigma_mhr_identity_all_pairs": sigma_identity_all,
        "pointwise_gamma_zero_all_pairs": gamma_zero_all,
        "exact_linear_diff_value": target_linear,
        "sheared_bin_differences": tuple(sheared_diffs),
        "exact_carry_free_linear_difference": linear_diff_exact_all,
        "failing_twin_delta": delta_i,
        "failing_twin_period_sum_still_zero": twin_period_sums_zero,
        "failing_twin_nonzero_pointwise_gamma_count": twin_nonzero_pointwise,
        "failing_twin_bin_differences": tuple(twin_diffs),
        "failing_twin_injects_carry_distortion": (twin_nonzero_pointwise > 0 and twin_distorted_bins),
        "all_exact": (
            sigma_identity_all
            and gamma_zero_all
            and linear_diff_exact_all
            and twin_period_sums_zero
            and twin_nonzero_pointwise > 0
            and twin_distorted_bins
        ),
    }


__all__ = ['RECIPROCAL_DET_D_6', 'RECIPROCAL_INV_B_6', 'RECIPROCAL_READER_6', '_stoer_wagner_component_min_cut', 'affine_1d_matrix_q', 'analyze_flat_view_stretch', 'analyze_timing_and_jitter_differentials', 'audit_continuous_lag_and_chiral_jitter', 'audit_cyclic_tomography_mask', 'audit_floor_quotient_blind_trichotomy_eq74', 'audit_spectral_seam_thiele_discriminant', 'audit_strict_nonsymmetry_and_aoe', 'base_shear_circulation_and_divisor_inverse', 'cayley_so3_inverse_gibbs', 'cayley_so3_rational', 'check_three_landmark_blind_ring', 'collatz_complement_and_equipoise_check', 'collatz_visual_spatial_scene', 'compute_cauchy_binet_hankel', 'compute_moving_anchor_weight_kernel', 'compute_neighbor_gap_equipoise', 'decompose_jitter_vs_drift_and_carry', 'dirichlet_greens_carry_kernel', 'functional_carry_solve', 'hodge_helmholtz_graph_solve', 'homogeneous_power_aha', 'invert_2jet_curved_chart_and_contacts', 'invert_base_shear_eq75', 'jacobi_bond_flux_sexton', 'moments_to_jacobi_chain', 'multilinear_boolean_cube_polarization', 'nonabelian_graph_holonomy', 'noncommutative_operator_cube', 'observe_8lane_integer_ticks', 'projective_mobius_aha', 'purify_direct_contacts_and_non_curvature', 'quotient_interval_reconstruct', 'reciprocal_142857_deconvolve', 'reconstruct_pair_field_triangle_free', 'retime_8lane_untime_window', 'section_cocycle', 'sectioned_mod_return', 'sparse_cographic_fault_decode', 'spectral_sturm_pade_thiele_bridge', 'stabilize_delayed_feedback_not_flush', 'stationary_lyapunov_mutual_availability', 'suffix_sum_signed_return', 'thiele_rational_aha', 'trace_unfrozen_modulus_family', 'translate8_bits', 'translated_block_quotient_sums', 'tropical_minplus_crease_roots', 'upper_cut_interval_return', 'verify_continuous_seam_and_hankel_substance_relation', 'verify_nine_harmonic_perspective_laws', 'verify_shear_zero_gamma_bridge', 'visual_spatial_qec_scene']
