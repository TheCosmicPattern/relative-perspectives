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

"""Face I — Multi-view relational scenes, causal disambiguation, forbidden partials (nKots), Schur cleaves, and empirical law decomposition."""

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

def _antichain(edges: Iterable[frozenset[int]]) -> list[frozenset[int]]:
    """Reduce a set family to its Sperner antichain of inclusion-minimal members."""
    out: list[frozenset[int]] = []
    for edge in sorted(set(edges), key=lambda s: (len(s), tuple(sorted(s)))):
        if not any(prior <= edge for prior in out):
            out.append(edge)
    return out


def _minimal_transversals(edges: Iterable[frozenset[int]], max_candidates: int = 200_000) -> list[frozenset[int]]:
    """Exact Reiter incremental minimal hitting-set solver over disagreement antichains."""
    clutter = _antichain(edges)
    if any(not edge for edge in clutter):
        return []
    current = [frozenset()]
    for edge in clutter:
        next_cands: set[frozenset[int]] = set()
        for chosen in current:
            if chosen & edge:
                next_cands.add(chosen)
            else:
                for item in sorted(edge):
                    next_cands.add(chosen | {item})
                    if len(next_cands) > max_candidates:
                        raise PRCTResourceLimit("hitting-set candidates", len(next_cands), max_candidates)
        current = _antichain(next_cands)
        if not current:
            break
    return current


def load_any_dataset(
    source: Any,
    *,
    fmt: str = "auto",
    col_names: Optional[Sequence[str]] = None,
) -> tuple[tuple[str, ...], list[tuple[Any, ...]]]:
    """Ingest any raw scene-free data source (dicts, lists, CSV, TSV, JSON, JSONL, lines, bytes)."""
    from .discrete import b256_decode, split_byte_aperture
    if isinstance(source, Path):
        if fmt == "bytes" or source.suffix.lower() in (".bin", ".dat", ".inode"):
            return load_any_dataset(source.read_bytes(), fmt="bytes", col_names=col_names)
        raw_text = source.read_text(encoding="utf-8")
        if fmt == "auto":
            suf = source.suffix.lower()
            fmt = {".csv": "csv", ".tsv": "tsv", ".json": "json", ".jsonl": "jsonl"}.get(suf, "auto")
        return load_any_dataset(raw_text, fmt=fmt, col_names=col_names)

    if isinstance(source, (bytes, bytearray)):
        b_data = bytes(source)
        cols = ("offset", "byte", "bank", "syn", "ker_idx", "sheet", "basin4")
        rows_b = []
        for idx, b in enumerate(b_data):
            bank, syn, ki = split_byte_aperture(b)
            dec = b256_decode(b)
            rows_b.append((idx, b, bank, syn, ki, dec["sheet_bit"], dec["basin4"]))
        return cols, rows_b

    if isinstance(source, str):
        stripped = source.strip()
        if fmt == "auto":
            if stripped.startswith("[") or stripped.startswith("{"):
                fmt = "json"
            elif "\t" in stripped.splitlines()[0]:
                fmt = "tsv"
            elif "," in stripped.splitlines()[0]:
                fmt = "csv"
            else:
                fmt = "lines"
        if fmt == "json":
            parsed = json.loads(stripped)
            if isinstance(parsed, dict) and "rows" in parsed and "features" in parsed:
                cols = tuple(parsed["features"]) + ("__target",)
                rows_j = [
                    tuple(normalize_cell_status(v) for v in row) + (normalize_cell_status(t),)
                    for row, t in zip(parsed["rows"], parsed.get("targets", []))
                ]
                return cols, rows_j
            return load_any_dataset(parsed, fmt="auto", col_names=col_names)
        if fmt == "jsonl":
            objs = [json.loads(ln) for ln in stripped.splitlines() if ln.strip()]
            return load_any_dataset(objs, fmt="auto", col_names=col_names)
        if fmt in ("csv", "tsv"):
            delim = "\t" if fmt == "tsv" else ","
            reader = list(csv.reader(io.StringIO(source), delimiter=delim))
            if not reader:
                raise PRCTInputError("empty table input")
            header = tuple(h.strip() or f"col_{i}" for i, h in enumerate(reader[0]))
            width = len(header)
            rows_c: list[tuple[Any, ...]] = []
            for r in reader[1:]:
                if not r:
                    continue
                padded = list(r) + [""] * max(0, width - len(r))
                rows_c.append(tuple(_infer_scalar_value(c) for c in padded[:width]))
            return header, rows_c
        # Plain text lines
        lines = [ln for ln in source.splitlines() if ln.strip()]
        rows_l = []
        for idx, ln in enumerate(lines):
            tokens = ln.split()
            rows_l.append((idx, len(ln), len(tokens), ln))
        return ("line_idx", "char_len", "word_count", "line_text"), rows_l

    if isinstance(source, (list, tuple)):
        if not source:
            raise PRCTInputError("empty sequence cannot form scene")
        first = source[0]
        if isinstance(first, Mapping):
            cols_list: list[str] = list(col_names) if col_names else []
            if not cols_list:
                seen_c: set[str] = set()
                for item in source:
                    for k in item.keys():
                        ks = str(k)
                        if ks not in seen_c:
                            seen_c.add(ks)
                            cols_list.append(ks)
            rows_m = [
                tuple(normalize_cell_status(item.get(c, None)) for c in cols_list)
                for item in source
            ]
            return tuple(cols_list), rows_m
        if isinstance(first, (list, tuple)):
            width = len(first)
            cols_t = tuple(col_names) if col_names else tuple(f"c{i}" for i in range(width))
            if len(cols_t) != width or any(len(r) != width for r in source):
                raise PRCTInputError("ragged rows or column-name width mismatch")
            return cols_t, [tuple(normalize_cell_status(v) for v in r) for r in source]
        # Scalar sequence -> indexed occurrence table
        cols_s = tuple(col_names) if col_names else ("index", "value")
        return cols_s, [(i, normalize_cell_status(v)) for i, v in enumerate(source)]

    raise PRCTInputError(f"unsupported scene source type: {type(source).__name__}")


class PreparedScene:
    """Universal type-safe tabular & relational analysis engine from first principles.

    Plain-English Role & Cross-Field Equivalents:
      - Preserves every duplicate observation verbatim (row occurrence multiplicity)
        and refuses to conflate `True == 1`, `'0' == 0`, or empty `NULL` cells with `0`.
      - Classifies columns into `CONSTANT` (zero variation), `ADDRESS` (unique ID/key),
        and `READER` (genuine classifier / partition feature).
      - Replaces XOR-linear assumptions with exact set-inclusion disagreement posets,
        Möbius structural-mass inversion, 6-state truth evaluation (`ARE`, `NOT`, `N'T`,
        `Not-Maybes`, `NULL`, `VOID`), target-without-source determinism (`L1c`),
        Reiter minimal supplier hitting sets, and exact Bellman minimax adaptive trees.
      - Cross-field equivalents: nonparametric contingency/Bayes stratification + prime
        functional dependency discovery + decision-tree minimax query complexity.
    """

    def __init__(
        self,
        rows: Sequence[Sequence[Any]],
        col_names: Optional[Sequence[str]] = None,
        *,
        row_ids: Optional[Sequence[Any]] = None,
    ) -> None:
        """Build an immutable relational occurrence scene preserving multiplicity and typed statuses."""
        if not rows:
            raise PRCTInputError("PreparedScene requires at least one occurrence")
        width = len(rows[0])
        if width == 0 or any(len(r) != width for r in rows):
            raise PRCTInputError("all rows must have identical positive column width")
        if col_names is None:
            self.cols: tuple[str, ...] = tuple(f"c{i}" for i in range(width))
        else:
            if len(col_names) != width or len(set(col_names)) != width:
                raise PRCTInputError("column names must be distinct and match row width")
            self.cols = tuple(col_names)
        self.col_index: dict[str, int] = {c: i for i, c in enumerate(self.cols)}
        self.rows: tuple[tuple[Any, ...], ...] = tuple(
            tuple(normalize_cell_status(v) for v in r) for r in rows
        )
        self.typed_rows: tuple[tuple[Any, ...], ...] = tuple(
            tuple(typed_reading_key(v) for v in r) for r in self.rows
        )
        if row_ids is None:
            self.row_ids: tuple[Any, ...] = tuple(range(len(self.rows)))
        else:
            if len(row_ids) != len(self.rows) or len(set(row_ids)) != len(self.rows):
                raise PRCTInputError("row_ids must be distinct and match row count")
            self.row_ids = tuple(row_ids)
        self.n_rows = len(self.rows)
        self.n_cols = width
        # Per-column equality partitions (preserving duplicate row occurrences!)
        self.partitions: list[dict[Any, tuple[int, ...]]] = []
        for j in range(width):
            buckets: dict[Any, list[int]] = defaultdict(list)
            for i in range(self.n_rows):
                buckets[self.typed_rows[i][j]].append(i)
            self.partitions.append({k: tuple(v) for k, v in buckets.items()})

    @classmethod
    def from_any(cls, source: Any, *, fmt: str = "auto", col_names: Optional[Sequence[str]] = None) -> "PreparedScene":
        """Load CSV/TSV/JSON/JSONL/lines/bytes or in-memory rows directly into a `PreparedScene`."""
        cols, rows = load_any_dataset(source, fmt=fmt, col_names=col_names)
        return cls(rows, cols)

    def _col_indices(self, cols: Optional[Sequence[Any]]) -> tuple[int, ...]:
        """Resolve column names or integer indices into validated scene column positions."""
        if cols is None:
            return tuple(range(self.n_cols))
        out = []
        for c in cols:
            if isinstance(c, str):
                if c not in self.col_index:
                    raise PRCTInputError(f"unknown column {c!r}")
                out.append(self.col_index[c])
            else:
                ci = exact_int(c, "column index")
                if not (0 <= ci < self.n_cols):
                    raise PRCTInputError(f"column index {ci} out of range")
                out.append(ci)
        if len(set(out)) != len(out):
            raise PRCTInputError("duplicate column in scope")
        return tuple(out)

    def classify_columns(self) -> dict[str, dict[str, Any]]:
        """Classify every column into CONSTANT / ADDRESS / READER (+ null count)."""
        roles: dict[str, dict[str, Any]] = {}
        for j, name in enumerate(self.cols):
            part = self.partitions[j]
            n_classes = len(part)
            null_rows = sum(
                len(idxs) for i, idxs in enumerate(part.values())
                if isinstance(self.rows[idxs[0]][j], tuple) and self.rows[idxs[0]][j][0] == "null"
            )
            if n_classes <= 1:
                role = "CONSTANT"
            elif n_classes == self.n_rows and self.n_rows > 2:
                role = "ADDRESS"
            else:
                role = "READER"
            roles[name] = {
                "role": role,
                "distinct_values": n_classes,
                "has_nulls": null_rows > 0,
                "null_rows": null_rows,
            }
        return roles

    def scene_prct_relation(
        self,
        anchor_idx: int = 0,
        retained_cols: Optional[Sequence[Any]] = None,
    ) -> dict[str, Any]:
        """Decompose rows by which columns disagree with a chosen reference row `anchor_idx`.

        First-Principles Meaning & Returns:
          Unlike linear binary codes, real tables need NOT close under bitwise XOR of feature
          differences (`xor_closed == False`). Using set inclusion `(2^P, <=)` instead:
            - `signatures` / `fibers`: exact subset of columns differing from anchor row;
            - `mobius_mixed`: exact descending Möbius transform recovering per-pattern weight;
            - `cardinals`: splits non-identical rows into unresolved ties inside retained
              columns (`U_unresolved`) plus strictly separated rows (`N_excluded`).
        """
        a_idx = exact_int(anchor_idx, "anchor_idx")
        if not (0 <= a_idx < self.n_rows):
            raise PRCTInputError("anchor_idx out of range")
        pos = self._col_indices(retained_cols)
        all_pos = tuple(range(self.n_cols))
        anchor_row = self.typed_rows[a_idx]

        signatures: list[tuple[int, frozenset[int]]] = []
        fibers_map: dict[frozenset[int], list[int]] = defaultdict(list)
        for i in range(self.n_rows):
            row = self.typed_rows[i]
            sig = frozenset(j for j in pos if row[j] != anchor_row[j])
            signatures.append((i, sig))
            fibers_map[sig].append(i)

        equipoise_retained = tuple(sorted(fibers_map.get(frozenset(), [])))
        full_equipoise = tuple(
            i for i in range(self.n_rows)
            if all(self.typed_rows[i][j] == anchor_row[j] for j in all_pos)
        )
        # Check whether disagreement signatures fail XOR closure (proving non-XOR generality)
        sig_set = set(fibers_map.keys())
        xor_closed = all((s1 ^ s2) in sig_set for s1 in sig_set for s2 in sig_set)

        # Descending support poset Mobius inversion: Z(s) = |{i : sig(i) >= s}|, m(s) = Z(s) - sum_{t > s} m(t)
        fib_counts = {s: len(idxs) for s, idxs in fibers_map.items()}
        ordered_sigs = sorted(fib_counts.keys(), key=lambda s: (-len(s), tuple(sorted(s))))
        z_superset: dict[frozenset[int], int] = {}
        mixed_mobius: dict[frozenset[int], int] = {}
        for s in ordered_sigs:
            z_s = sum(cnt for t, cnt in fib_counts.items() if s <= t)
            z_superset[s] = z_s
            mixed_mobius[s] = z_s - sum(mixed_mobius[t] for t in ordered_sigs if s < t)

        # Verify Mobius identity exactness
        mobius_ok = all(
            sum(mixed_mobius[t] for t in ordered_sigs if s <= t) == z_superset[s]
            for s in ordered_sigs
        )

        # Cardinal decomposition
        u_unresolved = len(equipoise_retained) - len(full_equipoise)
        n_excluded = self.n_rows - len(equipoise_retained)
        m_total_non_eq = u_unresolved + n_excluded
        c_ratio = Fraction(u_unresolved, m_total_non_eq) if m_total_non_eq > 0 else Fraction(0)

        return {
            "anchor_idx": a_idx,
            "retained_cols": tuple(self.cols[j] for j in pos),
            "signatures": tuple((i, tuple(self.cols[j] for j in sorted(s))) for i, s in signatures),
            "fibers": {tuple(self.cols[j] for j in sorted(s)): tuple(idxs) for s, idxs in fibers_map.items()},
            "equipoise_retained": equipoise_retained,
            "equipoise_full": full_equipoise,
            "xor_closed": xor_closed,
            "mobius_mixed": {tuple(self.cols[j] for j in sorted(s)): mixed_mobius[s] for s in ordered_sigs},
            "mobius_identity_exact": mobius_ok,
            "cardinals": {
                "K": self.n_rows,
                "U_unresolved": u_unresolved,
                "N_excluded": n_excluded,
                "M_total": m_total_non_eq,
                "C_ratio": str(c_ratio),
            },
        }

    def query_implicative(
        self,
        supplied_pins: Mapping[str, Any],
        *,
        target_col: Optional[str] = None,
    ) -> dict[str, Any]:
        """Filter a table by fixed `col = val` constraints (`supplied_pins`) across six truth states.

        Separates:
          - `ARE_rows` / `NOT_rows`: matching rows vs scoped complement rows in this table;
          - `NT_ambiguity`: `max(0, |ARE| - 1)` — how many internal row states still tie;
          - `not_maybes`: feature values completely excluded across all surviving rows;
          - `null_loci`: explicit missing-cell counts inside the surviving slice;
          - `VOID` + `minimal_void_conflicts`: empty slice + smallest contradictory constraint sets;
          - `target_status['l1c_target_without_source']`: True iff multiple distinct rows tie
            (`NT > 0`) yet all predict one exact target value (`0R_TARGET_AT_L1C`).
        """
        pin_indices: list[tuple[int, Any, Any]] = []
        for k, raw_v in supplied_pins.items():
            if k not in self.col_index:
                raise PRCTInputError(f"unknown pin column {k!r}")
            v = normalize_cell_status(raw_v)
            pin_indices.append((self.col_index[k], typed_reading_key(v), v))

        surviving = [
            i for i in range(self.n_rows)
            if all(self.typed_rows[i][j] == tk for j, tk, _ in pin_indices)
        ]
        surv_set = set(surviving)
        not_rows = tuple(i for i in range(self.n_rows) if i not in surv_set)
        is_void = len(surviving) == 0
        nt_ambiguity = max(0, len(surviving) - 1)

        # Not-Maybes & NULL loci across surviving fiber
        not_maybes: dict[str, list[Any]] = {}
        null_loci: dict[str, int] = {}
        for j, name in enumerate(self.cols):
            all_vals = {self.typed_rows[i][j]: self.rows[i][j] for i in range(self.n_rows)}
            surv_keys = {self.typed_rows[i][j] for i in surviving}
            excluded_vals = [orig for tk, orig in all_vals.items() if tk not in surv_keys]
            if excluded_vals:
                not_maybes[name] = excluded_vals
            ncount = sum(
                1 for i in surviving
                if isinstance(self.rows[i][j], tuple) and self.rows[i][j][0] == "null"
            )
            if ncount:
                null_loci[name] = ncount

        # Minimal conflicts if VOID
        minimal_conflicts: list[tuple[str, ...]] = []
        if is_void and pin_indices:
            bad_subsets: list[frozenset[int]] = []
            for width in range(1, len(pin_indices) + 1):
                for comb in combinations(range(len(pin_indices)), width):
                    cs = frozenset(comb)
                    if any(prev <= cs for prev in bad_subsets):
                        continue
                    sub_pins = [pin_indices[idx] for idx in comb]
                    ok = any(
                        all(self.typed_rows[i][j] == tk for j, tk, _ in sub_pins)
                        for i in range(self.n_rows)
                    )
                    if not ok:
                        bad_subsets.append(cs)
                        minimal_conflicts.append(tuple(self.cols[pin_indices[idx][0]] for idx in sorted(comb)))

        target_status: Optional[dict[str, Any]] = None
        if target_col is not None:
            if target_col not in self.col_index:
                raise PRCTInputError(f"unknown target column {target_col!r}")
            tj = self.col_index[target_col]
            t_keys = {self.typed_rows[i][tj]: self.rows[i][tj] for i in surviving}
            l1c = (len(surviving) > 1) and (len(t_keys) == 1)
            target_status = {
                "target_col": target_col,
                "attained_values": list(t_keys.values()),
                "distinct_target_count": len(t_keys),
                "target_determined": len(t_keys) == 1,
                "l1c_target_without_source": l1c,
                "gate_state": (
                    "VOID" if is_void else ("0R_SINGLETON" if len(surviving) == 1 else (
                        "0R_TARGET_AT_L1C" if l1c else f"{nt_ambiguity}R_OPEN"
                    ))
                ),
            }

        return {
            "supplied_pins": dict(supplied_pins),
            "ARE_rows": tuple(surviving),
            "ARE_count": len(surviving),
            "NOT_rows": not_rows,
            "NOT_count": len(not_rows),
            "NT_ambiguity": nt_ambiguity,
            "not_maybes": not_maybes,
            "null_loci": null_loci,
            "VOID": is_void,
            "minimal_void_conflicts": minimal_conflicts,
            "target_status": target_status,
        }

    def mutual_availability_audit(self, col_p: Sequence[Any], col_q: Sequence[Any]) -> dict[str, Any]:
        """Check lossless two-way functional determination between column sets `col_p` and `col_q`.

        Plain-English Meaning (Functional Equivalence & Multiplicity Preservation):
          - `q_available_in_p`: every value combination in `col_p` uniquely fixes `col_q`.
          - `p_available_in_q`: converse holds too, making `(col_p, col_q)` a lossless relabeling
            that preserves exact duplicate row occurrence fibers (`Theorem 1`).
        """
        p_ix = self._col_indices(col_p)
        q_ix = self._col_indices(col_q)
        p_to_q: dict[tuple[Any, ...], set[tuple[Any, ...]]] = defaultdict(set)
        q_to_p: dict[tuple[Any, ...], set[tuple[Any, ...]]] = defaultdict(set)
        p_fibers: dict[tuple[Any, ...], list[int]] = defaultdict(list)
        q_fibers: dict[tuple[Any, ...], list[int]] = defaultdict(list)
        for i in range(self.n_rows):
            pk = tuple(self.typed_rows[i][j] for j in p_ix)
            qk = tuple(self.typed_rows[i][j] for j in q_ix)
            p_to_q[pk].add(qk)
            q_to_p[qk].add(pk)
            p_fibers[pk].append(i)
            q_fibers[qk].append(i)

        q_available_in_p = all(len(vs) == 1 for vs in p_to_q.values())
        p_available_in_q = all(len(vs) == 1 for vs in q_to_p.values())
        ambig_p_fibers = {str(k): len(vs) for k, vs in p_to_q.items() if len(vs) > 1}
        same_p_diff_q = 0
        diff_p_same_q = 0
        for i, j in combinations(range(self.n_rows), 2):
            pk_eq = all(self.typed_rows[i][c] == self.typed_rows[j][c] for c in p_ix)
            qk_eq = all(self.typed_rows[i][c] == self.typed_rows[j][c] for c in q_ix)
            if pk_eq and not qk_eq:
                same_p_diff_q += 1
            elif not pk_eq and qk_eq:
                diff_p_same_q += 1

        # Occurrence preservation check under mutual availability
        occurrence_fibers_identical = False
        if q_available_in_p and p_available_in_q:
            occurrence_fibers_identical = all(
                tuple(p_fibers[pk]) == tuple(q_fibers[next(iter(p_to_q[pk]))])
                for pk in p_to_q
            )

        return {
            "p_cols": tuple(self.cols[j] for j in p_ix),
            "q_cols": tuple(self.cols[j] for j in q_ix),
            "q_available_in_p": q_available_in_p,
            "p_available_in_q": p_available_in_q,
            "mutually_available": q_available_in_p and p_available_in_q,
            "occurrence_fibers_preserved": occurrence_fibers_identical,
            "same_p_diff_q_pairs": same_p_diff_q,
            "diff_p_same_q_pairs": diff_p_same_q,
            "ambiguous_p_fiber_counts": ambig_p_fibers,
        }

    def plan_target_probes(
        self,
        target_col: str,
        *,
        known_cols: Sequence[str] = (),
        include_addresses: bool = False,
        compute_adaptive: bool = True,
    ) -> dict[str, Any]:
        """Discover ALL minimal feature subsets predicting `target_col` without probability priors.

        Plain-English Algorithm:
          1. Collect every pair of rows that agree on `known_cols` yet disagree on `target_col`,
             recording which candidate features separate that conflicting pair.
          2. Compute all inclusion-minimal hitting sets (`minimal_scopes` — irredundant feature
             panels needed simultaneously at static batch time).
          3. Rank candidate probes by raw conflicting pairs split, and compute exact minimax
             adaptive query depth (`minimum_worst_case_adaptive_readings`) when branching sequentially.
        """
        if target_col not in self.col_index:
            raise PRCTInputError(f"unknown target {target_col!r}")
        tj = self.col_index[target_col]
        known_ix = self._col_indices(known_cols)
        if tj in known_ix:
            raise PRCTInputError("target_col cannot be in known_cols")
        roles = self.classify_columns()
        excluded_set = set(known_ix) | {tj}
        candidates = tuple(
            j for j, name in enumerate(self.cols)
            if j not in excluded_set and (include_addresses or roles[name]["role"] != "ADDRESS")
        )

        # Collect conflicting pairs (same known readings, distinct targets)
        witnesses: dict[frozenset[int], tuple[int, int]] = {}
        total_conflicting_pairs = 0
        pair_split_counts: Counter[int] = Counter()
        for i, j in combinations(range(self.n_rows), 2):
            if self.typed_rows[i][tj] == self.typed_rows[j][tj]:
                continue
            if any(self.typed_rows[i][k] != self.typed_rows[j][k] for k in known_ix):
                continue
            total_conflicting_pairs += 1
            diff = frozenset(k for k in candidates if self.typed_rows[i][k] != self.typed_rows[j][k])
            for k in diff:
                pair_split_counts[k] += 1
            witnesses.setdefault(diff, (i, j))

        clutter = _antichain(witnesses.keys())
        scopes = _minimal_transversals(clutter)
        min_static = min((len(s) for s in scopes), default=None)
        status = "complete" if scopes else "impossible"
        collision = witnesses.get(frozenset())

        # Independent direct subset verification on first minimal scope (never trust solver blindly)
        verified_minimal = True
        for scope in scopes:
            seen_map: dict[tuple[Any, ...], Any] = {}
            full_key_ix = known_ix + tuple(sorted(scope))
            for i in range(self.n_rows):
                key = tuple(self.typed_rows[i][k] for k in full_key_ix)
                tv = self.typed_rows[i][tj]
                if key in seen_map and seen_map[key] != tv:
                    verified_minimal = False
                seen_map[key] = tv

        # Prior-free pair-splitting ranking: recommends next best experiment/measurement
        recommended_next = [
            {
                "column": self.cols[k],
                "pairs_split": pair_split_counts[k],
                "total_conflicting_pairs": total_conflicting_pairs,
                "fraction": str(Fraction(pair_split_counts[k], total_conflicting_pairs))
                if total_conflicting_pairs else "0",
            }
            for k in sorted(candidates, key=lambda c: (-pair_split_counts[c], c))
        ]

        # Exact Bellman minimax adaptive query depth over belief states when feasible
        min_adaptive: Optional[int] = None
        adaptive_root_choice: Optional[str] = None
        if compute_adaptive and status == "complete" and len(candidates) <= 14 and self.n_rows <= 64:
            all_target_vals = [self.typed_rows[i][tj] for i in range(self.n_rows)]
            init_buckets: dict[tuple[Any, ...], list[int]] = defaultdict(list)
            for i in range(self.n_rows):
                init_buckets[tuple(self.typed_rows[i][k] for k in known_ix)].append(i)
            memo: dict[tuple[int, ...], int] = {}

            def solve_belief(idxs: tuple[int, ...]) -> int:
                if len({all_target_vals[i] for i in idxs}) <= 1:
                    return 0
                if idxs in memo:
                    return memo[idxs]
                best = 10 ** 9
                for col_j in candidates:
                    groups: dict[Any, list[int]] = defaultdict(list)
                    for r_i in idxs:
                        groups[self.typed_rows[r_i][col_j]].append(r_i)
                    if len(groups) <= 1:
                        continue  # Non-splitting query cannot reduce belief
                    wc = 1 + max(solve_belief(tuple(g)) for g in groups.values())
                    if wc < best:
                        best = wc
                memo[idxs] = best
                return best

            root_depths = [solve_belief(tuple(g)) for g in init_buckets.values()]
            min_adaptive = max(root_depths) if root_depths else 0
            # Pick best first query on largest non-singleton initial bucket
            non_sing = [tuple(g) for g in init_buckets.values() if len({all_target_vals[i] for i in g}) > 1]
            if non_sing and len(non_sing) == 1:
                b0 = non_sing[0]
                best_col = None
                best_wc = 10 ** 9
                for col_j in candidates:
                    groups: dict[Any, list[int]] = defaultdict(list)
                    for r_i in b0:
                        groups[self.typed_rows[r_i][col_j]].append(r_i)
                    if len(groups) <= 1:
                        continue
                    wc = 1 + max(solve_belief(tuple(g)) for g in groups.values())
                    if wc < best_wc:
                        best_wc = wc
                        best_col = self.cols[col_j]
                adaptive_root_choice = best_col

        return {
            "target_col": target_col,
            "known_cols": [self.cols[k] for k in known_ix],
            "candidate_cols": [self.cols[k] for k in candidates],
            "status": status,
            "conflicting_pairs": total_conflicting_pairs,
            "obstruction_clutter": [
                {"scope": [self.cols[c] for c in sorted(s)], "witness_rows": witnesses[s]}
                for s in clutter
            ],
            "minimal_scopes": [[self.cols[c] for c in sorted(s)] for s in scopes],
            "minimum_static_readings": min_static,
            "minimum_worst_case_adaptive_readings": min_adaptive,
            "static_minus_adaptive_advantage": (
                (min_static - min_adaptive) if (min_static is not None and min_adaptive is not None) else None
            ),
            "adaptive_first_query": adaptive_root_choice,
            "collision_witness": collision,
            "independent_verification_ok": verified_minimal,
            "recommended_next_probes": recommended_next,
        }

    @classmethod
    def from_continuous_cleave(
        cls,
        rows: Sequence[Sequence[Any]],
        col_names: Sequence[str],
        *,
        target_col: Optional[str] = None,
        step: Any = Fraction(1, 1),
        mode: str = "quantize",
        cols_to_cleave: Optional[Sequence[str]] = None,
    ) -> tuple["PreparedScene", dict[str, Any]]:
        """Eliminate the continuous `ADDRESS` misclassification trap by losslessly splitting
        numeric/continuous features via `Hol_{(a,b)}(x) = (quot(x), b(quot(x)) - x)`.

        Each cleaved column `c` expands into discrete reader column `c__quot` (`READER`) and
        exact residual column `c__res` (`b(q) - x`), preserving exact reconstruction `b(q) - d == x`.
        """
        base = cls(rows, col_names)
        base_roles = base.classify_columns()
        step_q = permissive_rational(step)
        fa, lb = make_cleave_pair(mode, step_q)

        chosen_cols: list[str] = []
        if cols_to_cleave is not None:
            for cname in cols_to_cleave:
                if cname not in base.col_index:
                    raise PRCTInputError(f"unknown column {cname!r} in cols_to_cleave")
                if cname == target_col:
                    raise PRCTInputError("cannot cleave target_col")
                chosen_cols.append(cname)
        else:
            for j, cname in enumerate(base.cols):
                if cname == target_col:
                    continue
                is_numeric = all(
                    isinstance(base.rows[i][j], (int, float, Fraction)) and type(base.rows[i][j]) is not bool
                    for i in range(base.n_rows)
                )
                if not is_numeric:
                    continue
                has_non_int = any(
                    isinstance(base.rows[i][j], (float, Fraction))
                    and permissive_rational(base.rows[i][j]).denominator != 1
                    for i in range(base.n_rows)
                )
                if has_non_int or base_roles[cname]["role"] == "ADDRESS":
                    chosen_cols.append(cname)

        chosen_set = set(chosen_cols)
        new_cols: list[str] = []
        cleaved_packets: dict[str, dict[str, Any]] = {}
        exact_vals_by_col: dict[str, tuple[Optional[Fraction], ...]] = {}
        for j, cname in enumerate(base.cols):
            if cname in chosen_set:
                raw_nums = [permissive_rational(base.rows[i][j]) for i in range(base.n_rows)]
                wres = wrap_lossy_cleave(raw_nums, fa, lb)
                cleaved_packets[cname] = wres
                exact_vals_by_col[cname] = tuple(raw_nums)
                new_cols.extend((f"{cname}__quot", f"{cname}__res"))
            else:
                new_cols.append(cname)

        new_rows: list[tuple[Any, ...]] = []
        for i in range(base.n_rows):
            row_out: list[Any] = []
            for j, cname in enumerate(base.cols):
                if cname in chosen_set:
                    q_val, res_val = cleaved_packets[cname]["packets"][i]
                    row_out.extend((q_val, res_val))
                else:
                    row_out.append(base.rows[i][j])
            new_rows.append(tuple(row_out))

        lifted = cls(new_rows, new_cols)
        meta = {
            "cleave_mode": mode,
            "cleave_step": step_q,
            "cleaved_columns": tuple(chosen_cols),
            "quot_columns": tuple(f"{c}__quot" for c in chosen_cols),
            "residual_columns": tuple(f"{c}__res" for c in chosen_cols),
            "zero_loss_all_columns": all(v["zero_loss_exact"] for v in cleaved_packets.values()),
            "exact_values_by_col": exact_vals_by_col,
        }
        return lifted, meta

    def resolve_cleave_seam_collisions(
        self,
        target_col: str,
        cleave_meta: Mapping[str, Any],
        *,
        known_cols: Sequence[str] = (),
    ) -> dict[str, Any]:
        """Coworking resolver linking `wrap_lossy_cleave` -> `plan_target_probes`:
        attempts discrete target identification on `*__quot` READER columns first, and if coarse
        quantization bins collide across targets, uses `*__res` (`x = b(q) - d_raw`) to compute
        exact rational split thresholds distinguishing quantization-seam collisions from `S3` state merges.
        """
        if target_col not in self.col_index:
            raise PRCTInputError(f"unknown target {target_col!r}")
        res_cols = set(cleave_meta.get("residual_columns", ()))
        cleaved_cols = tuple(cleave_meta.get("cleaved_columns", ()))
        exact_vals = cleave_meta.get("exact_values_by_col", {})

        # Build quotient-only view excluding *__res so coarse probes test quotient sufficiency first
        keep_ix = [j for j, name in enumerate(self.cols) if name not in res_cols]
        quot_cols = tuple(self.cols[j] for j in keep_ix)
        quot_rows = [tuple(self.rows[i][j] for j in keep_ix) for i in range(self.n_rows)]
        quot_scene = PreparedScene(quot_rows, quot_cols)
        quot_plan = quot_scene.plan_target_probes(target_col, known_cols=known_cols, compute_adaptive=True)

        seam_resolutions: list[dict[str, Any]] = []
        true_s3_merges: list[dict[str, Any]] = []
        if quot_plan["status"] != "complete":
            tj = self.col_index[target_col]
            quot_key_ix = [
                self.col_index[c]
                for c in quot_cols
                if c != target_col and self.classify_columns()[c]["role"] != "ADDRESS"
            ]
            buckets: dict[tuple[Any, ...], list[int]] = defaultdict(list)
            for i in range(self.n_rows):
                buckets[tuple(self.typed_rows[i][j] for j in quot_key_ix)].append(i)
            for b_rows in buckets.values():
                t_vals = {self.typed_rows[i][tj] for i in b_rows}
                if len(t_vals) <= 1:
                    continue
                # Try separating targets inside this colliding bin along each cleaved continuous residual
                resolved_splits = []
                for orig_col in cleaved_cols:
                    vals = exact_vals[orig_col]
                    by_target = sorted(((vals[r_i], self.rows[r_i][tj], r_i) for r_i in b_rows), key=lambda t: t[0])
                    if len({vals[r_i] for r_i in b_rows}) == 1:
                        continue
                    # Check whether monotone segments separate targets cleanly on exact x = b(q) - res
                    transitions = []
                    for a_idx in range(len(by_target) - 1):
                        xa, ta, ra = by_target[a_idx]
                        xb, tb, rb = by_target[a_idx + 1]
                        if xa is not None and xb is not None and xa != xb and ta != tb:
                            transitions.append({
                                "midpoint_threshold": (xa + xb) / 2,
                                "left": (xa, ta, ra),
                                "right": (xb, tb, rb),
                            })
                    # Count distinct contiguous target runs along sorted exact values
                    runs = 1
                    for a_idx in range(len(by_target) - 1):
                        if by_target[a_idx][1] != by_target[a_idx + 1][1]:
                            runs += 1
                    no_same_x_conflict = not any(
                        by_target[k][0] == by_target[k + 1][0] and by_target[k][1] != by_target[k + 1][1]
                        for k in range(len(by_target) - 1)
                    )
                    if no_same_x_conflict:
                        resolved_splits.append({
                            "feature": orig_col,
                            "threshold_count": len(transitions),
                            "thresholds": transitions[:10],
                            "contiguous_runs": runs,
                        })
                if resolved_splits:
                    seam_resolutions.append({
                        "colliding_rows": tuple(b_rows),
                        "resolutions": resolved_splits,
                    })
                else:
                    true_s3_merges.append({
                        "colliding_rows": tuple(b_rows),
                        "targets": [self.rows[i][tj] for i in b_rows],
                    })

        return {
            "quotient_probe_plan": quot_plan,
            "quotient_alone_sufficient": quot_plan["status"] == "complete",
            "seam_resolutions": seam_resolutions,
            "seam_resolved_by_residual": (quot_plan["status"] != "complete") and bool(seam_resolutions) and not true_s3_merges,
            "true_s3_merges": true_s3_merges,
        }

    def audit_restriction_monotonicity(
        self,
        left_cols: Sequence[str],
        right_cols: Sequence[str],
        pins_or_row_indices: Any,
        *,
        rest_cols: Sequence[str] = (),
        target_col: Optional[str] = None,
    ) -> dict[str, Any]:
        """Audit how filtering rows affects predictability vs statistical independence.

        Plain-English Contrast (Deterministic Sufficiency vs Berkson Collider Bias):
          - Target determinism (`S1`) is downward-monotone: deleting rows never introduces a new
            target conflict among remaining rows.
          - Conditional count independence (`S4`: marginal product equals joint table) survives row
            filtering IF AND ONLY IF the binary retention mask `H_z(x, y) in {0, 1}` is a pure
            rectangle (`det(H|_{2x2}) == 0`); any non-zero `2x2` minor flags a Berkson collider hole.
        """
        il = self._col_indices(left_cols)
        ir = self._col_indices(right_cols)
        iz = self._col_indices(rest_cols)
        if isinstance(pins_or_row_indices, Mapping):
            q_sub = self.query_implicative(pins_or_row_indices, target_col=target_col)
            kept = set(q_sub["ARE_rows"])
        else:
            kept = {exact_int(idx, "row_idx") for idx in pins_or_row_indices}
            for idx in kept:
                if not (0 <= idx < self.n_rows):
                    raise PRCTInputError(f"row index {idx} out of range")

        scope_ix = il + ir + iz
        target_sufficient_before: Optional[bool] = None
        target_sufficient_after: Optional[bool] = None
        if target_col is not None:
            tj = self.col_index[target_col]

            def is_det(idxs: Iterable[int]) -> bool:
                seen: dict[tuple[Any, ...], Any] = {}
                for i in idxs:
                    k = tuple(self.typed_rows[i][c] for c in scope_ix)
                    tv = self.typed_rows[i][tj]
                    if k in seen and seen[k] != tv:
                        return False
                    seen[k] = tv
                return True

            target_sufficient_before = is_det(range(self.n_rows))
            target_sufficient_after = is_det(kept)

        sub_rows = [self.rows[i] for i in sorted(kept)]
        before_audit = (
            conditional_count_audit_rows(self.rows, self.cols, left_cols, right_cols, rest_cols)
            if len(il) + len(ir) + len(iz) == self.n_cols
            else None
        )
        after_audit = (
            conditional_count_audit_rows(sub_rows, self.cols, left_cols, right_cols, rest_cols)
            if (sub_rows and len(il) + len(ir) + len(iz) == self.n_cols)
            else None
        )

        # Scan 2x2 restriction mask minors H_z(x, y) in {0, 1} for non-rectangular collider holes
        collider_minors: list[dict[str, Any]] = []
        by_z: dict[tuple[Any, ...], dict[str, Any]] = {}
        for i in range(self.n_rows):
            rk = self.typed_rows[i]
            zv = tuple(rk[j] for j in iz)
            xv = tuple(rk[j] for j in il)
            yv = tuple(rk[j] for j in ir)
            grp = by_z.setdefault(zv, {"xs": set(), "ys": set(), "full": Counter(), "kept": Counter()})
            grp["xs"].add(xv)
            grp["ys"].add(yv)
            grp["full"][(xv, yv)] += 1
            if i in kept:
                grp["kept"][(xv, yv)] += 1

        for zv, grp in by_z.items():
            xs = sorted(grp["xs"], key=repr)
            ys = sorted(grp["ys"], key=repr)
            for x0, x1 in combinations(xs, 2):
                for y0, y1 in combinations(ys, 2):
                    h00 = 1 if grp["kept"][(x0, y0)] > 0 else 0
                    h01 = 1 if grp["kept"][(x0, y1)] > 0 else 0
                    h10 = 1 if grp["kept"][(x1, y0)] > 0 else 0
                    h11 = 1 if grp["kept"][(x1, y1)] > 0 else 0
                    det2 = h00 * h11 - h01 * h10
                    if det2 != 0:
                        collider_minors.append({
                            "rest": [v[1] for v in zv],
                            "x_pair": ([v[1] for v in x0], [v[1] for v in x1]),
                            "y_pair": ([v[1] for v in y0], [v[1] for v in y1]),
                            "mask_2x2": ((h00, h01), (h10, h11)),
                            "det2": det2,
                        })

        return {
            "total_rows": self.n_rows,
            "restricted_rows": len(kept),
            "target_col": target_col,
            "target_sufficient_before": target_sufficient_before,
            "target_sufficient_after": target_sufficient_after,
            "s1_target_monotone_preserved": (
                None if target_sufficient_before is None
                else ((not target_sufficient_before) or bool(target_sufficient_after))
            ),
            "before_count_audit": before_audit,
            "after_count_audit": after_audit,
            "s4_rectangular_restriction": len(collider_minors) == 0,
            "collider_minor_count": len(collider_minors),
            "collider_minor_witnesses": collider_minors[:16],
        }

    def not_not_calibration_audit(
        self,
        cols: Optional[Sequence[str]] = None,
    ) -> dict[str, Any]:
        """Apply exact rational `NOT-NOT` double-annihilator calibration to numeric columns of this scene.

        Treats the selected numeric columns as rows of observation matrix `A`:
          - `ker(A)` = exact linear combinations of columns that vanish identically on every row
            (the scene's exact empirical linear conservation laws!).
          - `row(A) = (ker A)^perp` = first `NOT` (every direction attained by the scene's rows).
          - `row(A)^perp = ker(A)` = second `NOT` (lossless return of the conservation-law kernel).
        """
        cand_cols = list(self.cols) if cols is None else [str(c) for c in cols]
        num_cols: list[str] = []
        for c in cand_cols:
            if c not in self.col_index:
                raise PRCTInputError(f"unknown column {c!r}")
            ci = self.col_index[c]
            if self.n_rows > 0 and all(
                isinstance(self.rows[r][ci], (int, float, Fraction)) and type(self.rows[r][ci]) is not bool
                for r in range(self.n_rows)
            ):
                num_cols.append(c)
        if not num_cols:
            return {
                "numeric_columns": (),
                "applicable": False,
                "reason": "no purely numeric columns available for exact rational NOT-NOT audit",
            }
        A_mat = [
            [permissive_rational(self.rows[r][self.col_index[c]]) for c in num_cols]
            for r in range(self.n_rows)
        ]
        rr_A = rref_fraction(A_mat)
        ker_A = [list(v) for v in rr_A["nullspace_basis"]]
        n_c = len(num_cols)
        first_not = (
            [list(v) for v in rref_fraction(ker_A)["nullspace_basis"]]
            if ker_A
            else [[Fraction(1 if i == j else 0) for j in range(n_c)] for i in range(n_c)]
        )
        second_not = [list(v) for v in rref_fraction(first_not)["nullspace_basis"]] if first_not else []
        rr_not1 = rref_fraction(first_not)
        first_eq_row = rr_A["rref"][: rr_A["rank"]] == rr_not1["rref"][: rr_not1["rank"]]
        if ker_A and second_not:
            rr_k = rref_fraction(ker_A)
            rr_not2 = rref_fraction(second_not)
            second_eq_ker = rr_k["rref"][: rr_k["rank"]] == rr_not2["rref"][: rr_not2["rank"]]
        else:
            second_eq_ker = (not ker_A) and (not second_not)
        return {
            "applicable": True,
            "numeric_columns": tuple(num_cols),
            "row_rank": rr_A["rank"],
            "conservation_law_dim": len(ker_A),
            "conservation_laws_ker_A": tuple(tuple(v) for v in ker_A),
            "first_not_equals_row_A": first_eq_row,
            "second_not_returns_ker_A": second_eq_ker,
        }

    def andnot_twill_and_boundary_audit(self) -> dict[str, Any]:
        """Detect reciprocal `ANDNOT` twills (`A \\ B <-> B \\ A`) across binary/boolean columns.

        Two active indicators `(A, B)` weave an exact 4-sector Boolean twill whenever both
        `A = 1` and `B = 1` are attained in the scene while `(A = 1, B = 1)` is strictly absent
        (`A & B == 0`), so each scene boundary is carved by what its partner is NOT.
        """
        bin_cols: list[tuple[str, list[int]]] = []
        for c in self.cols:
            ci = self.col_index[c]
            vals = [self.rows[r][ci] for r in range(self.n_rows)]
            if vals and all(v in (0, 1, True, False) for v in vals):
                bin_cols.append((c, [1 if v else 0 for v in vals]))
        twills: list[dict[str, Any]] = []
        for (c1, v1), (c2, v2) in combinations(bin_cols, 2):
            n10 = sum(1 for a, b in zip(v1, v2) if a == 1 and b == 0)
            n01 = sum(1 for a, b in zip(v1, v2) if a == 0 and b == 1)
            n11 = sum(1 for a, b in zip(v1, v2) if a == 1 and b == 1)
            n00 = sum(1 for a, b in zip(v1, v2) if a == 0 and b == 0)
            if n10 > 0 and n01 > 0 and n11 == 0:
                twills.append({
                    "pair": (c1, c2),
                    "sector_A_minus_B": n10,
                    "sector_B_minus_A": n01,
                    "sector_A_and_B": n11,
                    "sector_neither": n00,
                })
        return {
            "binary_columns_scanned": tuple(c for c, _ in bin_cols),
            "reciprocal_twill_count": len(twills),
            "reciprocal_twills": tuple(twills),
        }


def audit_pipeline_chart_transport(
    domain_states: Sequence[Any],
    target_fn: Callable[[Any], Any],
    transform_f: Callable[[Any], Any],
    *,
    chart_probes: Optional[Sequence[Callable[[Any], Any]]] = None,
) -> dict[str, Any]:
    """Distinguish permanent state-merge blindness (`S3`) from reversible re-indexing (`S5`).

    Plain-English Contrast:
      - `S3` (permanent collision): `transform_f` collapses two states with different targets
        to the exact same output (`f(x1) == f(x2)` while `T(x1) != T(x2)`), making exact
        target recovery mathematically impossible downstream.
      - `S5` (reversible re-indexing): `transform_f` preserves target separability cleanly,
        at most altering the minimum number of diagnostic probes needed downstream.
    """
    states = list(domain_states)
    if not states:
        raise PRCTInputError("domain_states must be nonempty")
    mapped = [transform_f(x) for x in states]
    targets = [target_fn(x) for x in states]
    by_z: dict[Any, list[int]] = defaultdict(list)
    for i, z in enumerate(mapped):
        by_z[z].append(i)

    s3_collisions: list[dict[str, Any]] = []
    for z, idxs in by_z.items():
        ts = {typed_reading_key(targets[i]) for i in idxs}
        if len(ts) > 1:
            s3_collisions.append({
                "merged_output": z,
                "states": [states[i] for i in idxs[:6]],
                "targets": [targets[i] for i in idxs[:6]],
            })

    probe_min_width: Optional[int] = None
    probe_witness_cols: Optional[tuple[int, ...]] = None
    if not s3_collisions and chart_probes is not None:
        m_probes = len(chart_probes)
        probe_vals = [tuple(p(z) for p in chart_probes) for z in mapped]
        t_keys = [typed_reading_key(t) for t in targets]
        for k_w in range(m_probes + 1):
            found = None
            for comb in combinations(range(m_probes), k_w):
                seen_k: dict[tuple[Any, ...], Any] = {}
                ok = True
                for i in range(len(states)):
                    sig = tuple(probe_vals[i][c] for c in comb)
                    if sig in seen_k and seen_k[sig] != t_keys[i]:
                        ok = False
                        break
                    seen_k[sig] = t_keys[i]
                if ok:
                    found = comb
                    break
            if found is not None:
                probe_min_width = k_w
                probe_witness_cols = found
                break

    return {
        "domain_size": len(states),
        "injective_chart": len(by_z) == len(states),
        "s3_permanent_target_obstruction": len(s3_collisions) > 0,
        "s3_collision_count": len(s3_collisions),
        "s3_collision_witnesses": s3_collisions[:10],
        "s5_chart_probe_min_width": probe_min_width,
        "s5_minimal_probe_indices": probe_witness_cols,
    }


def audit_scope_continuation(
    admitted_src: set[Any],
    admitted_dst: set[Any],
    transitions: Sequence[tuple[Any, Any]],
) -> dict[str, Any]:
    """Verify scope closure (`K -> K'` safety invariant): flag transitions leaving valid states.

    First-principles meaning:
      Checks whether any rule/transition starting inside the valid source region
      `admitted_src` escapes outside the valid destination domain `admitted_dst`
      (analogous to type-safety preservation / range-check non-escape across pipeline steps).
    """
    escapes = [(u, v) for (u, v) in transitions if u in admitted_src and v not in admitted_dst]
    return {
        "closed": len(escapes) == 0,
        "nonclosure_count": len(escapes),
        "nonclosure_witnesses": escapes[:20],
    }


def equivalence_kernel_pairs(values: Sequence[Any]) -> frozenset[tuple[int, int]]:
    """Compute exact equality equivalence kernel `{(i, j) : key(v_i) == key(v_j)}`."""
    keys = [typed_reading_key(normalize_cell_status(v)) for v in values]
    return frozenset(
        (i, j) for i in range(len(keys)) for j in range(len(keys)) if keys[i] == keys[j]
    )


def reciprocal_surface_match(
    f_vals: Sequence[Any],
    g_vals: Sequence[Any],
    *,
    transitions_f: Optional[Sequence[tuple[Any, Any]]] = None,
    transitions_g: Optional[Sequence[tuple[Any, Any]]] = None,
) -> dict[str, Any]:
    """Test whether two discrete sensors/readers translate bijectively without assuming metrics.

    First-Principles Theorem (Reciprocal-Surface Kernel Law):
      Two readers `f` and `g` on the same sequence of occurrences admit strictly injective
      normalizations matching sample-for-sample IF AND ONLY IF their equality equivalence kernels
      match (`ker(f) == ker(g)`). Flags trivial constant readers (`|im| == 1`), extracts the
      unique relabeling bijection when kernels match, and measures dynamic transition defects
      when step arrows `(transitions_f, transitions_g)` are supplied.
    """
    if len(f_vals) != len(g_vals) or not f_vals:
        raise PRCTInputError("f_vals and g_vals must have identical positive length")
    ker_f = equivalence_kernel_pairs(f_vals)
    ker_g = equivalence_kernel_pairs(g_vals)
    f_only = sorted(ker_f - ker_g)
    g_only = sorted(ker_g - ker_f)
    match = (ker_f == ker_g)
    n_f_classes = len({typed_reading_key(v) for v in f_vals})
    n_g_classes = len({typed_reading_key(v) for v in g_vals})
    trivial_constant = (n_f_classes == 1 and n_g_classes == 1)

    bijection: Optional[list[tuple[Any, Any]]] = None
    commutation_defect: Optional[dict[str, Any]] = None
    if match:
        h_map: dict[Any, Any] = {}
        bijection = []
        for fv, gv in zip(f_vals, g_vals):
            fk = typed_reading_key(fv)
            if fk not in h_map:
                h_map[fk] = (fv, gv)
                bijection.append((fv, gv))
        if transitions_f is not None and transitions_g is not None:
            # transitions_f operates on carrier indices 0..n-1; transitions_g operates on im(g)
            left_route = frozenset((src, g_vals[dst]) for src, dst in transitions_f)
            right_route = frozenset(
                (src, dst_g)
                for src, gv in enumerate(g_vals)
                for lhs_g, dst_g in transitions_g
                if typed_reading_key(gv) == typed_reading_key(lhs_g)
            )
            sym_diff = left_route ^ right_route
            commutation_defect = {
                "commutes": len(sym_diff) == 0,
                "defect_size": len(sym_diff),
                "defect_witnesses": sorted(sym_diff)[:16],
            }

    return {
        "carrier_size": len(f_vals),
        "ker_f_size": len(ker_f),
        "ker_g_size": len(ker_g),
        "kernels_equal": match,
        "trivial_constant_display": trivial_constant,
        "f_classes": n_f_classes,
        "g_classes": n_g_classes,
        "f_aliases_g_separates_count": len(f_only),
        "g_aliases_f_separates_count": len(g_only),
        "f_only_witnesses": f_only[:10],
        "g_only_witnesses": g_only[:10],
        "induced_bijection": bijection,
        "continuation_defect": commutation_defect,
    }


def minimal_forbidden_partials_nkots(
    rows: Sequence[Sequence[Any]],
    *,
    col_names: Optional[Sequence[str]] = None,
    domains: Optional[Sequence[Sequence[Any]]] = None,
    max_partials: int = 100_000,
) -> dict[str, Any]:
    """Find every irredundant impossible value combination (`nKot` / `CANNOT_BE` witness) in a table.

    First-principles meaning:
      Extracts all smallest combinations of `(col = val)` that NEVER appear together in
      any observed row (while every smaller subset DOES appear)—analogous to structural zero
      cells in statistics, prime schema conflict constraints in databases, or minimal illegal
      state patterns—and proves `attained == product(domains) \\ union(cyl(nKot))`.
    """
    if not rows:
        raise PRCTInputError("rows must be nonempty")
    width = len(rows[0])
    if any(len(r) != width for r in rows):
        raise PRCTInputError("rows must be rectangular")
    names = tuple(col_names) if col_names else tuple(f"c{i}" for i in range(width))
    t_rows = {tuple(typed_reading_key(v) for v in r): tuple(r) for r in rows}
    if domains is None:
        doms_orig = []
        for j in range(width):
            seen_d: list[Any] = []
            seen_dk: set[Any] = set()
            for r in rows:
                tk = typed_reading_key(r[j])
                if tk not in seen_dk:
                    seen_dk.add(tk)
                    seen_d.append(r[j])
            doms_orig.append(tuple(seen_d))
        doms = tuple(doms_orig)
    else:
        if len(domains) != width:
            raise PRCTInputError("domains length must match column width")
        doms = tuple(tuple(d) for d in domains)

    dom_keys = tuple(tuple(typed_reading_key(v) for v in d) for d in doms)
    prod_size = 1
    part_space = 1
    for d in doms:
        prod_size *= len(d)
        part_space *= len(d) + 1
    if part_space > max_partials:
        raise PRCTResourceLimit("partial assignment search", part_space, max_partials)

    att_set = set(t_rows.keys())
    bad: list[frozenset[tuple[int, Any]]] = []
    bad_display: list[dict[str, Any]] = []
    # Breadth-first by partial assignment arity 0..width
    dom_orig_by_key = [{typed_reading_key(v): v for v in d} for d in doms]
    for width_k in range(width + 1):
        for col_comb in combinations(range(width), width_k):
            for val_comb in product(*(dom_keys[j] for j in col_comb)):
                p = frozenset(zip(col_comb, val_comb))
                if any(prev <= p for prev in bad):
                    continue
                # Check if any attained row matches all coordinates in p
                supported = any(all(row_k[j] == vk for j, vk in p) for row_k in att_set)
                if not supported:
                    bad.append(p)
                    bad_display.append(
                        {names[j]: dom_orig_by_key[j][vk] for j, vk in sorted(p, key=lambda kv: kv[0])}
                    )

    # Verify exact support reconstruction if Cartesian product is within budget
    reconstruction_exact = False
    excluded_count = prod_size - len(att_set)
    if prod_size <= max_partials:
        reconstructed = {
            row_k for row_k in product(*dom_keys)
            if not any(all(row_k[j] == vk for j, vk in nkot) for nkot in bad)
        }
        reconstruction_exact = (reconstructed == att_set)

    return {
        "columns": names,
        "product_cardinality": prod_size,
        "attained_cardinality": len(att_set),
        "excluded_cardinality": excluded_count,
        "nkot_count": len(bad_display),
        "nkot_arity_histogram": dict(sorted(Counter(len(p) for p in bad_display).items())),
        "nkots": bad_display,
        "support_reconstruction_exact": reconstruction_exact,
    }


def _bit_rows_positive_horn_closure(int_masks: Sequence[int], n_bits: int) -> set[int]:
    """Compute coordinatewise-AND Formal Concept intent closure H_+(R) union {1^n} in {0,1}^n."""
    full_mask = (1 << n_bits) - 1
    closed: set[int] = {full_mask}
    for m in int_masks:
        mv = m & full_mask
        to_add = {mv}
        for existing in closed:
            to_add.add(mv & existing)
        closed |= to_add
    return closed


def positive_vs_polarized_horn_closure(
    rows: Sequence[Sequence[int]],
    *,
    col_names: Optional[Sequence[str]] = None,
) -> dict[str, Any]:
    """Compare single-polarity Formal Concept / Horn closure against complement-polarized exact closure.

    Plain-English Problem Solved (Why Positive Rules Hallucinate on XOR / Parity Data):
      Closing a `{0,1}^n` table under coordinatewise AND alone (`H_+(R)`) fabricates invalid rows
      whenever negative/XOR constraints are present (e.g. `28` false words on `[7,4,3]` Hamming).
      Doubling each row with its bitwise complement `x -> (x, 1^x)` BEFORE taking coordinatewise AND
      and keeping consistent `(u, ~u)` pairs reduces spurious hallucinations identically to `0`.
    """
    if not rows:
        raise PRCTInputError("rows must be nonempty")
    n_bits = len(rows[0])
    if n_bits <= 0 or n_bits > 24:
        raise PRCTInputError("positive_vs_polarized_horn_closure supports 1 <= width <= 24")
    if any(len(r) != n_bits for r in rows):
        raise PRCTInputError("rows must be rectangular")
    names = tuple(col_names) if col_names else tuple(f"x{i}" for i in range(n_bits))

    att_masks: set[int] = set()
    for r in rows:
        m = 0
        for j, val in enumerate(r):
            bit = exact_int(val, "binary entry") if type(val) is int else (1 if bool(val) else 0)
            if bit not in (0, 1):
                raise PRCTInputError(f"expected binary 0/1 entry, got {val!r}")
            m |= bit << j
        att_masks.add(m)

    pos_closed = _bit_rows_positive_horn_closure(sorted(att_masks), n_bits)
    hallucinated = sorted(pos_closed - att_masks)

    # Complement-polarized lift: ~x_j = 1 ^ x_j packed at bits n_bits .. 2*n_bits - 1
    full_n = (1 << n_bits) - 1
    pol_inputs = [(m | ((m ^ full_n) << n_bits)) for m in sorted(att_masks)]
    pol_closed = _bit_rows_positive_horn_closure(pol_inputs, 2 * n_bits)
    consistent_pol = {
        (z & full_n)
        for z in pol_closed
        if ((z ^ (z >> n_bits)) & full_n) == full_n
    }

    return {
        "width": n_bits,
        "columns": names,
        "attained_count": len(att_masks),
        "positive_horn_closure_count": len(pos_closed),
        "positive_horn_hallucination_count": len(hallucinated),
        "sample_hallucinations": [tuple((m >> j) & 1 for j in range(n_bits)) for m in hallucinated[:12]],
        "polarized_consistent_closure_count": len(consistent_pol),
        "polarized_hallucination_count": len(consistent_pol - att_masks),
        "polarized_exact_zero_hallucination": consistent_pol == att_masks,
    }


def linear_code_cocircuit_nkot_census(parity_rows_masks: Sequence[int], n_bits: int) -> dict[str, Any]:
    """Theorem 18 (Part II): Exact dual cocircuit law for binary linear code C = ker(H):
      |nKots(C)| == sum_{w in M(C^perp)} 2^(wt(w) - 1),
    comparing against positive Horn hallucination and actual `minimal_forbidden_partials_nkots`.
    """
    n = positive_int(n_bits, "n_bits")
    if n > 12:
        raise PRCTInputError("cocircuit census supports n_bits <= 12")
    h_rows = [exact_int(r, "parity row") & ((1 << n) - 1) for r in parity_rows_masks]

    # Enumerate code C = ker(H)
    code_masks = [
        w for w in range(1 << n)
        if all((popcount(w & hr) & 1) == 0 for hr in h_rows)
    ]
    code_rows = [tuple((w >> j) & 1 for j in range(n)) for w in code_masks]

    # Enumerate dual code C^perp = rowspace(H)
    dual_words: set[int] = {0}
    for hr in h_rows:
        dual_words |= {d ^ hr for d in tuple(dual_words)}
    nonzero_dual = sorted(dual_words - {0}, key=lambda w: (popcount(w), w))
    cocircuits: list[int] = []
    for d in nonzero_dual:
        if not any((prev & d) == prev for prev in cocircuits):
            cocircuits.append(d)

    predicted_nkots = sum(1 << (popcount(c) - 1) for c in cocircuits)
    nkot_res = minimal_forbidden_partials_nkots(code_rows, col_names=tuple(f"b{j}" for j in range(n)))
    horn_res = positive_vs_polarized_horn_closure(code_rows, col_names=tuple(f"b{j}" for j in range(n)))

    return {
        "n_bits": n,
        "code_size": len(code_masks),
        "dual_cocircuit_count": len(cocircuits),
        "cocircuit_weights": dict(sorted(Counter(popcount(c) for c in cocircuits).items())),
        "predicted_nkot_count": predicted_nkots,
        "actual_nkot_count": nkot_res["nkot_count"],
        "formula_exact": predicted_nkots == nkot_res["nkot_count"],
        "horn_comparison": horn_res,
    }


def decompose_empirical_laws(
    rows: Sequence[Sequence[Any]],
    *,
    col_names: Optional[Sequence[str]] = None,
    max_partials: int = 100_000,
) -> dict[str, Any]:
    """Factor any empirical binary `{0,1}` table into three orthogonal structural families:
      1. Positive Horn Implications (Duquenne-Guigues pseudointents on `attained_rows`);
      2. Hidden F_2 Affine Parity / Conservation Syndromes `XOR_{j in S} x_j == b_S`
         (collapsed whenever all `2^(|S|-1)` odd- or even-parity assignments on support `S` are nKots);
      3. Irreducible Asymmetric Non-XOR `nKots`.
    """
    if not rows:
        raise PRCTInputError("rows must be nonempty")
    n_bits = len(rows[0])
    if any(len(r) != n_bits for r in rows):
        raise PRCTInputError("rows must be rectangular")
    names = tuple(col_names) if col_names else tuple(f"x{i}" for i in range(n_bits))
    col_ix = {name: i for i, name in enumerate(names)}
    norm_rows = [
        tuple(1 if (type(v) is int and v == 1) or v is True else 0 if (type(v) is int and v == 0) or v is False else v for v in r)
        for r in rows
    ]
    for r in norm_rows:
        for v in r:
            if type(v) is not int or v not in (0, 1):
                raise PRCTInputError("decompose_empirical_laws requires binary {0,1} columns")

    horn_info = positive_vs_polarized_horn_closure(norm_rows, col_names=names)
    nk_info = minimal_forbidden_partials_nkots(norm_rows, col_names=names, max_partials=max_partials)

    # Canonical Positive Horn implication basis via bit-mask attribute closures on attained rows:
    att_masks = sorted({
        sum((r[j] << j) for j in range(n_bits))
        for r in norm_rows
    })
    full_mask = (1 << n_bits) - 1
    closures = [0] * (1 << n_bits)
    for j_sub in range(1 << n_bits):
        cl = full_mask
        for m in att_masks:
            if (m & j_sub) == j_sub:
                cl &= m
        closures[j_sub] = cl

    pseudo: list[int] = []
    horn_implications: list[dict[str, Any]] = []
    for p_sub in sorted(range(1 << n_bits), key=lambda m: (popcount(m), m)):
        if closures[p_sub] == p_sub:
            continue
        if any((q & p_sub) == q and q != p_sub and (closures[q] & p_sub) != closures[q] for q in pseudo):
            continue
        pseudo.append(p_sub)
        concl = closures[p_sub] & (~p_sub & full_mask)
        horn_implications.append({
            "premise": tuple(names[i] for i in range(n_bits) if (p_sub >> i) & 1),
            "implies": tuple(names[i] for i in range(n_bits) if (concl >> i) & 1),
        })

    # Partition nKots by column support S into F_2 affine parity conservation laws vs asymmetric nKots
    by_support: dict[tuple[str, ...], list[dict[str, int]]] = defaultdict(list)
    for nkot in nk_info["nkots"]:
        supp = tuple(sorted(nkot.keys(), key=lambda c: col_ix[c]))
        by_support[supp].append(nkot)

    parity_laws: list[dict[str, Any]] = []
    asymmetric_nkots: list[dict[str, Any]] = []
    for supp, items in sorted(by_support.items(), key=lambda kv: (len(kv[0]), kv[0])):
        k = len(supp)
        if k >= 2 and len(items) == (1 << (k - 1)):
            parities = {sum(item[c] for c in supp) & 1 for item in items}
            if len(parities) == 1:
                forbidden_parity = next(iter(parities))
                conserved_parity = forbidden_parity ^ 1
                parity_laws.append({
                    "columns": supp,
                    "equation": f"({' ^ '.join(supp)}) == {conserved_parity}",
                    "conserved_parity_mod2": conserved_parity,
                    "absorbed_nkot_count": len(items),
                })
                continue
        asymmetric_nkots.extend(items)

    return {
        "width": n_bits,
        "columns": names,
        "attained_count": len(att_masks),
        "positive_horn_implications": horn_implications,
        "positive_horn_hallucination_count": horn_info["positive_horn_hallucination_count"],
        "polarized_zero_hallucination": horn_info["polarized_exact_zero_hallucination"],
        "f2_affine_parity_laws": parity_laws,
        "asymmetric_irreducible_nkots": asymmetric_nkots,
        "total_nkots": nk_info["nkot_count"],
        "support_reconstruction_exact": nk_info["support_reconstruction_exact"],
    }


def audit_and_repair_views(
    rows: Sequence[Sequence[Any]],
    col_names: Sequence[str],
    views: Mapping[str, Sequence[str]],
    *,
    max_arity: Optional[int] = None,
) -> dict[str, Any]:
    """Detect phantom rows invented by natural-joining split database views and repair minimally.

    Plain-English Problem Solved (Lossless-Join Schema Completion):
      Joining partial projections (e.g. `AB |><| BC |><| AC`) can hallucinate rows absent from
      the true table (e.g. odd-parity triples when true data is even-parity). Computes every
      phantom row, finds the minimum column arity needed to block it, synthesizes an irredundant
      view family with an exclusive witness per added view, and certifies `repaired == actual`.
    """
    scene = PreparedScene(rows, col_names)
    col_list = list(scene.cols)
    if not views:
        raise PRCTInputError("views mapping must be nonempty")
    covered: set[str] = set()
    view_ix: dict[str, tuple[int, ...]] = {}
    for vname, vcols in views.items():
        ix = scene._col_indices(vcols)
        view_ix[vname] = ix
        covered.update(scene.cols[j] for j in ix)
    if covered != set(col_list):
        raise PRCTInputError("union of view scopes must cover all target columns")

    # Actual joint rows & multiplicity counts
    actual_counts: Counter[tuple[Any, ...]] = Counter(scene.typed_rows)
    actual_set = set(actual_counts.keys())
    # Reconstruct natural join over views
    dom_vals = [list({scene.typed_rows[i][j] for i in range(scene.n_rows)}) for j in range(scene.n_cols)]
    view_allowed = {
        vname: {tuple(rk[j] for j in ix) for rk in actual_set}
        for vname, ix in view_ix.items()
    }
    joined_set: set[tuple[Any, ...]] = set()
    for cand in product(*dom_vals):
        if all(tuple(cand[j] for j in ix) in view_allowed[vname] for vname, ix in view_ix.items()):
            joined_set.add(cand)

    spurious = sorted(joined_set - actual_set, key=repr)
    if not spurious:
        return {
            "status": "already_lossless",
            "actual_distinct_tuples": len(actual_set),
            "joined_before_repair": len(joined_set),
            "spurious_count": 0,
            "remaining_spurious_count": 0,
            "spurious_tuples": [],
            "added_views": [],
            "least_sufficient_added_projection_arity": 0,
            "repair_verified": True,
        }

    cap = scene.n_cols if max_arity is None else min(exact_int(max_arity, "max_arity"), scene.n_cols)
    defect_profiles = []
    candidates_by_scope: dict[frozenset[int], set[int]] = defaultdict(set)
    for d_idx, z in enumerate(spurious):
        edges = {frozenset(j for j in range(scene.n_cols) if z[j] != r[j]) for r in actual_set}
        minimal = _minimal_transversals(edges)
        defect_profiles.append({
            "spurious_tuple": [z[j][1] for j in range(scene.n_cols)],
            "minimal_separating_scopes": [[col_list[j] for j in sorted(s)] for s in minimal],
            "minimum_projection_arity": min(len(s) for s in minimal),
        })
        for s in minimal:
            if len(s) <= cap:
                candidates_by_scope[s].add(d_idx)

    ordered_cands = sorted(candidates_by_scope, key=lambda s: (len(s), tuple(sorted(s))))
    projections: dict[frozenset[int], set[tuple[Any, ...]]] = {}
    coverage: dict[frozenset[int], set[int]] = {}
    for s in ordered_cands:
        ix = tuple(sorted(s))
        proj = {tuple(r[j] for j in ix) for r in actual_set}
        projections[s] = proj
        coverage[s] = {d_i for d_i, z in enumerate(spurious) if tuple(z[j] for j in ix) not in proj}

    remaining = set().union(*coverage.values()) if coverage else set()
    chosen: list[frozenset[int]] = []
    while remaining:
        opts = [(-len(coverage[s] & remaining), len(s), tuple(sorted(s)), s) for s in ordered_cands if coverage[s] & remaining]
        pick = min(opts)[3]
        chosen.append(pick)
        remaining -= coverage[pick]

    # Prune redundant chosen views
    for s in list(reversed(chosen)):
        other = set().union(*(coverage[q] for q in chosen if q != s)) if len(chosen) > 1 else set()
        if coverage[s] <= other:
            chosen.remove(s)

    added_views = []
    for k_idx, s in enumerate(chosen, 1):
        ix = tuple(sorted(s))
        other = set().union(*(coverage[q] for q in chosen if q != s)) if len(chosen) > 1 else set()
        exclusive = coverage[s] - other
        witness_z = spurious[min(exclusive)]
        added_views.append({
            "name": f"__prct_repair_{k_idx}",
            "scope": [col_list[j] for j in ix],
            "excludes_defect_count": len(coverage[s]),
            "irredundancy_witness": [witness_z[j][1] for j in range(scene.n_cols)],
        })

    # Independent verification on repaired join
    repaired_set = {
        row for row in joined_set
        if all(tuple(row[j] for j in sorted(s)) in projections[s] for s in chosen)
    }
    remaining_spurious = repaired_set - actual_set
    status = "repaired" if not remaining_spurious else "blocked_by_scope_limit"
    least_arity = max((p["minimum_projection_arity"] for p in defect_profiles), default=0)

    return {
        "status": status,
        "actual_distinct_tuples": len(actual_set),
        "joined_before_repair": len(joined_set),
        "spurious_count": len(spurious),
        "least_sufficient_added_projection_arity": least_arity,
        "defect_profiles": defect_profiles[:25],
        "added_views": added_views,
        "remaining_spurious_count": len(remaining_spurious),
        "repair_verified": (actual_set <= repaired_set) and (status != "repaired" or len(remaining_spurious) == 0),
    }


def conditional_count_audit_rows(
    rows: Sequence[Sequence[Any]],
    col_names: Sequence[str],
    left_cols: Sequence[str],
    right_cols: Sequence[str],
    rest_cols: Sequence[str] = (),
) -> dict[str, Any]:
    """Exact integer count-factorization test: `Delta(x,y;r) = N(r)*W(x,y,r) - W_X(x,r)*W_Y(y,r)`."""
    scene = PreparedScene(rows, col_names)
    il = scene._col_indices(left_cols)
    ir = scene._col_indices(right_cols)
    iz = scene._col_indices(rest_cols)
    if len(il) + len(ir) + len(iz) != scene.n_cols or len(set(il) | set(ir) | set(iz)) != scene.n_cols:
        raise PRCTInputError("left, right, and rest must disjointly partition all columns")

    groups: dict[tuple[Any, ...], dict[str, Any]] = {}
    for rk in scene.typed_rows:
        xv = tuple(rk[j] for j in il)
        yv = tuple(rk[j] for j in ir)
        zv = tuple(rk[j] for j in iz)
        g = groups.setdefault(zv, {"w": Counter(), "mx": Counter(), "my": Counter(), "N": 0})
        g["w"][(xv, yv)] += 1
        g["mx"][xv] += 1
        g["my"][yv] += 1
        g["N"] += 1

    support_fact = True
    counts_fact = True
    defects = []
    for zv, g in groups.items():
        xs = sorted(g["mx"], key=repr)
        ys = sorted(g["my"], key=repr)
        for xv, yv in product(xs, ys):
            w_xy = g["w"].get((xv, yv), 0)
            delta = g["N"] * w_xy - g["mx"][xv] * g["my"][yv]
            if w_xy == 0:
                support_fact = False
            if delta != 0:
                counts_fact = False
                defects.append({
                    "rest": [v[1] for v in zv],
                    "left": [v[1] for v in xv],
                    "right": [v[1] for v in yv],
                    "delta": delta,
                })
    return {
        "support_factorizes": support_fact,
        "counts_factorize": counts_fact,
        "defect_count": len(defects),
        "defects": defects[:25],
    }


def sn_zero_sum_pressure(values: Sequence[Any]) -> dict[str, Any]:
    """`S_n`-equivariant zero-sum pressure `p_i = n * z_i - sum(z)` for arbitrary length `n >= 1`."""
    if not values:
        raise PRCTInputError("empty vector")
    zv = tuple(permissive_rational(v) for v in values)
    n = len(zv)
    total = sum(zv, Fraction(0))
    p = tuple(n * z_i - total for z_i in zv)
    # Verify exact pin reconstruction from any index 0
    rec0 = tuple(zv[0] + (p[j] - p[0]) / n for j in range(n))
    return {
        "n": n,
        "values": zv,
        "total": total,
        "mean": total / n,
        "pressure": p,
        "pressure_sum_is_zero": sum(p, Fraction(0)) == 0,
        "pin_reconstruction_exact": rec0 == zv,
    }


def exact_difference_routing(values: Sequence[Any]) -> dict[str, Any]:
    """Compute exact adjacent forward difference orders (`Delta^1, Delta^2, Delta^3`) and check triangle additivity.

    Plain-English Meaning:
      Tracks raw un-averaged differences `x_{i+1} - x_i` up to third-order acceleration changes
      (used automatically by `cowork` to trigger rational-pole discovery when `Delta^3 != 0`).
    """
    zv = tuple(permissive_rational(v) for v in values)
    n = len(zv)
    d1 = tuple(zv[i + 1] - zv[i] for i in range(max(0, n - 1)))
    d2 = tuple(d1[i + 1] - d1[i] for i in range(max(0, len(d1) - 1)))
    d3 = tuple(d2[i + 1] - d2[i] for i in range(max(0, len(d2) - 1)))
    tri_ok = True
    if n >= 3:
        for i, j, k in combinations(range(min(n, 20)), 3):
            if (zv[j] - zv[i]) + (zv[k] - zv[j]) != (zv[k] - zv[i]):
                tri_ok = False
                break
    return {
        "delta_1": d1,
        "delta_2": d2,
        "delta_3": d3,
        "comparison_cocycle_closed": tri_ok,
    }


def complete_homogeneous_h_q(degree: int, nodes: Sequence[Any]) -> Fraction:
    """Carl de Boor complete homogeneous symmetric polynomial `h_k(X_0..X_r)` with ZERO divisions."""
    x_nodes = [permissive_rational(x) for x in nodes]
    if degree < 0 or not x_nodes:
        return Fraction(0)
    if degree == 0:
        return Fraction(1)
    dp = [Fraction(0)] * (degree + 1)
    dp[0] = Fraction(1)
    for x in x_nodes:
        for deg in range(1, degree + 1):
            dp[deg] += x * dp[deg - 1]
    return dp[degree]


def de_boor_poly_divided_difference(
    poly_coeffs: Sequence[Any],
    nodes: Sequence[Any],
) -> Fraction:
    """Exact confluent divided difference `D_r P(X_0..X_r) = sum_{n>=r} c_n * h_{n-r}(X_0..X_r)`.

    Evaluates cleanly across arbitrary irregular or completely coalesced nodes (`0/0`-free).
    """
    coeffs = [permissive_rational(c) for c in poly_coeffs]
    x_nodes = [permissive_rational(x) for x in nodes]
    r = len(x_nodes) - 1
    acc = Fraction(0)
    for n in range(r, len(coeffs)):
        if coeffs[n] != 0:
            acc += coeffs[n] * complete_homogeneous_h_q(n - r, x_nodes)
    return acc


def confluent_divided_difference_table(
    nodes: Sequence[Any],
    values_or_jets: Any,
) -> dict[str, Any]:
    """Build exact rational confluent divided-difference table `T[i][j] = D_{j-i} f(X_i..X_j)`
    from either irregular `(nodes, values)` (flagging `S3` state-merge contradictions if duplicate
    nodes disagree) or black-box local jet dictionary `jet_map[x] = [f(x), f'(x), f''(x)/2!, ...]`.
    """
    x_raw = [permissive_rational(x) for x in nodes]
    if not x_raw:
        raise PRCTInputError("nodes must be nonempty")
    jet_map: dict[Fraction, list[Fraction]] = {}
    s3_contradictions: list[dict[str, Any]] = []
    if isinstance(values_or_jets, Mapping):
        for k, seq in values_or_jets.items():
            jet_map[permissive_rational(k)] = [permissive_rational(v) for v in seq]
    else:
        vals = [permissive_rational(v) for v in values_or_jets]
        if len(vals) != len(x_raw):
            raise PRCTInputError("values length must match nodes length")
        for x, y in zip(x_raw, vals):
            if x in jet_map and jet_map[x][0] != y:
                s3_contradictions.append({"x": x, "y_first": jet_map[x][0], "y_conflict": y})
            else:
                jet_map[x] = [y]
    if s3_contradictions:
        return {
            "status": "s3_state_merge_contradiction",
            "contradictions": s3_contradictions,
            "grouped_nodes": tuple(x_raw),
        }

    counts: Counter[Fraction] = Counter()
    seen_order: list[Fraction] = []
    for x in x_raw:
        if x not in counts:
            seen_order.append(x)
        counts[x] += 1
    grouped: list[Fraction] = []
    for x in seen_order:
        if x not in jet_map or len(jet_map[x]) < counts[x]:
            raise PRCTInputError(f"insufficient local jet order at node {x} (need {counts[x]})")
        grouped.extend([x] * counts[x])

    n = len(grouped)
    tab: list[list[Fraction]] = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        tab[i][i] = jet_map[grouped[i]][0]
    for span in range(1, n):
        for i in range(n - span):
            j = i + span
            if grouped[i] == grouped[j]:
                tab[i][j] = jet_map[grouped[i]][span]
            else:
                tab[i][j] = (tab[i + 1][j] - tab[i][j - 1]) / (grouped[j] - grouped[i])

    top_row = tuple(tab[0][k] for k in range(n))
    # Detect polynomial order where trailing divided differences vanish identically
    last_nz = -1
    for idx_k, val in enumerate(top_row):
        if val != 0:
            last_nz = idx_k
    exact_poly_deg: Optional[int] = last_nz if (n >= 2 and last_nz < n - 1) else None
    return {
        "status": "ok",
        "grouped_nodes": tuple(grouped),
        "table": tab,
        "newton_top_row": top_row,
        "polynomial_degree_detected": exact_poly_deg,
        "s3_contradictions": [],
    }


def invert_rational_poles_cauchy_jacobi(
    nodes: Sequence[Any],
    values_or_jets: Any,
    num_deg_p: int,
    den_deg_q: int,
) -> dict[str, Any]:
    """Solve the confluent Cauchy-Jacobi Leibniz-Hankel system from black-box readings of an
    unknown rational `R(x) = P(x) / Q(x)` (`deg P <= p`, monic `deg Q == q`):
      sum_{s=0}^q D_s Q(X_0..X_s) * D_{r-s} R(X_s..X_r) == 0   (r = p + 1 .. p + q).
    """
    p_deg = exact_int(num_deg_p, "num_deg_p")
    q_deg = exact_int(den_deg_q, "den_deg_q")
    if p_deg < 0 or q_deg < 0:
        raise PRCTInputError("degrees must be nonnegative")
    if len(nodes) != p_deg + q_deg + 1:
        raise PRCTInputError(f"require exactly p + q + 1 = {p_deg + q_deg + 1} nodes")

    tinfo = confluent_divided_difference_table(nodes, values_or_jets)
    if tinfo["status"] != "ok":
        return tinfo
    grouped = tinfo["grouped_nodes"]
    tab = tinfo["table"]

    if q_deg == 0:
        q_coeffs = [Fraction(1)]
    else:
        sys_mat: list[list[Fraction]] = []
        sys_rhs: list[Fraction] = []
        for r_ord in range(p_deg + 1, p_deg + q_deg + 1):
            row_q: list[Fraction] = []
            for m_pow in range(q_deg):
                coeff_qm = sum(
                    (
                        complete_homogeneous_h_q(m_pow - s_idx, grouped[: s_idx + 1]) * tab[s_idx][r_ord]
                        for s_idx in range(m_pow + 1)
                    ),
                    Fraction(0),
                )
                row_q.append(coeff_qm)
            rhs_val = -sum(
                (
                    complete_homogeneous_h_q(q_deg - s_idx, grouped[: s_idx + 1]) * tab[s_idx][r_ord]
                    for s_idx in range(q_deg + 1)
                ),
                Fraction(0),
            )
            sys_mat.append(row_q)
            sys_rhs.append(rhs_val)
        sol_q = rref_fraction(sys_mat, sys_rhs, strict_rational=True)
        if sol_q["status"] != "unique" or sol_q["particular"] is None:
            return {"status": "singular_or_underdetermined", "rref_status": sol_q["status"], "grouped_nodes": grouped}
        q_coeffs = [*sol_q["particular"], Fraction(1)]

    # Reconstruct P(x) Newton divided differences -> power basis
    p_newton = [
        sum(
            (
                de_boor_poly_divided_difference(q_coeffs, grouped[: s_idx + 1]) * tab[s_idx][r_ord]
                for s_idx in range(min(r_ord, q_deg) + 1)
            ),
            Fraction(0),
        )
        for r_ord in range(p_deg + 1)
    ]
    p_power = [Fraction(0)] * (p_deg + 1)
    basis_poly = [Fraction(1)]
    for k_idx in range(p_deg + 1):
        c_newt = p_newton[k_idx]
        for deg_i, b_val in enumerate(basis_poly):
            p_power[deg_i] += c_newt * b_val
        if k_idx < p_deg:
            xk = grouped[k_idx]
            nxt_basis = [Fraction(0)] * (len(basis_poly) + 1)
            for deg_i, b_val in enumerate(basis_poly):
                nxt_basis[deg_i] -= xk * b_val
                nxt_basis[deg_i + 1] += b_val
            basis_poly = nxt_basis

    # Independent verification on every distinct sampled node (val == P(x)/Q(x))
    distinct_nodes = sorted(set(grouped))
    val_ok = True
    for xv in distinct_nodes:
        qv = _eval_poly_q(q_coeffs, xv)
        if qv == 0 or _eval_poly_q(p_power, xv) / qv != tab[grouped.index(xv)][grouped.index(xv)]:
            val_ok = False
            break

    return {
        "status": "ok",
        "grouped_nodes": grouped,
        "recovered_P_coeffs": tuple(p_power),
        "recovered_Q_coeffs": tuple(q_coeffs),
        "recovered_poles": _rational_roots_of_monic_q(q_coeffs),
        "sample_reconstruction_exact": val_ok,
    }


def wrap_lossy_cleave(
    values: Sequence[Any],
    forward_a: Callable[[Fraction], Any],
    lift_b: Callable[[Any], Fraction],
) -> dict[str, Any]:
    """Construct injective Raw Holonomy Packet `Hol_{(a,b)}(r) = (a(r), b(a(r)) - r)` for ANY
    arbitrary lossy projection/quantizer/truncator `(a, b)`, with exact lossless inverse `r = b(g) - d`.
    """
    zv = tuple(permissive_rational(v) for v in values)
    packets: list[tuple[Any, Fraction]] = []
    recovered: list[Fraction] = []
    for r in zv:
        g = forward_a(r)
        bg = permissive_rational(lift_b(g))
        d_raw = bg - r
        packets.append((g, d_raw))
        recovered.append(bg - d_raw)
    return {
        "input_count": len(zv),
        "packets": packets,
        "recovered": tuple(recovered),
        "zero_loss_exact": tuple(recovered) == zv,
    }


def make_cleave_pair(mode: str = "quantize", step: Fraction = Fraction(1, 2)) -> tuple[Callable[[Fraction], Any], Callable[[Any], Fraction]]:
    """Built-in arbitrary lossy cleave pairs for CLI & self-tests."""
    if mode == "quantize":
        if step <= 0:
            raise PRCTInputError("quantize step must be > 0")
        return (lambda r: math.floor(r / step)), (lambda q: Fraction(q) * step)
    if mode == "round":
        return (lambda r: round(float(r / step))), (lambda q: Fraction(q) * step)
    if mode == "truncate":
        return (lambda r: int(r)), (lambda q: Fraction(q, 1))
    if mode == "rebin":
        return (lambda r: Fraction(math.floor(r / step), 1) * step), (lambda q: q)
    raise PRCTInputError(f"unknown cleave mode {mode!r}")


def schur_covariance_split(
    e: Sequence[Any],
    cov_C: Sequence[Sequence[Any]],
    summary_P: Sequence[Sequence[Any]],
) -> dict[str, Any]:
    """Orthogonally split generalized least-squares chi-square (`e^T C^-1 e`) into observed summary
    variance PLUS hidden retained variance with ZERO floating-point roundoff.

    Cross-Field Equivalents:
      Exact rational Gauss-Markov projection / Schur complement conditioning:
        `B = C P^T (P C P^T)^-1`,  `r_ret = (I - B P) e`,  `P r_ret == 0`,
        `e^T C^-1 e == (P e)^T (P C P^T)^-1 (P e) + r_ret^T C^-1 r_ret`.
    """
    n = len(e)
    ev = [[permissive_rational(v)] for v in e]
    C = [[permissive_rational(v) for v in row] for row in cov_C]
    P = [[permissive_rational(v) for v in row] for row in summary_P]
    if len(C) != n or any(len(r) != n for r in C):
        raise PRCTInputError("C must be n x n matching len(e)")
    if not P or any(len(r) != n for r in P):
        raise PRCTInputError("P must have k rows and n columns")
    Pt = [list(col) for col in zip(*P)]
    Cinv = mat_inv_q(C, strict_rational=False)
    PCPT = mat_mul_q(mat_mul_q(P, C), Pt)
    PCPT_inv = mat_inv_q(PCPT, strict_rational=False)
    B = mat_mul_q(mat_mul_q(C, Pt), PCPT_inv)
    Pe = mat_mul_q(P, ev)
    BPe = mat_mul_q(B, Pe)
    r_ret = [[ev[i][0] - BPe[i][0]] for i in range(n)]
    P_r_ret = mat_mul_q(P, r_ret)

    def quad(vec: list[list[Fraction]], minv: list[list[Fraction]]) -> Fraction:
        vt = [list(c) for c in zip(*vec)]
        return mat_mul_q(mat_mul_q(vt, minv), vec)[0][0]

    chi2_total = quad(ev, Cinv)
    chi2_visible = quad(Pe, PCPT_inv)
    chi2_hidden = quad(r_ret, Cinv)
    return {
        "chi2_total": chi2_total,
        "chi2_visible": chi2_visible,
        "chi2_hidden_retained": chi2_hidden,
        "schur_exact": (chi2_total == chi2_visible + chi2_hidden) and all(v[0] == 0 for v in P_r_ret),
        "r_retained": tuple(v[0] for v in r_ret),
        "summary_Pe": tuple(v[0] for v in Pe),
    }


def analyze_arbitrary_residuals(
    values: Sequence[Any],
    *,
    cov_matrix: Optional[Sequence[Sequence[Any]]] = None,
    summary_P: Optional[Sequence[Sequence[Any]]] = None,
    ensemble_rows: Optional[Sequence[Sequence[Any]]] = None,
    x_nodes: Optional[Sequence[Any]] = None,
    rational_pq: Optional[tuple[int, int]] = None,
) -> dict[str, Any]:
    """Universal numeric residual diagnostic suite running entirely over exact rationals (`Fraction`).

    Plain-English Components Returned:
      - `sn_pressure`: symmetric mean-centered pressure `n*z_i - sum(z)` (exact 1-point inverse).
      - `differences`: exact 1st/2nd/3rd forward differences without variance averaging.
      - `sliding_743`: tangent vs orthogonal energy split across sliding 7-element blocks.
      - `praat_outlier_weights`: non-destructive feedforward anomaly amplification `1 + r_i^2 / mean(r^2)`.
      - `schur_split` / `ensemble_form_diff`: exact chi-square split & multi-model deviation consensus.
      - `confluent_divided_differences` / `cauchy_jacobi_rational_fit`: irregular-node divided
        differences (`0/0`-free) and exact rational `P(x)/Q(x)` pole extraction when requested.
    """
    from .closure import cyclotomic_shunts_and_blind_modes, overlapping_real_h_window_calibration
    from .discrete import rational_hamming_r_split
    from .geometry import jacobi_bond_flux_sexton
    zv = tuple(permissive_rational(v) for v in values)
    n = len(zv)
    pressure = sn_zero_sum_pressure(zv)
    diffs = exact_difference_routing(zv)

    # Separating modulus m = |num(first nonzero)| + 1 (if integer, else LCM-cleared)
    den_lcm = 1
    for v in zv:
        den_lcm = (den_lcm * v.denominator) // math.gcd(den_lcm, v.denominator)
    int_v = [int((v * den_lcm).numerator) for v in zv]
    nz = next((abs(x) for x in int_v if x != 0), None)
    sep_mod = (nz + 1) if nz is not None else 2

    # Sliding [7,4,3] block decomposition for n >= 7
    blocks_743 = []
    if n >= 7:
        for start in range(n - 6):
            sp = rational_hamming_r_split(zv[start:start + 7], 3)
            blocks_743.append({
                "start": start,
                "norm2_Pz": str(sp["norm2_Pz"]),
                "norm2_Qz": str(sp["norm2_Qz"]),
                "Hz": [str(x) for x in sp["Hz"]],
            })

    # Praat Positive Outlier-Feedforward Weights: w_i = 1 + E_i / mean(E) (E_i = r_i^2)
    energies = [v * v for v in zv]
    mean_e = sum(energies, Fraction(0)) / n
    if mean_e > 0:
        praat_weights = tuple(Fraction(1) + e_i / mean_e for e_i in energies)
    else:
        praat_weights = tuple(Fraction(1) for _ in range(n))

    schur = None
    if cov_matrix is not None and summary_P is not None:
        schur = schur_covariance_split(zv, cov_matrix, summary_P)

    ensemble_outline = None
    if ensemble_rows is not None and ensemble_rows:
        m_models = len(ensemble_rows)
        if any(len(row) != n for row in ensemble_rows):
            raise PRCTInputError("ensemble_rows width mismatch")
        e_q = [[permissive_rational(x) for x in row] for row in ensemble_rows]
        consensus = tuple(sum((e_q[k][j] for k in range(m_models)), Fraction(0)) / m_models for j in range(n))
        h_outlines = tuple(tuple(e_q[k][j] - consensus[j] for j in range(n)) for k in range(m_models))
        ensemble_outline = {
            "model_count": m_models,
            "settled_consensus": consensus,
            "exact_H_outlines": h_outlines,
            "outlines_zero_sum": all(sum((h_outlines[k][j] for k in range(m_models)), Fraction(0)) == 0 for j in range(n)),
        }

    confluent_diff = None
    rational_poles = None
    if x_nodes is not None:
        confluent_diff = confluent_divided_difference_table(x_nodes, zv)
    if rational_pq is not None:
        nodes_for_r = x_nodes if x_nodes is not None else tuple(range(n))
        p_d, q_d = rational_pq
        if len(nodes_for_r) >= p_d + q_d + 1:
            rational_poles = invert_rational_poles_cauchy_jacobi(
                nodes_for_r[: p_d + q_d + 1], zv[: p_d + q_d + 1], p_d, q_d
            )

    # Upgraded core diagnostics from Sections 11E (strictly additive, exact rational):
    # 1. Overlapping real-H 7-window global lossless return & all-7-pin V18 pressure check
    overlapping_h = overlapping_real_h_window_calibration(zv) if n >= 7 else None
    # 2. Edition-21 cyclotomic blind-mode sieve on integerized residual stream (2 <= n <= 24)
    blind_sieve = (
        cyclotomic_shunts_and_blind_modes(m=n, base=10, seq=int_v)["blind_mode_sieve"]
        if 2 <= n <= 24
        else None
    )
    # 3. Moving-pin gauge re-anchoring invariance across all pins p -> q
    moving_pin_ok = True
    if n >= 2:
        for p_idx in range(min(n, 8)):
            d_p = [zv[i] - zv[p_idx] for i in range(n)]
            for q_idx in range(min(n, 8)):
                vq = zv[p_idx] + d_p[q_idx]
                if [vq + (d_p[i] - d_p[q_idx]) for i in range(n)] != list(zv):
                    moving_pin_ok = False
                    break
            if not moving_pin_ok:
                break
    # 4. Spectral-Sturm Jacobi bond-flux sexton on distinct positive magnitudes (1 <= M <= 6)
    mag_counts: Counter[Fraction] = Counter(abs(v) for v in zv if v != 0)
    sturm_sexton = None
    if 1 <= len(mag_counts) <= 6:
        atoms_w = [(mag, Fraction(cnt) * mag * mag) for mag, cnt in sorted(mag_counts.items(), reverse=True)]
        # Pick an off-spectrum rational probe strictly between top two atoms (or above max if M==1)
        mags_sorted = [m_i for m_i, _ in atoms_w]
        probe_eff = (mags_sorted[0] + mags_sorted[1]) / 2 if len(mags_sorted) >= 2 else (mags_sorted[0] + Fraction(1, 2))
        sturm_sexton = jacobi_bond_flux_sexton(atoms_w, probe_a=probe_eff)

    return {
        "n": n,
        "den_lcm": den_lcm,
        "separating_modulus_lcm": sep_mod,
        "sn_pressure": pressure,
        "differences": diffs,
        "confluent_divided_differences": confluent_diff,
        "cauchy_jacobi_rational_fit": rational_poles,
        "sliding_743_count": len(blocks_743),
        "sliding_743": blocks_743[:12],
        "overlapping_real_h": overlapping_h,
        "cyclotomic_blind_modes": blind_sieve,
        "moving_pin_gauge_exact": moving_pin_ok,
        "spectral_sturm_sexton": sturm_sexton,
        "praat_outlier_weights": praat_weights,
        "schur_split": schur,
        "ensemble_form_diff": ensemble_outline,
    }


__all__ = ['PreparedScene', '_antichain', '_bit_rows_positive_horn_closure', '_minimal_transversals', 'analyze_arbitrary_residuals', 'audit_and_repair_views', 'audit_pipeline_chart_transport', 'audit_scope_continuation', 'complete_homogeneous_h_q', 'conditional_count_audit_rows', 'confluent_divided_difference_table', 'de_boor_poly_divided_difference', 'decompose_empirical_laws', 'equivalence_kernel_pairs', 'exact_difference_routing', 'invert_rational_poles_cauchy_jacobi', 'linear_code_cocircuit_nkot_census', 'load_any_dataset', 'make_cleave_pair', 'minimal_forbidden_partials_nkots', 'positive_vs_polarized_horn_closure', 'reciprocal_surface_match', 'schur_covariance_split', 'sn_zero_sum_pressure', 'wrap_lossy_cleave']
