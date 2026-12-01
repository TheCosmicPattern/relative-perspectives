# Relative Perspectives (`THE ONE`)

**A zero-dependency Python 3.9+ standard-library toolkit unifying four exact $\mathbb{Z}/\mathbb{Q}$ mathematical Faces with a set of number-format, storage and bounded-context engines in a single composable system.**

The algebra runs over exact integers and rationals (`int` and `fractions.Fraction`; the six places that use floating point, and how decimal inputs are converted, are named in [`docs/SPECIFICATION.md`](docs/SPECIFICATION.md) §7), the self-test passes identically under `python3 -B` and `python3 -B -O` (`74` suites, `40,935` non-strippable checks), and every subsystem is connected through **one unified packet law**:

> **Whole = Observed View + Baseline Lift + Un-Erased Remainder** (the remainder is defined as what the view and lift leave, so the balance is bookkeeping; what each engine adds is that remainder made explicit and its persistence state)  
> Ordered/metric carriers balance additively (`FOR + AFT + UN == WHOLE`), parity/check carriers balance over $\mathbb{F}_2$ (`FOR ^ AFT ^ UN == WHOLE`); every verification suite except the two illustration suites (`72`, `74`) pairs a passing witness with a failing twin.

---

## 30-Second Start

Run directly with zero installation or pip-install editable (`pip install -e .` for `rp` / `prct`):

```bash
# 1. Run the unified THE ONE showcase across all 8 modalities
python3 -B -O -m relative_perspectives showcase --summary

# 2. Interactive walkthrough printing concrete outputs across all engines
python3 -B -O examples/the_one_walkthrough.py

# 3. Verify all 74 suites (40,935 checks) under stripped -O mode
python3 -B -O -m relative_perspectives self-test --summary

# 4. Run the standalone unit test suite
python3 -B -O -m unittest discover -s tests -v
```

### Python Quickstart (`import relative_perspectives as rp`)

```python
from fractions import Fraction
import relative_perspectives as rp

# Unified front door: auto-routes ANY input across Faces I-IV and emits a verified ObservationPacket
res = rp.analyze("collatz")
assert res["packet"]["double_entry_verified"]
assert res["persistence"] == rp.Persistence.CLOSED

# Anti-Topography Gate: dissuade gratuitous models when exclusions + whole already close the form
gate = rp.check_topography("network", {
    "num_vertices": 4,
    "edges": [(0, 1, 3), (0, 2, 7), (0, 3, 10), (1, 2, 4), (1, 3, 7), (2, 3, 8)],
    "max_faults": 1,
})
assert gate["verdict"] == "DISSUADE_ADDED_TOPOGRAPHY"

# Hardware carrier-bias audit & exponent-preserving Wind13 vs. unweighted [7,4,3] snap
bias = rp.audit_carrier_bias()
assert bias["max_wind13_rel_error"] <= Fraction(1, 17)

# Reed-Solomon RS(15,11) over GF(16): any two corrupted nibbles are corrected
cw = list(rp.GF16ZeroByteECC.encode_11_into_15_nibbles([1, 4, 9, 2, 15, 7, 0, 12, 5, 11, 3]))
cw[1] ^= 0x3
cw[14] ^= 0xD
assert rp.GF16ZeroByteECC.decode_15(cw)["status"] == "CORRECTED_2"

# Four hand-chosen illustrations of the bounded-context findings (one per Face)
assert rp.BoundedContextEngine.audit_end_to_end()["all_exact"]
```

---

## Why This Workspace Works as ONE

Instead of separate disconnected scripts for tables, error-correcting codes, network tomography, spectral continued fractions, number-format and bounded-context engines, and $3x+q$ arithmetic, one architecture connects them all:

| Layer | Module | Role in the Unified System |
| :--- | :--- | :--- |
| **Unified Facade** | [`relative_perspectives/one.py`](relative_perspectives/one.py) | `analyze()`, `showcase()`, `ObservationPacket` (`FOR/AFT/UN`), `PRCTCarrier`, `PRCTSwissMultitool` (`21` zero-silo blades), and `PRCTWhole.unfold`. |
| **Silicon & Context Engines** | [`relative_perspectives/silicon.py`](relative_perspectives/silicon.py) | `audit_carrier_bias` / `Wind13Codec`, `GF16ZeroByteECC` (RS(15,11)), `GapNotSpaceCodec`, `ExactDotF40` (tail trit + early exit), `MersenneTessLocalizer` ($2^{61}-1$), and the `BoundedContextEngine` illustrations. |
| **Face I — Relational** | [`relative_perspectives/tables.py`](relative_perspectives/tables.py) | Scene-free partition kernels, minimal forbidden combinations, zero-hallucination complement closure (`28 -> 0`), view-join repair, and injective quantizer cleaves. |
| **Face II — Discrete** | [`relative_perspectives/discrete.py`](relative_perspectives/discrete.py) | `[7,4,3]`/`[8,4,4]`/`[24,12,8]`/`[4,2,3]`/`CRT(8,9)=72` codes, `1.000x` $O(1)$ `EpochInverse` streams, signed-zero horizons (`+0 != -0`), modular lifts, and zero-`sympy` `dissolve_collatz_operators()`. |
| **Face III — Continuum** | [`relative_perspectives/geometry.py`](relative_perspectives/geometry.py) | Flat Delta-Cancellation ($\sum \Gamma_m = 0$), zero-smear cographic cut fault recovery + edge bounds, $O(m)$ base-sheared tomography, Jacobi-Thiele rational poles, and flat-view stretch/curl. |
| **Face IV — Closure** | [`relative_perspectives/closure.py`](relative_perspectives/closure.py) | Sequential defect composition ($E_k \cdots E_1$), double-annihilator calibration, type-free unit-impulse profiling, and the Anti-Topography Gate (`check_topography`). |
| **Shared Exact Core** | [`relative_perspectives/_core.py`](relative_perspectives/_core.py) | Exact RREF with incompatibility certificates, Bareiss determinants, cyclotomic polynomials in $\mathbb{Z}[X]$, non-strippable `require()`, catalogs, and `47`-entry cross-field glossary. |
| **Verification & CLI** | [`relative_perspectives/verify.py`](relative_perspectives/verify.py), [`cli.py`](relative_perspectives/cli.py) | `74` non-strippable suites (`40,935` checks; all but the illustration suites `72` and `74` pair a witness with a failing twin) and `26` CLI commands supporting `--summary`. |

---

## Navigation & Guides

| Document / Entrypoint | Purpose |
| :--- | :--- |
| [`ARCHITECTURE.md`](ARCHITECTURE.md) | Clean module map, `ObservationPacket` laws, Four-Face diagram, and the silicon engine table. |
| [`examples/the_one_walkthrough.py`](examples/the_one_walkthrough.py) | Self-contained runnable showcase printing concrete numerical results for every engine. |
| [`docs/SPECIFICATION.md`](docs/SPECIFICATION.md) | Complete formal mathematical specification: universal cross-field vocabulary, Theorem 0, Four Faces, and 18 safeguards. |
| [`docs/PROOFS_AND_PLAYBOOKS.md`](docs/PROOFS_AND_PLAYBOOKS.md) | Inline proofs ($\blacksquare$) with failing twins, 21-blade reference, 11 worked playbooks, and CLI manual. |
| [`docs/COLLATZ_OPERATORS_DISSOLVED.md`](docs/COLLATZ_OPERATORS_DISSOLVED.md) | Zero-dependency modular-complement operator placement verifier ([`collatz_operators_dissolved.py`](collatz_operators_dissolved.py)). |
| [`PRCT_TOOL_a1.py`](PRCT_TOOL_a1.py) | Backward-compatible shim: all 91 names the 2026-11-26 tool exported (108 in all) and its CLI. The original single file is the first commit of this repository's history. |
| [`tests/test_prct.py`](tests/test_prct.py) | Standard-library `unittest` regression suite covering all 74 suites and ONE/silicon/Collatz APIs. |

---

## Direct CLI Reference (`--summary` for Readable Verdicts, Omit for JSON)

| Task | Command (`python3 -B -O -m relative_perspectives ...`) |
| :--- | :--- |
| Full ONE showcase | `showcase --summary` |
| Silicon & bounded-context engines | `silicon --summary` |
| Auto-analyze any input/payload | `analyze collatz --summary` · `analyze "x + 1/7*x = 19" --summary` |
| Anti-Topography Gate | `perspective --anti-topography --summary` |
| Full verification suite (`74` suites) | `self-test --summary` *(or `python3 -B PRCT_TOOL_a1.py self-test --summary`)* |
| Sparse network faults + edge bounds | `holonomy-mesh --edges '[[0,1,11],[1,2,-9],[0,2,2]]' --edge-bounds '1,1,2' --summary` |
| Split-view phantom-join repair | `repair-views joint.csv --views '{"AB":["a","b"],"BC":["b","c"]}' --summary` |
| Timing jitter & delayed control | `timing-jitter --ticks -5,98,195,402,495 --period 100 --jitter-bound 8 --delay-tau 4 --summary` |
| 47-entry cross-field glossary | `glossary --text` |

License: Apache-2.0.
