# Relative Perspectives (`a1`)

A standalone, zero-dependency Python 3.9+ exact integer/rational ($\mathbb{Z}/\mathbb{Q}$) library, CLI toolkit, and proof manual built around one generative discipline:

> **Anti-Topography Principle (Negative Rendition + Dispersed Whole):**
> Before introducing any added model, metric, smoothing kernel, approximation, or coordinate topography, test whether the positive structure is already determined by **its negative rendition** (exclusions, forbidden combinations, zero-check constraints, annihilators, seams) together with **dispersed input from the whole** (co-present views, full-graph chords, external rest $R$, full-period shifts). Whenever those two already close the positive form, adding topography is strictly dissuaded — because added topography injects smear, hallucinations, or bias. Only an explicit surviving obstruction warrants keeping anything further, and then strictly that minimal residual.

---

## Python Quickstart (`import relative_perspectives as rp`)

Install locally with `pip install -e .` (exposes `rp` and `prct` CLI commands), import directly from this directory, or copy [PRCT_TOOL_a1.py](PRCT_TOOL_a1.py) alone into any empty directory with zero dependencies:

```python
from fractions import Fraction
import relative_perspectives as rp

# Anti-Topography Gate: test whether Negative Rendition + Dispersed Whole already fixes the form
rp.check_topography("network", {
    "num_vertices": 4,
    "edges": [(0,1,3),(0,2,7),(0,3,10),(1,2,4),(1,3,7),(2,3,8)],  # +5 fault on (2,3)
    "max_faults": 1,
})  # -> DISSUADE_ADDED_TOPOGRAPHY: exact (0,3,7,10) vs. L^2 smoothing smear (0, 29/8, 51/8, 25/2)

# Failing twin: genuine rotational curl survives flat distance checks -> minimal residual only
rp.check_topography("jacobian", [[Fraction(3,5), Fraction(-4,5)], [Fraction(4,5), Fraction(3,5)]])
# -> MINIMAL_SURVIVING_RESIDUAL_ONLY (det_M=1, det_J=1, has_rotational_curl=True)

# Direct Face operations: phantom-join repair, 1.000x O(1) streams, edge bounds, seam & shear bridges
rp.tables.repair_views([(0,0,0),(0,1,1),(1,0,1),(1,1,0)], ["a","b","c"], {"ab":["a","b"],"bc":["b","c"]})
enc = rp.discrete.epoch_encode(b"exact stream")
assert rp.discrete.epoch_random_access(enc["encoded"], 6) == ord("s")
rp.geometry.solve_network(3, [(0,1,11),(1,2,-9),(0,2,2)], edge_bounds=[1,1,2])
rp.geometry.seam_discriminant(center_c=3, g_values=(2, 0, -2))
rp.geometry.shear_zero_gamma_bridge(m=6, b=2, h=1)

# Run all 66 exact Z/Q verification suites (each paired with a failing twin)
assert rp.verify_all()["status"] == "ALL_PASS"
```

---

## How Negative Rendition + Dispersed Whole Dissolves Added Topography

| Positive Structure Needed | What Standard Added Topography Injects | Negative Rendition + Dispersed Whole Replacement |
| :--- | :--- | :--- |
| **Exact table support & rules** | Positive-only conjunction closure invents `+28` unseen words on 7-bit codes (`+36` on 8-bit) and phantom rows on split joins. | Minimal forbidden tuples $N(\Omega)$ + complement pairing collapse hallucinations `28 -> 0` and repair phantom joins with `0` leftovers. |
| **Node potentials under sparse edge faults** | Least-squares $L^2$ smoothing smears a single `+5` fault across healthy nodes `(0, 29/8, 51/8, 25/2)`. | Zero-cycle checks + dispersed cut connectivity ($\lambda(G)$) recover exact `(0, 3, 7, 10)` (`0` smear), while edge bounds catch clock bias under zero curl. |
| **Periodic counts & discrete staircases** | Treating floor stairs as inline curvature yields spurious sum `= m`; non-multiple shifts inject pointwise carries. | Full-period shift cancels flatly ($\sum \Gamma_m = 0$) and multiple shear ($b' = b + mh$) vanishes pointwise ($\Gamma_m \equiv 0$), recovering exact linear differences with zero matrix inversion. |
| **Neighbor-gap evolution & meeting seam** | Dropping external rest $R$ misses meeting times by `17–28%` and mispredicts opening/closing on `3/11` pairs. | Boundary zeros ($v = F''/F'$) + dispersed rest $R$ give exact $e = 2gR = 1 - \frac{\Delta}{4}(v_b - v_a)$ without listing external roots; on squared probes $u = t^2$, denominator discriminant $\operatorname{disc}_u = 16 c^2 g$ matches $\operatorname{sgn}(\det H_M^{(u)})$ and sheds degree by `1` at $g = 0$. |
| **Flat-view distortion & orientation** | Metric stretch $M = g^{-1} J^T J$ alone is blind to pure rotations ($M = I_2$) and reflections. | Pairing $M$ with skew curl $W = gJ - J^T g$ and $\det J$ satisfies $\operatorname{tr}(J)^2 + \det(W) = \operatorname{tr}(M) + 2\det(J)$ over $\mathbb{Q}$ with zero square roots. |
| **Genuine non-flat obstruction (Failing Twin)** | Blindly forcing flatness hides real 3D loop turns ($H_c \neq I_3$) or curved acceleration ($K[v,v] \neq 0$). | The Anti-Topography Gate returns `MINIMAL_SURVIVING_RESIDUAL_ONLY`, retaining strictly the minimal non-vanishing defect. |

---

## Direct CLI Guide (`--summary` for Terminal Verdicts, Omit for Full JSON)

| Practical Problem | Command (`python3 -B PRCT_TOOL_a1.py ... --summary`) | Exact $\mathbb{Z}/\mathbb{Q}$ Output |
| :--- | :--- | :--- |
| **Run the Anti-Topography Gate (5 dissuasion witnesses + genuine-obstruction failing twin)** | `perspective --anti-topography --summary` | Proves `DISSUADE_ADDED_TOPOGRAPHY` on tables (`+28` hall), networks (`L^2` smear), shears (`+12` carries), roots, and seam degree drop, vs. `MINIMAL_SURVIVING_RESIDUAL_ONLY` on genuine curl. |
| **Isolate sparse network faults with `0` smear, or catch clock biases hidden under zero loop curl** | `holonomy-mesh --edges '[[0,1,11],[1,2,-9],[0,2,2]]' --edge-bounds '1,1,2' --summary` *(or `--locate-faults`)* | Flags `cycle_consistent_but_metric_impossible=True` (`2` bound violations); recovers sparse faults with $2w < \lambda(G)$ identically. |
| **Audit split database joins for phantom rows, or plan minimal diagnostic probes on a CSV/JSON table** | `repair-views joint.csv --views '{"AB":["a","b"],"BC":["b","c"],"AC":["a","c"]}' --summary` · `synthesize-scene data.csv --target y --nkots --summary` | Lists every phantom row + irredundant repair views with exclusive witnesses; computes minimal hitting probes and forbidden tuples. |
| **Invert rational/homographic curves (root + pole + asymptote) or unblind singular periodic histograms ($b \mid m$)** | `aha "(3*x + 2)/(2*x - 5) = 25/4" --summary` · `cyclotomic-shear --m 6 --b 2 --shear-bridge --summary` | Recovers exact root `7/2`, pole `5/2`, asymptote `3/2` in 3 trials; verifies pointwise $\Gamma_m \equiv 0$ base shear. |
| **Separate arrival jitter from drift, lock 8-lane cycle slips, or stabilize delayed feedback without overshoot** | `timing-jitter --ticks -5,98,195,402,495 --period 100 --jitter-bound 8 --delay-tau 4 --lag-and-chiral --summary` | Separates out-of-order swaps ($\Delta t_k < 0$), bounded jitter `[-2J, +2J]`, and full-turn slips; contracts lag-4 loop from `540` to `< 1/2` with `0` overshoot. |
| **Compute flat-view stretch+curl, blind rings, moving anchors, equipoise ($e = 2gR$), Hankel, seam $\operatorname{disc}_u$, or shear bridge** | `perspective --stretch-j '[["3/5","-4/5"],["4/5","3/5"]]' --seam-center 3 --seam-g 2,0,-2 --shear-bridge 6:2:1 --summary` | Classifies `pure_rotation_isometry`, verifies $\operatorname{disc}_u = 16 c^2 g$ (`+288, 0, -288`) & pointwise $\Gamma_m = 0$. |
| **Pack `1.000x` $O(1)$ random-access streams, decode Golay `[24,12,8]` / `CRT(8,9) = 72`, or repair a broken camera ($K \ge 4$)** | `automaton-4096 --audit-all --summary` · `vision --x 27 --y -5 --fault-cam 2 --fault-delta 5/3 --summary` | Decodes any byte $b_t$ from `(Y_{t-1}, Y_t)` at `1.000x` size; corrects 3-bit Golay errors; repairs single broken camera with `0` smear and collapses ghosts ($U: 2 \to 0$). |

---

## Package Structure

| Path | Purpose |
| :--- | :--- |
| [RELATIVE_PERSPECTIVES_a1.md](RELATIVE_PERSPECTIVES_a1.md) | **Mathematical Specification:** Anti-Topography Principle, shared-language definitions (*Scene, Tableau, Legend, Allocation, Separation Profile, Seam & Horizon, Implicative Complement*), cross-paradigm residual simplification table, Theorem 0, six exact algorithms, the Four Self-Reproducing Faces, and 18 structural safeguards. |
| [PRCT_GUIDE_a1.md](PRCT_GUIDE_a1.md) | **Complete Proofs & Practitioner's Handbook:** Four worked arithmetic walkthroughs, **complete inline proofs ($\blacksquare$) and failing twins for all 39 unified theorems across the Four Faces**, the 21-blade engine map, 10 pen-and-paper + CLI playbooks, and the full 23-command reference. |
| [PRCT_TOOL_a1.py](PRCT_TOOL_a1.py) | **Standalone Exact $\mathbb{Z}/\mathbb{Q}$ Engine:** Single-file Python 3.9+ standard-library implementation with curated `__all__`, `66` verification suites (each paired with a failing twin), `21` composable blades, `47`-entry cross-field glossary, and `23` CLI commands supporting `--summary`. |
| `relative_perspectives/` + [pyproject.toml](pyproject.toml) | **Parsimonious Python Facade:** Lean Four-Face front door centered on `check_topography` + `unfold` + `verify_all` plus installable `rp` / `prct` console scripts, keeping `PRCT_TOOL_a1.py` independently runnable in any empty directory. |

---

## Verification & Exploration

Requires Python 3.9+ standard library only (runs identically under `python3 -O` in an empty directory):

```bash
python3 -B PRCT_TOOL_a1.py self-test --summary
python3 -B PRCT_TOOL_a1.py perspective --anti-topography --summary
python3 -B PRCT_TOOL_a1.py reveal data.json --summary
python3 -B PRCT_TOOL_a1.py cowork data.csv --target outcome --summary
python3 -B PRCT_TOOL_a1.py glossary --text
```

License: Apache-2.0.
