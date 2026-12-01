# Architecture of `relative_perspectives` (THE ONE)

`relative_perspectives` reorganizes the original single-file 20,368-line script into a modular, zero-dependency Python 3.9+ standard-library package whose subsystems communicate through one shared exact integer/rational ($\mathbb{Z}/\mathbb{Q}$) calculus.

---

## Package Layout

```text
relative-perspectives/
├── README.md                          # Accessible landing page & quickstart
├── ARCHITECTURE.md                    # This module & dataflow map
├── LICENSE                            # Apache-2.0
├── pyproject.toml                     # Zero-dependency packaging (`rp`, `prct` scripts)
├── PRCT_TOOL_a1.py                    # 155-line backward-compatible shim (the original's 91 names; 108 in all)
├── collatz_operators_dissolved.py     # Standalone zero-SymPy Collatz operator verifier
├── relative_perspectives/
│   ├── __init__.py                    # Unified public API + 4-Face submodules + THE ONE
│   ├── __main__.py                    # `python3 -m relative_perspectives` entrypoint
│   ├── _core.py                       # Shared Z/Q linear algebra, cyclotomic polynomials, catalogs, require()
│   ├── discrete.py                    # Face II: binary/ternary codes, horizon decimation, Collatz carrier math
│   ├── tables.py                      # Face I: relational scenes, excluded combinations, view-join repair, cleaves
│   ├── geometry.py                    # Face III: flat-view stretch/curl, Hodge graphs, Jacobi-Thiele spectral poles
│   ├── closure.py                     # Face IV: sequential defect composition, calibration duality, anti-topography gate
│   ├── silicon.py                     # number-format, storage & bounded-context engines built on Faces I–IV
│   ├── one.py                         # Unified facade (`ObservationPacket`, `PRCTCarrier`, `PRCTSwissMultitool`, `PRCTWhole`, `analyze`, `showcase`)
│   ├── verify.py                      # Non-strippable 74-suite verifier (40,935 checks, identical under `-O`)
│   └── cli.py                         # Unified 26-command CLI (`analyze`, `silicon`, `showcase` + all 23 legacy commands)
├── examples/
│   └── the_one_walkthrough.py         # Runnable end-to-end showcase across all 8 unified modalities
├── tests/
│   └── test_prct.py                   # Standard-library `unittest` regression suite
└── docs/
    ├── SPECIFICATION.md               # Formal Four-Face specification & 18 structural safeguards
    ├── PROOFS_AND_PLAYBOOKS.md        # Complete inline proofs for Theorems I–IV + 11 playbooks
    └── COLLATZ_OPERATORS_DISSOLVED.md # Modular-complement operator placement verifier guide
```

---

## How the Pieces Operate as ONE

Every subsystem shares **three universal invariants** instead of inventing domain-local heuristics:

### 1. Lossless Observation-Lift-Remainder Packet (`ObservationPacket`)

Every reading splits an underlying situation ($w$, `whole`) into an observed projection ($q$, `view_for`), a baseline section lift ($s$, `lift_aft`), and an exact un-erased remainder ($r$, `residual_un`):

- **Ordered / Metric Carriers (`CarrierKind.ORDERED`):** Additive conservation `view_for + lift_aft + residual_un == whole`.
- **Parity / Linear-Check Carriers (`CarrierKind.PARITY`):** Field / bitwise conservation `view_for ^ lift_aft ^ residual_un == whole`.
- **Coupled Mixed Carriers (`CarrierKind.MIXED`):** Explicit hybrid persistence with exact double-entry verification (`packet.verify_double_entry()`).

Four persistence states track whether a split closes cleanly:

| State | Meaning | Action |
| :--- | :--- | :--- |
| `Persistence.CLOSED` | Remainder resolves completely to zero residual defect. | Lock invariant and emit exact certificate. |
| `Persistence.REPAIRABLE` | Fault lies strictly inside unique decoding / minimal-cut radius. | Reconstruct exact state with zero $L^2$ smear. |
| `Persistence.DISPLACEABLE` | Single view has a blind ideal or carrier cliff, resolvable via a transverse pass. | Cross-recruit orthogonal view (`Wind13`, sheared base, alternate tree). |
| `Persistence.INCOMPATIBLE` | Left-null or parity obstruction fails compatibility check (`rref` certificate, or a nibble pattern the RS decoder flags). | Reject with the minimal failing witness. (Beyond a code's radius some errors decode to another codeword; no decoder can flag those.) |

### 2. Four Self-Reproducing Mathematical Faces

```text
          Face I (tables.py)
       Scenes, Tables & Exclusions
          /       |        \
         /        |         \
Face II       THE ONE       Face III
(discrete.py) (one.py)   (geometry.py)
Codes &         |         Continuum, Meshes
Horizons        |         & Spectral Poles
         \      |        /
          Face IV (closure.py)
     Defects & Anti-Topography Gate
```

No single representation acts as a fixed mathematical parent:

- **Face I (`tables.py`)** derives implications directly from excluded joint tuples without positive-closure hallucinations (`28 -> 0`), preserves occurrence multiplicity (`PreparedScene`), repairs phantom natural joins (`audit_and_repair_views`), and wraps lossy quantizers into lossless holonomy pairs (`wrap_lossy_cleave`).
- **Face II (`discrete.py`)** realizes tight parity packing (`[7,4,3]`, `[8,4,4]`, `[24,12,8]`, `[4,2,3]`, `CRT(8,9)=72`), `1.000x` $O(1)$ stream journaling (`epoch_inverse_844_encode`), signed-zero separation (`+0 != -0` via `rx_eac_n`), horizon decimation (`diamorph_horizon_hinge`), modular null lifts, and zero-`sympy` modular-complement Collatz operator placement (`dissolve_collatz_operators`).
- **Face III (`geometry.py`)** separates flat cyclic floor shifts ($\sum_h \Gamma_m = 0$) from genuine curvature (`purify_direct_contacts_and_non_curvature`), isolates network faults with zero smear (`sparse_cographic_fault_decode`), enforces metric edge bounds beside zero-curl cycles, unblinds periodic convolutions via $O(m)$ base shear (`invert_base_shear_eq75`), reconstructs exact rational spectral poles (`jacobi_bond_flux_sexton` $\leftrightarrow$ `thiele_rational_aha`), and decomposes flat-view distortion into stretch, curl, and orientation (`analyze_flat_view_stretch`).
- **Face IV (`closure.py`)** composes partial right-inverse defects ($E_k \cdots E_1$), calibrates double annihilators (`calibration_not_not_and_period_six_bridge`), runs hardware unit-impulse bit profiling (`type_free_bilinear_trace_calibration`), and enforces `check_topography_necessity` — rejecting gratuitous added models when exclusions + whole input already fix the positive form.

### 3. Hardware & Bounded-Context Engines (`silicon.py`) Bridging Theory to Silicon

Built directly on top of Faces I–IV using integer/`Fraction` exact arithmetic:

| Engine | Core Structural Principle | Measured Advantage / Separation |
| :--- | :--- | :--- |
| **`audit_carrier_bias` & `Wind13Codec`** | Keeps an unordered parity carrier (`[7,4,3]` nearest-codeword snapping) off an ordered magnitude carrier (BF16). | Snapping a BF16 high byte (sign and exponent bits) moves the value by a relative `2^128 - 1` at worst on the sample; the exponent-preserving `Wind13` lattice stays within `1/17`. |
| **`GF16ZeroByteECC`** | Reed–Solomon `RS(15, 11)` over $\mathrm{GF}(16)$, distance `5`. | Corrects all `225` single-nibble and all `23,625` double-nibble errors (exhaustive, suite 69); beyond that most triple errors are flagged and about `29%` decode to another codeword. Storing the parity in unused exponent bits (no extra bytes) is the author's layout note; this module does not implement it. |
| **`GapNotSpaceCodec`** | Encodes strictly increasing integer offsets as consecutive gaps $y_{i+1} - y_i - 1 \ge 0$. | Exact anchor + excluded-void bookkeeping; catches unsorted/duplicate failing twins at encode time. |
| **`ExactDotF40`** | Exact rational dot product paired with signed tail trit $t \in \{-1, 0, +1\}$. | Preserves exact sign across fixed-point truncation seams; provides sound certified early-exit pruning against residual envelopes. |
| **`MersenneTessLocalizer`** | Associative polynomial hashing modulo $M_{61} = 2^{61} - 1$. | Given the clean copy, range bisection returns the changed byte positions (`tamper_indices`); a hash collision (about `len/2^61` per comparison) could hide one. |
| **`BoundedContextEngine`** | Four hand-chosen illustrations, one per Face, of a finite-context attention pipeline (not benchmarks). | (I) Ambient-mode contrast lifts `0 -> 2` needle separation past attention hubs (`contrast_hub_score=0`); (II) `1.000x` lossless KV paging via `EpochInverse`; (III) `WAY`-RoPE parity chirality `chi` separates mirrored query/key phase (`14` vs `48` twin); (IV) Exact rational mean-shift eviction $D_j = \frac{b_j}{B - b_j}(\mu - V_j)$ identifies redundant slots while preserving rare tokens. |

---

## Single Front Door: `analyze()` and `showcase()`

Instead of searching across module internals, call `relative_perspectives.analyze(payload)` on an object (bytes, BF16 integers, nibbles, rational vectors, equations, edge graphs, relational tables, timing streams, or `"collatz"` / `BoundedContextEngine` specs) to get automatic routing across Faces I–IV and a verified `ObservationPacket`, or run `relative_perspectives.showcase()` (or `python3 -B -O -m relative_perspectives showcase --summary`) to verify every silicon, algebraic, and Collatz invariant end-to-end.
