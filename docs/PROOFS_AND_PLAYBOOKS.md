# PRCT Complete Proofs & Practitioner's Handbook

This handbook is a complete, self-contained mathematical proof reference and operational manual for **Relative Perspectives (`THE ONE`)** and its exact integer/rational ($\mathbb{Z}/\mathbb{Q}$) library [`relative_perspectives/`](../relative_perspectives/__init__.py) (also runnable via the backward-compatible [`PRCT_TOOL_a1.py`](../PRCT_TOOL_a1.py) shim). For the concise architectural specification and cross-field vocabulary, see [SPECIFICATION.md](SPECIFICATION.md) and [`ARCHITECTURE.md`](../ARCHITECTURE.md).

Every theorem in Parts II–V is organized under the **Four Self-Reproducing Faces** (no single mathematical parent), carries a **complete inline proof** ($\blacksquare$), names an explicit **failing twin** proving the theorem separates true from false, and points directly to its executable verification suite in [`relative_perspectives/verify.py`](../relative_perspectives/verify.py) (`74` suites — covering all `66` core PRCT theorems plus `8` unified ONE / silicon / bounded-context / Collatz suites).

---

## Part I — First Principles With Four Worked Arithmetic Walkthroughs

Before any formal theorem, four 30-second pen-and-paper calculations demonstrate the entire core method:

### Walkthrough 1 — Quotient + Remainder & Lossless Defect Pairs
Whenever a measurement $x$ is divided by a step or period $P > 0$, Euclidean division yields $x = qP + r$ ($q = \lfloor x/P \rfloor$, $0 \le r < P$). More generally, pairing any lossy map $a : E \to Q$ with a reconstruction lift $b : Q \to E$ yields the unconditionally injective pair
$$\operatorname{Hol}_{(a,b)}(x) = \bigl(a(x),\; \delta_{\mathrm{raw}}(x)\bigr), \qquad \delta_{\mathrm{raw}}(x) := b(a(x)) - x.$$
- *Numbers:* Quantize $x = 11/5$ onto grid step $h = 1/3$ via $a(x) = \lfloor x/h \rfloor = \lfloor 33/5 \rfloor = 6$ and $b(q) = q h = 6/3 = 2$. Then $\delta_{\mathrm{raw}}(11/5) = 2 - 11/5 = -1/5$, and $b(6) - (-1/5) = 11/5$ recovers $x$ identically. Quantizing $x = -7/3$ gives $q = -7$, $\delta_{\mathrm{raw}} = 0$.

### Walkthrough 2 — Partition Before Metric & Non-XOR Disagreement Poset
Keep duplicate rows verbatim and begin from each column's equivalence kernel $\ker(c) = \{(\omega, \omega') : c(\omega) = c(\omega')\}$ before imposing numeric distances.
- *Numbers:* On the 3-row table $\Omega = \{(\texttt{a}, 0, 0), (\texttt{b}, 1, 0), (\texttt{c}, 0, 1)\}$ anchored at row $\texttt{a}$, the columns disagreeing with $\texttt{a}$ are:
  - $\Sigma_{\texttt{a}}(\texttt{a}) = \varnothing$, $\Sigma_{\texttt{a}}(\texttt{b}) = \{1\}$, $\Sigma_{\texttt{a}}(\texttt{c}) = \{2\}$.
  - Their symmetric difference $\{1\} \oplus \{2\} = \{1, 2\}$ **never occurs** — proving binary $\mathbb{F}_2$ linearity fails on general data.
  - Yet descending Möbius inversion $m(S) = Z(S) - \sum_{S \subsetneq T} m(T)$ on superset counts $Z(\{1,2\}) = 0$, $Z(\{1\}) = 1$, $Z(\{2\}) = 1$, $Z(\varnothing) = 3$ gives exact $m(\{1,2\}) = 0$, $m(\{1\}) = 1$, $m(\{2\}) = 1$, $m(\varnothing) = 1$, summing back to $Z(\varnothing) = 3$.

### Walkthrough 3 — Non-Inline Curvature (`Delta-Cancellation`) & Its Failing Twin
Discrete floor jumps look jagged inline, yet carry **zero curvature**. For modulus $m > 0$, shifted threshold $\Phi_m(w)(h) := \lfloor (w+h)/m \rfloor$, cyclic shift $\sigma_u(h) := (u+h) \bmod m$, and carry 2-cocycle $\kappa_m(x,y) := \lfloor (x+y)/m \rfloor - \lfloor x/m \rfloor - \lfloor y/m \rfloor \in \{0, 1\}$:
$$\Gamma_m(u, v, h) = \Phi_m(v)(h) - \Phi_m(v)(\sigma_u(h)) = \kappa_m(u, h) + \kappa_m(v, h) - \kappa_m(u+v, h) - \kappa_m(u, v), \qquad \sum_{h=0}^{m-1} \Gamma_m(u, v, h) = 0.$$
- *Numbers at $m = 3, u = 2, v = 5$:* $\kappa_3(2, 5) = \lfloor 7/3 \rfloor - \lfloor 2/3 \rfloor - \lfloor 5/3 \rfloor = 2 - 0 - 1 = 1$. Across $h \in \{0, 1, 2\}$:
  - $h = 0$: $\kappa_3(2,0) + \kappa_3(5,0) - \kappa_3(7,0) - 1 = 0 + 0 - 0 - 1 = -1$.
  - $h = 1$: $\kappa_3(2,1) + \kappa_3(5,1) - \kappa_3(7,1) - 1 = 1 + 1 - 0 - 1 = +1$.
  - $h = 2$: $\kappa_3(2,2) + \kappa_3(5,2) - \kappa_3(7,2) - 1 = 1 + 1 - 1 - 1 = 0$.
  - Total $\sum_{h=0}^2 \Gamma_3(2, 5, h) = -1 + 1 + 0 = 0$.
- *Failing twin:* Dropping the constant offset $-\kappa_3(2, 5) = -1$ gives $(0, 2, 1)$ with sum $3 = m \neq 0$, manufacturing spurious curvature out of a flat cyclic shift.

### Walkthrough 4 — Transverse Residual Recruitment (Theorem 0)
A single decimated view hides information inside a blind ideal; a transverse view recruits that discarded remainder without inverting a matrix.
- *Numbers at $m = 4, b = 2$:* Counting block-shifted floor sums $y_a = \sum_{r=0}^3 c_r \lfloor (b r + a)/4 \rfloor$ is blind to $\{0, 2, 2\}$ vs. $\{1, 2, 3\}$ because $b = 2 \mid 4$ makes $\Phi_2(z) = 1 + z$ divide the cyclic kernel polynomial. Taking one second pass at sheared base $b' = b + m h = 2 + 4(1) = 6$ and forming $S_a = (y'_a - y_a)/h$ recruits the exact dropped remainder, recovering every count $c_r$ in $O(m)$ arithmetic operations with zero matrix inversion.

---

## Part II — Face I: Complete Proofs for Multi-View Relational Scenes, Tableaus & Allocations

### Theorem I.1 — Situated Availability, Fiber Preservation, Antitone Duality & Guarded Target Certainty
**Statement.** Let $K$ be a nonempty finite set of complete occurrences (retaining multiplicity), $J$ a set of views $q_j : K \twoheadrightarrow I_j$, $\operatorname{Eq}(f) := \{(\omega, \omega') \in K^2 : f(\omega) = f(\omega')\}$, and $E_L := \bigcap_{j \in L} \operatorname{Eq}(q_j)$ for $L \subseteq J$.
1. Target $t : K \to I_t$ factors uniquely through $\pi_L(\omega) = (q_j(\omega))_{j\in L}$ ($t = \bar{t} \circ \pi_L$) iff $E_L \subseteq \operatorname{Eq}(t)$.
2. If $E_p = E_q$ via $q = b \circ p$, then complete occurrence fibers match identically: $\{\omega \in K : p(\omega) = y\} = \{\omega \in K : q(\omega) = b(y)\}$.
3. On a surviving slice $F = \{\omega \in \operatorname{dom}_{\mathrm{eq}}(L \cup \{t\}) : \pi_L(\omega) = y_L\}$ with a **closed, finite equating target image $I_{t,\mathrm{eq}}$**, target certainty ($t(\omega) = w^*$ for all $\omega \in F$) holds iff $\lvert \{t(\omega) : \omega \in F\} \rvert = 1$ (equivalently excluded count $E_t = \lvert I_{t,\mathrm{eq}} \rvert - 1$), even when $\lvert F \rvert > 1$ (exact target certainty despite unresolved source ties).

**Proof.**
1. *($\Rightarrow$)* If $t = \bar{t} \circ \pi_L$ and $(\omega, \omega') \in E_L$, then $\pi_L(\omega) = \pi_L(\omega')$, hence $t(\omega) = \bar{t}(\pi_L(\omega)) = t(\omega')$. *($\Leftarrow$)* Set $\bar{t}(y) := t(\omega)$ for any witness $\omega$ with $\pi_L(\omega) = y$; any second witness $\omega'$ satisfies $(\omega, \omega') \in E_L \subseteq \operatorname{Eq}(t)$, so $t(\omega) = t(\omega')$, making $\bar{t}$ unique and well-defined on $\pi_L(K)$.
2. Since $E_p = E_q$, $b$ is a bijection from $\pi_p(K)$ onto $\pi_q(K)$, so $b(p(\omega)) = b(y) \iff p(\omega) = y$, preserving every duplicate occurrence and exact multiplicity.
3. On the equating domain, excluding $\lvert I_{t,\mathrm{eq}} \rvert - 1$ target values leaves a unique value $w^* \in I_{t,\mathrm{eq}}$ on $F$ even when distinct $\omega_1 \neq \omega_2 \in F$ differ on non-$t$ coordinates ($\lvert F \rvert - 1 > 0$). Finally, $L \subseteq L' \Rightarrow E_{L'} \subseteq E_L$ yields the antitone Galois connection $(\mathcal{P}(J), \subseteq) \leftrightarrow (\operatorname{Eq}(K), \supseteq)$. $\blacksquare$

*Failing twin:* Including an out-of-domain tag (`VOID`) or one-sided bound (`AtLeast(k)`) inside $I_{t,\mathrm{eq}}$, or assuming uniqueness on an open domain, breaks $E_t = \lvert I_{t,\mathrm{eq}} \rvert - 1$. (*Verified:* `PreparedScene.query_implicative`, `mutual_availability_audit` — Suites `12, 13, 29`.)

---

### Theorem I.2 — Non-XOR Disagreement Poset, Descending Möbius Inversion & Cardinal Balance
**Statement.** Fix anchor $x \in K$ and retained views $P \subseteq J$. Define each occurrence's disagreement support $\Sigma_x(\omega) := \{j \in P : q_j(\omega) \neq q_j(x)\}$, cumulative superset mass $Z(S) := \lvert \{\omega \in K : S \subseteq \Sigma_x(\omega)\} \rvert$, and descending Möbius transform
$$m(S) := Z(S) - \sum_{S \subsetneq T \subseteq P} m(T).$$
Then $\Sigma_x(K)$ is not generally closed under symmetric difference $\oplus$, yet $Z(S) = \sum_{S \subseteq T} m(T)$ holds unconditionally on every typed dataset, and tie count $U = \lvert H_{\mathrm{ret}} \rvert - \lvert H_{\mathrm{full}} \rvert$ and excluded count $E = \lvert K \rvert - \lvert H_{\mathrm{ret}} \rvert$ obey $M = U + E$ ($\Delta E = -\Delta U$ upon adding any view).

**Proof.** On $\{(\texttt{a},0,0), (\texttt{b},1,0), (\texttt{c},0,1)\}$ anchored at $\texttt{a}$, attained supports are $\varnothing, \{1\}, \{2\}$ while $\{1\} \oplus \{2\} = \{1,2\}$ is unattained. Because $(2^P, \supseteq)$ is a finite poset, downward induction on $\lvert S \rvert$ from $\lvert P \rvert$ gives $Z(S) = m(S) + \sum_{S \subsetneq T} m(T)$. Since $H_{\mathrm{full}} \subseteq H_{\mathrm{ret}} \subseteq K$, disjoint union yields $\lvert K \rvert - \lvert H_{\mathrm{full}} \rvert = (\lvert H_{\mathrm{ret}} \rvert - \lvert H_{\mathrm{full}} \rvert) + (\lvert K \rvert - \lvert H_{\mathrm{ret}} \rvert) = U + E$; refining $H_{\mathrm{ret}}$ shifts occurrences strictly from $U$ to $E$, giving $\Delta E = -\Delta U$. $\blacksquare$

*Failing twin:* Assuming $\mathbb{F}_2$ XOR closure fails on the 3-row witness above. (*Verified:* `PreparedScene.scene_prct_relation` — Suite `12`.)

---

### Theorem I.3 — Injective Raw Cleave Holonomy & Exact Rational Schur $\chi^2$ Conservation
**Statement.**
1. For any map $a : E \to Q$ and lift $b : Q \to E$, the pair $\operatorname{Hol}_{(a,b)}(r) := (a(r),\, b(a(r)) - r)$ is unconditionally injective with exact inverse $r = b(\text{read}) - \text{draw}$.
2. Let $C \in \mathbb{Q}^{n \times n}$ be symmetric positive-definite and $P \in \mathbb{Q}^{k \times n}$ have full row rank $k$. Define $B := C P^T (P C P^T)^{-1} \in \mathbb{Q}^{n \times k}$. For every $e \in \mathbb{Q}^n$, setting $e_{\mathrm{vis}} := B(Pe)$ and $r_{\mathrm{ret}} := (I - BP)e$ satisfies $P r_{\mathrm{ret}} = 0$, $e_{\mathrm{vis}}^T C^{-1} r_{\mathrm{ret}} = 0$, and exact rational $\chi^2$ conservation:
   $$e^T C^{-1} e = (Pe)^T (P C P^T)^{-1} (Pe) + r_{\mathrm{ret}}^T C^{-1} r_{\mathrm{ret}}.$$

**Proof.**
1. Substituting $\text{read} = a(r)$ and $\text{draw} = b(a(r)) - r$ yields $b(\text{read}) - \text{draw} = b(a(r)) - (b(a(r)) - r) = r$ identically.
2. Compute $P B = (P C P^T)(P C P^T)^{-1} = I_k$, so $P r_{\mathrm{ret}} = P e - P B P e = 0$. Next, $e_{\mathrm{vis}}^T C^{-1} r_{\mathrm{ret}} = (Pe)^T (PCP^T)^{-1} P C C^{-1} r_{\mathrm{ret}} = (Pe)^T (PCP^T)^{-1} (P r_{\mathrm{ret}}) = 0$. Expanding $e = e_{\mathrm{vis}} + r_{\mathrm{ret}}$ inside $e^T C^{-1} e$ kills the cross term, leaving $e_{\mathrm{vis}}^T C^{-1} e_{\mathrm{vis}} + r_{\mathrm{ret}}^T C^{-1} r_{\mathrm{ret}} = (Pe)^T (PCP^T)^{-1} (Pe) + r_{\mathrm{ret}}^T C^{-1} r_{\mathrm{ret}}$. $\blacksquare$

*Failing twin:* Exporting $a(r) = 0$ as $r = 0$ drops $\delta_{\mathrm{raw}}(r)$ and destroys injectivity on every non-injective quantizer. (*Verified:* `wrap_lossy_cleave`, `schur_covariance_split` — Suite `18`.)

---

### Theorem I.4 — Metric-Free Reciprocal Kernel Theorem & Continuation Commutation
**Statement.** Let $f : K \to A$ and $g : K \to B$ be non-constant views on $K$. A unique bijection $b : f(K) \to g(K)$ satisfies $g = b \circ f$ iff $\ker(f) = \ker(g)$. Under transition maps $(T_A, T_B)$ acting on aligned occurrences, dynamics commute across the relabeling iff $b(T_A(f(\omega))) = T_B(b(f(\omega)))$ for all $\omega \in K$.

**Proof.** If $g = b \circ f$ for a bijection $b$, then $g(\omega) = g(\omega') \iff b(f(\omega)) = b(f(\omega')) \iff f(\omega) = f(\omega')$, so $\ker(f) = \ker(g)$. Conversely, if $\ker(f) = \ker(g)$, define $b(f(\omega)) := g(\omega)$; well-definedness follows from $\ker(f) \subseteq \ker(g)$, injectivity from $\ker(g) \subseteq \ker(f)$, and surjectivity from construction onto $g(K)$. Continuation defect $\delta(\omega) := \mathbf{1}[b(T_A(f(\omega))) \neq T_B(g(\omega))]$ vanishes identically iff the diagram commutes. $\blacksquare$

*Failing twin:* Allowing constant views ($\lvert\mathrm{im}\rvert = 1$) gives $\ker(f) = K^2 = \ker(g)$, falsely certifying an uninformative 1-point match. (*Verified:* `reciprocal_surface_match`, `audit_scope_continuation` — Suites `14, 28`.)

---

### Theorem I.5 — Minimal Forbidden Combinations, Irredundant View-Join Repair & Conditional Count Minors
**Statement.**
1. On a finite table $R \subseteq \prod_{j\in J} I_j$, the inclusion-minimal partial assignments $p \notin \pi_{\mathrm{dom}(p)}(R)$ (whose every proper sub-assignment is observed) form an antichain clutter certifying every structural zero.
2. Given views $\{V_k\}$ covering $J$, the natural join $J(R) := \bowtie_k \pi_{V_k}(R)$ satisfies $R \subseteq J(R)$; each phantom row $z \in J(R) \setminus R$ is blocked by adding view scope $W$ iff $W$ hits every disagreement set $\Delta(z, r) = \{j : z_j \neq r_j\}$ ($r \in R$). Selecting a minimal cover of $J(R) \setminus R$ from minimal transversals and pruning redundant scopes yields an irredundant repair where every added view carries at least one exclusive phantom witness, while lossless joins return `spurious_count == 0`, `remaining_spurious_count == 0`.
3. Two columns $X, Y$ are conditionally independent given stratum $Z = z$ iff every $2 \times 2$ minor of the stratum count matrix $M_z$ vanishes ($\det M_z|_{2\times 2} = 0$).

**Proof.**
1. By minimality, no minimal forbidden partial assignment strictly contains another, forming a Sperner antichain.
2. Every actual row $r \in R$ agrees with its own projections, so $R \subseteq J(R)$. A phantom row $z \notin R$ disagrees with every $r \in R$ on nonempty $\Delta(z, r)$; $\pi_W(z) \notin \pi_W(R) \iff \forall r \in R,\, W \cap \Delta(z, r) \neq \varnothing$, i.e., $W$ is a transversal of $\{\Delta(z, r)\}_{r\in R}$. Pruning any view whose covered phantom set is contained in the union of the remaining views guarantees each kept view owns an exclusive witness.
3. A nonnegative matrix has rank $\le 1$ (equivalently $M_{ij} = u_i v_j$, exact conditional independence) iff all $2 \times 2$ minors vanish. $\blacksquare$

*Failing twin:* Dropping the empty-spurious schema fields (`remaining_spurious_count`) crashes lossless tables; ignoring $2 \times 2$ minors misses conditional dependence. (*Verified:* `minimal_forbidden_partials_nkots`, `audit_and_repair_views`, `conditional_count_audit_rows` — Suites `15, 16`.)

---

### Theorem I.6 — Complement-Polarized Rule Closure & Reader-Graph Preservation
**Statement.**
1. On binary rows $A \subseteq \{0, 1\}^n$, closing $A$ under coordinatewise bitwise AND alone (positive Horn / formal concept closure) invents `28` non-codeword hallucinations on the `[7,4,3]` code (`36` on `[8,4,4]`). Doubling each row to $(x, \mathbf{1} \oplus x) \in \{0, 1\}^{2n}$, closing under AND, and filtering consistent pairs ($x_i + \bar{x}_i = 1$) recovers $A$ identically with **`0` hallucinations**.
2. Two candidate views on a finite situation can produce identical local pairwise distinction faces while possessing non-isomorphic value graphs (e.g., `2` vs. `4` fibers); likewise, even parity, odd parity, and $\{0, 1\}^3$ agree on every proper 1-view and 2-view. Hence closure must preserve full value graphs, not distinction faces alone.

**Proof.**
1. Any linear parity equation $\bigoplus_{i \in S} x_i = 0$ with $\lvert S \rvert \ge 3$ is not closed under coordinatewise AND: two codewords of weight `3` intersecting in `1` bit have AND of weight `1` (not in `[7,4,3]`), producing all `28` false words (`36` on `[8,4,4]`). Under complement doubling, any bitwise AND of two distinct doubled rows $(x, \bar{x}) \wedge (y, \bar{y})$ puts `0` in both $i$ and $\bar{\imath}$ wherever $x_i \neq y_i$, violating $x_i + \bar{x}_i = 1$; thus ONLY singletons $(x, \bar{x})$ remain consistent, guaranteeing exact equality with $A$ and `0` hallucinations.
2. On the 4-element domain $K = \{0, 1, 2, 3\}$ with anchor view $a = (0, 0, 1, 1)$, compare $f_1 = (0, 1, 0, 1)$ (`2` fibers of size `2`) and $f_2 = (0, 1, 2, 3)$ (`4` singleton fibers): on every pair inside a fiber of $a$ (`{0,1}` and `{2,3}`), both $f_1$ and $f_2$ separate identically, yet $f_1$ equates `(0,2)` and `(1,3)` while $f_2$ does not. Likewise on $\{0, 1\}^3$, every 2-coordinate projection of even parity (`4` words) and odd parity (`4` words) covers all `4` pairs $\{0, 1\}^2$, matching full $\{0, 1\}^3$ identically. $\blacksquare$

*Failing twin:* Positive-only closure on `[7,4,3]` jumps hallucinations from `0` to `28`. (*Verified:* `positive_vs_polarized_horn_closure`, `purify_galois_closure_with_horizon_decimation` — Suites `40, 61`.)

---

### Theorem I.7 — Row-Restriction Collider Monotonicity, Float-Free $\mathbb{Q}[z]$ Periodic Unblinding & Unit-Trace Carry Kernel
**Statement.**
1. Restricting a table $R$ to any subset $R' \subseteq R$ preserves functional sufficiency ($E_L \subseteq \operatorname{Eq}(t)$) monotonically, yet can create nonzero $2 \times 2$ survival minors breaking independence (Berkson collider bias).
2. Periodic floor-quotient counts with period $m$ and base $b$ are uniquely invertible iff $\gcd_{\mathbb{Q}[z]}(P_{m,b}(z), z^m - 1) = 1$ (holding whenever $\gcd(b, m) = 1$, failing whenever $b \mid m$ with blind factor $1 + z + \dots + z^{m/b - 1}$). Pairing base $b$ with sheared base $b' = b + m h$ recovers exact counts via $S_a = (y'_a - y_a)/h$, $\ell = 2\sum_a S_a / (m(2mt + m - 1))$, $c_{m-1-a} = (\ell - S_{(a+1)\bmod m} + S_a)/m$ with zero matrix inversion.
3. For every integer $s \ge 1$, the centered Dirichlet carry kernel $C(s)$ obeys $C(s)^2 = \frac{s}{2} T(s)$ with exact closed-form inverse $T_+(s)^{-1} = \frac{1}{2s}(I + J) L$ satisfying universal unit trace $\operatorname{tr}(T_+(s)^{-1}) = 1$.

**Proof.**
1. If $E_L \subseteq \operatorname{Eq}(t)$ on $R$, intersecting both sides with $R' \times R'$ preserves inclusion; restricting a $2 \times 2$ all-ones matrix to an L-shaped 3-cell subset changes $\det$ from `0` to `-1`.
2. Circulant convolution by $P_{m,b}(z)$ on $\mathbb{Q}[z]/(z^m - 1)$ is invertible iff $\gcd(P_{m,b}(z), z^m - 1) = 1$. Under shear $b' = b + mh$, $\lfloor ((b+mh)r + a)/m \rfloor - \lfloor (br + a)/m \rfloor = h r$, so $S_a$ is linear in the unknown counts shifted cyclically; first-differencing $S_a - S_{(a+1)\bmod m}$ isolates $m c_{m-1-a} - \ell$ in $O(m)$ operations.
3. Direct matrix multiplication confirms $T_+(s) \cdot \frac{1}{2s}(I + J)L = I$, and summing the diagonal entries of $\frac{1}{2s}(I + J)L$ telescopes identically to `1`. $\blacksquare$

*Failing twin:* Applying an identical common-mode offset $\delta$ to both passes breaks forward compatibility; omitting base shear at $m=4, b=2$ collides `{0,2,2}` and `{1,2,3}`. (*Verified:* `audit_restriction_monotonicity`, `audit_floor_quotient_blind_trichotomy_eq74`, `invert_base_shear_eq75`, `dirichlet_greens_carry_kernel` — Suites `37, 38, 41`.)

---

### Theorem I.8 — Stationary Linear-Gaussian Lag Recovery & Non-Commuting Rank-1 Memory Updates
**Statement.** For a stationary linear-Gaussian process $dX = A X\,dt + dW$ with covariance $C = \mathbb{E}[X(0)X(0)^T] \succ 0$, noise covariance $Q = -(AC + CA^T)$, and lag covariance $R(t) = e^{tA} C$:
1. Static covariance $C$ alone is blind to antisymmetric circulation $J := \frac{1}{2}(AC - CA^T)$, whereas short-time lag derivative $S := R'(0^+) = AC$ recovers $J = \frac{1}{2}(S - S^T)$ and $A = (J - \frac{1}{2}Q) C^{-1}$ uniquely.
2. Sequential rank-1 Woodbury/Schur memory updates $(C + u_1 u_1^T)^{-1}$ and $(C + u_2 u_2^T)^{-1}$ fail to commute in operator order whenever $u_1, u_2$ are not orthogonal in $C^{-1}$.

**Proof.** Differentiating $R(t) = e^{tA} C$ at $t = 0^+$ yields $S = AC$. Decomposing $S$ into symmetric part $\frac{1}{2}(S + S^T) = \frac{1}{2}(AC + CA^T) = -\frac{1}{2}Q$ and skew part $\frac{1}{2}(S - S^T) = J$ gives $AC = J - \frac{1}{2}Q$, hence $A = (J - \frac{1}{2}Q)C^{-1}$. For any rotation $J = \omega \begin{pmatrix}0&-1\\1&0\end{pmatrix}$ with $C = I_2$ and $Q = 2 I_2$, $C$ is independent of $\omega$ while $S = -I_2 + J$ exposes $\omega$ directly. $\blacksquare$

*Failing twin:* Static covariance $C_* = I_2$ gives zero signal for $\omega \neq 0$. (*Verified:* `stationary_lyapunov_mutual_availability`, `audit_continuous_lag_and_chiral_jitter` — Suites `25, 46`.)

---

### Theorem I.9 — Unfrozen Cyclotomic Rings, Tropical Tie Creases, Composed Boundary Birth & Confluent Cyclic Fixpoints
**Statement.**
1. Unfreezing modulus $m$ across $b^m - 1 = \prod_{d\mid m} \Phi_d(b)$ splits prime fields ($m = 7, 127$) from composite sub-cycle rings ($m = 6$, $63 = 3^2 \cdot 7$, `999999`), where forward-vs.-backward timing obeys strict non-symmetry (`3` vs. `8` lag ratio on `(7, 10)`).
2. Over the tropical semiring $(\mathbb{Q} \cup \{+\infty\}, \min, +)$ (zero additive inverses), $P_{\mathrm{trop}}(x) = \min_i (c_i + i x)$ achieves its tropical roots strictly at the tie creases $(c_i - c_j)/(j - i)$ where two or more lower-convex-hull monomials tie ($U_{\mathrm{trop}} \ge 1$).
3. Composing two maps $R \circ p$ obeys the exact boundary-birth identity $B_{R\circ p}(E) = \exists_R(B_p(E)) \cup \bigl(\exists_R(\forall_p(E)) \cap \exists_R(\forall_p(K \setminus E))\bigr)$: even when $B_p(E) = \varnothing$, ambiguity is born strictly where $R$ merges an all-$E$ fiber with an all-$E^c$ fiber (`12/256` subsets on a 4-point two-stage witness).
4. Monotone arc-support contraction on any finite product of finite domains converges to the unique greatest fixpoint independently of constraint-evaluation schedule (Knaster–Tarski / Church–Rosser confluence).

**Proof.**
1. Factoring $b^m - 1 = \prod_{d \mid m} \Phi_d(b)$ yields distinct multiplicative sub-orbits on every composite divisor $d \mid m$.
2. The pointwise minimum of affine functions $x \mapsto c_i + i x$ is concave piecewise-linear; breakpoints occur strictly where adjacent facets of the lower convex hull of $\{(i, c_i)\}$ intersect, i.e., $c_i + ix = c_j + jx \iff x = (c_i - c_j)/(j - i)$.
3. A point $z$ lies in $B_{R\circ p}(E)$ iff $(R\circ p)^{-1}(z)$ intersects both $E$ and $E^c$. Partitioning $R^{-1}(z)$ into pure-$E$, pure-$E^c$, and mixed $p$-fibers immediately yields $\exists_R(B_p(E)) \cup (\exists_R(\forall_p(E)) \cap \exists_R(\forall_p(E^c)))$.
4. Each arc-pruning operator $T_c$ is monotone ($D_1 \subseteq D_2 \Rightarrow T_c(D_1) \subseteq T_c(D_2)$) and inflationary-downward ($T_c(D) \subseteq D$) on the finite lattice $\prod_i 2^{X_i}$; by Knaster–Tarski, any fair schedule terminates at the unique greatest common fixpoint. $\blacksquare$

*Failing twin:* Single-pass DAG propagation stops at `216` surviving states on the cyclic Pythagorean+carry+mod system instead of the exact fixpoint `1`. (*Verified:* `trace_unfrozen_modulus_family`, `tropical_minplus_crease_roots`, `audit_composed_ambiguity_birth`, `propagate_nonlinear_fixpoint` — Suites `49, 53, 59`.)

---

## Part III — Face II: Complete Proofs for Discrete Packing, Mirrors, Horizon Decimation & Dynamic Carries

### Theorem II.1 — Sectioned Hamming Epimorphism, General-$r$ Schreier Multi-Hop Zipper & Integer Carry Winding
**Statement.** For every $r \ge 2$, let $H_r : \mathbb{F}_2^{2^r - 1} \twoheadrightarrow \mathbb{F}_2^r$ have columns `1..2^r - 1` and coset-leader section $e(0) = 0$, $e(s) = \mathbf{1}_{s-1}$ ($s \neq 0$). Then the Schreier 2-cocycle $\kappa_r(s, t) := e(s) \oplus e(t) \oplus e(s \oplus t)$ lies strictly in $\ker H_r$ (with Hamming weight `3` iff $s, t, s \oplus t \neq 0$), and for any multi-hop word chain $h_0, \dots, h_{k-1}$ with syndromes $s_j = H_r h_j$ and running prefix $S_j = \bigoplus_{i \le j} s_i$:
$$e(S_{k-1}) \oplus \bigoplus_{j=0}^{k-1} e(s_j) = \bigoplus_{j=1}^{k-1} \kappa_r(S_{j-1}, s_j) \in \ker H_r.$$

**Proof.** Apply $H_r$ to $\kappa_r(s, t)$: by linearity and $H_r(e(u)) = u$, $H_r(\kappa_r(s, t)) = s \oplus t \oplus (s \oplus t) = 0$, so $\kappa_r(s, t) \in \ker H_r$. When $s, t, s \oplus t$ are distinct nonzero integers in $\{1..2^r - 1\}$, their unit vectors occupy three distinct bits, giving weight `3`. Expanding the right-hand sum telescopes every intermediate $e(S_j)$ ($1 \le j \le k - 2$) in pairs, leaving $e(S_0) \oplus e(S_{k-1}) \oplus \bigoplus_{j=1}^{k-1} e(s_j) = e(S_{k-1}) \oplus \bigoplus_{j=0}^{k-1} e(s_j)$. $\blacksquare$

*Failing twin:* Mixing coset leaders with a codeword word $c_R = \delta \oplus e(s_R)$ instead of $e(s_R)$ produces nonzero syndrome $s_S \oplus s_D \neq 0$. (*Verified:* `schreier_cocycle_r`, `schreier_multihop_zipper`, `integer_hamming_carry_cocycle` — Suites `05, 06`.)

---

### Theorem II.2 — Universal Rational Hamming Gram Inverse, $S_7$ `30 / 172 / 840` Dichotomy & Zero-Sum Pin Pressure
**Statement.**
1. Over $\mathbb{Q}$, the $r \times (2^r - 1)$ binary check matrix $H_r$ ($r \ge 2$) satisfies $H_r H_r^T = 2^{r-2}(I_r + J_r)$ with exact inverse
   $$(H_r H_r^T)^{-1} = 2^{-(r-1)}\Bigl(2 I_r - \frac{2}{r + 1} J_r\Bigr) \qquad \Bigl(r = 3:\;\; \frac{1}{8}(4 I_3 - J_3)\Bigr),$$
   yielding orthogonal exact rational projectors $Q_r = H_r^T (H_r H_r^T)^{-1} H_r$ (rank $r$) and $P_r = I - Q_r$ (rank $2^r - 1 - r$).
2. Under all `5,040` column permutations $S_7$, `[7,4,3]` yields exactly `30 = 5040 / 168` distinct $\mathbb{F}_2$ Fano kernels (whose pairwise intersection lattice closes at depth `2` to `172` subspaces) versus exactly `840 = 5040 / 6` distinct rational projectors $Q_3$ over $\mathbb{Q}$.
3. On any vector $z \in \mathbb{Q}^n$, the zero-sum pressure $p_i := n z_i - \sum_{k=1}^n z_k$ satisfies $\sum p_i = 0$ and recovers $z$ from any single pin $i_0$ via $z_j = z_{i_0} + (p_j - p_{i_0})/n$.

**Proof.**
1. Every row of $H_r$ has $2^{r-1}$ ones and every pair of distinct rows shares $2^{r-2}$ ones, so $H_r H_r^T = 2^{r-2}(I_r + J_r)$. Multiplying $(I_r + J_r)(I_r - \frac{1}{r+1} J_r) = I_r + (1 - \frac{1}{r+1} - \frac{r}{r+1}) J_r = I_r$ gives the exact inverse.
2. Over $\mathbb{F}_2$, the stabilizer of $\ker H_3$ in $S_7$ is $\operatorname{GL}(3, 2)$ of order `168`, giving $5040 / 168 = 30$ kernels. Over $\mathbb{Q}$, permuting columns preserves $Q_3$ iff it permutes the three rows of $H_3$ ($S_3$, order `6`), giving $5040 / 6 = 840$ distinct rational projectors.
3. Subtracting $p_{i_0} = n z_{i_0} - \sum z_k$ from $p_j = n z_j - \sum z_k$ cancels $\sum z_k$ identically, leaving $p_j - p_{i_0} = n(z_j - z_{i_0})$. $\blacksquare$

*Failing twin:* Dropping the pin $z_{i_0}$ leaves the uniform common-mode shift $z \mapsto z + c\mathbf{1}$ unrecoverable from $p$ alone. (*Verified:* `rational_hamming_r_split`, `enumerate_s7_f2_vs_q_dichotomy` — Suites `07, 08`.)

---

### Theorem II.3 — Four-Way 256-State Byte Isomorphism, Klein-4 Symmetries & Loop-Free $\mathrm{GF}(8)$ Popcount
**Statement.** Every byte $z \in \{0..255\}$ maps bijectively across four lossless representations: (a) `(sheet, basin4, syn3) = (z >> 7, (z >> 3) & 0xF, z & 7)`, (b) `[8,4,4]` codeword + coset leader, (c) 3rd-order Reed–Muller `RM(3,3)` algebraic normal form via 3-round XOR Möbius transform, and (d) `(bank, syn, ker_idx)` aperture. The Klein-4 involutions $V(z) = z \oplus \texttt{0x80}$, $C(z) = z \oplus \texttt{0xFF}$, $R(z) = z \oplus \texttt{0x7F}$ (together with arithmetic $N(z) = (-z) \bmod 256$) strictly separate omitted-sheet ties, full complement, and 7-bit mirror reflection. On any 7-bit word $w$, the three masked popcounts $\operatorname{wt}(w \mathbin{\&} M_k) \bmod 2$ compute $\operatorname{syn}_7(w)$ loop-free.

**Proof.** Each of the four encodings partitions `{0..255}` into $2^8$ distinct coordinates with explicit inverse formulas (`recompose_byte_aperture`, `b256_decode`, self-inverse 3-round XOR Möbius transform). Since $\texttt{0x80} \oplus \texttt{0xFF} = \texttt{0x7F}$, $\{I, V, C, R\} \cong \mathbb{Z}_2 \times \mathbb{Z}_2$. Each syndrome bit $k \in \{0,1,2\}$ is literally the mod-2 inner product of $w$ with row $k$ of $H_3$, i.e. $\operatorname{popcount}(w \mathbin{\&} M_k) \bmod 2$. $\blacksquare$

*Failing twin:* Conflating $V = \oplus \texttt{0x80}$ with $C = \oplus \texttt{0xFF}$ collapses sheet parity into full complement and breaks Klein-4 orbit separation. (*Verified:* `Automaton256Sitter`, `rm33_anf_mobius`, `klein4_vcrn_sheets`, `rx_read7_popcount_loopfree` — Suites `09, 11`.)

---

### Theorem II.4 — `10`-Class Adjacent-XOR Reachability, `[8,4,4]` All-8-Puncture Law, `30`-Fano `172`-Kernel Closure & `64` Discriminators
**Statement.**
1. Under cyclic adjacent-XOR $M(w)_i = w_i \oplus w_{(i+1)\bmod 7}$ on $\mathbb{F}_2^7$, $\operatorname{im}(M)$ (`64` even-weight words) splits directly as $S \oplus Q$ ($8 \times 8$) and partitions into `10` exact $M$-reachability classes: `1` zero platform, `1` $S$-class (`7`), `1` $Q$-class (`7`), and `7` mixed bijections $P_c : S\setminus\{0\} \to Q\setminus\{0\}$ closing `42` ordered differences and `210` directed triangles with zero component XOR marginals.
2. For all `256` bytes $w$ with parity $p(w) = \operatorname{wt}(w) \bmod 2$ and 3-bit moment $m(w) = \bigoplus_{j : w_j = 1} j$, puncturing at any seat $q \in \{0..7\}$ via $\mathrm{punc}(w, q)_{a-1} := w_{q \oplus a}$ ($a = 1..7$) obeys identically across all `2,048` `(w, q)` pairs:
   $$\operatorname{syn}_7\bigl(\mathrm{punc}(w, q)\bigr) = m(w) \oplus \bigl(q \cdot p(w)\bigr).$$
3. Closing all `30` distinct `[7,4,3]` Fano kernels under pairwise intersection yields exactly `172` subspaces (`dim 7: 1, 4: 30, 3: 105, 2: 35, 1: 1`, maximum depth `2`), bottom common mode $\{0000000, 1111111\}$, and exactly `64` odd-weight linear discriminators (`wt 1: 7, 3: 35, 5: 21, 7: 1`) separating the common mode.

**Proof.**
1. Cyclic equivariance makes $M$ act transitively of order `7` on $S\setminus\{0\}$ and $Q\setminus\{0\}$; the `7` nonzero equivariant bijections form $\mathbb{F}_8^\times$ under pointwise XOR, so pairwise differences stay inside the family and every `7`-cycle sums to `0`.
2. Substituting $j = q \oplus a$ ($j \neq q \Rightarrow a = q \oplus j$) into $\bigoplus_{a=1}^7 a \cdot w_{q \oplus a}$ gives $\bigoplus_{j=0}^7 (q \oplus j) w_j = q \cdot p(w) \oplus m(w)$ since the $j = q$ term vanishes ($q \oplus q = 0$).
3. Pairwise intersections of the `30` Fano kernels yield `105` `dim-3`, `35` `dim-2` (covered 6-to-1 by `210` pairs), and `1` `dim-1` line $\langle\mathbf{1}\rangle$; all deeper intersections land within these `172` subspaces. A linear functional $v \cdot x \pmod 2$ separates $\mathbf{0}$ from $\mathbf{1}$ iff $\operatorname{wt}(v)$ is odd ($\binom{7}{1}+\binom{7}{3}+\binom{7}{5}+\binom{7}{7} = 64$). $\blacksquare$

*Failing twin:* Order-insertion puncturing fails on all `7` nonzero pins (`q != 0`); even-weight linear functionals separate `{0000000, 1111111}` on `0/64` attempts. (*Verified:* `m_reachability_10class_pairing_cocycle`, `hamming8_all_punctures_audit`, `fano_30_extension_closure_172_and_64` — Suite `57`.)

---

### Theorem II.5 — Symplectic `[7,4,3]` Intertwiner ($CC^2 = -I_{128}$) & Pin-Seat `[8,4,4]` Preservation
**Statement.** Over the `128`-dimensional state space $\mathbb{C}^{128}$ indexed by $\mathbb{F}_2^7$, the symplectic CSS intertwiner $C$ pairing `[7,4,3]` $X$-stabilizers with conjugate $Z$-stabilizers satisfies $C^2 = -I_{128}$, while XOR-addressed extension/puncturing `pin ^ addr` keeps the `16`-word `[8,4,4]` codeword set invariant across all `8` pin seats.

**Proof.** Define $C : \mathbb{C}^{128} \to \mathbb{C}^{128}$ componentwise by $C(v)_w := (-1)^{\operatorname{wt}(w)}\, \overline{v_{w \oplus \texttt{0x7F}}}$. Applying $C$ twice yields
$$C(C(v))_w = (-1)^{\operatorname{wt}(w)} \overline{C(v)_{w \oplus \texttt{0x7F}}} = (-1)^{\operatorname{wt}(w) + \operatorname{wt}(w \oplus \texttt{0x7F})} v_w = (-1)^7 v_w = -v_w$$
because $\operatorname{wt}(w) + \operatorname{wt}(w \oplus \texttt{0x7F}) = 7$ (odd) for every $w \in \mathbb{F}_2^7$, giving $C^2 = -I_{128}$. Extending to $\mathbb{F}_2^8$, $\operatorname{wt}(w) + \operatorname{wt}(w \oplus \texttt{0xFF}) = 8$ (even), so weight-parity squares to $+I_{256}$; replacing $(-1)^{\operatorname{wt}(w)}$ with the pinned-seat sign $(-1)^{(w \gg \mathrm{pin}) \mathbin{\&} 1}$ restores $w_{\mathrm{pin}} + (1 - w_{\mathrm{pin}}) = 1$ (odd), giving $C_{\mathrm{pin}}^2 = -I_{256}$ for all `8` pins while affine shifts $j \mapsto j \oplus \mathrm{pin}$ preserve the `16` RM(1,3) codewords. $\blacksquare$

*Failing twin:* Dropping the parity sign produces $+I_{128}$ instead of $-I_{128}$; shifting higher bits on puncture breaks invariance at `pin = 1..7`. (*Verified:* `higgs_yukawa_css_intertwiner_check`, `extend_hamming8_at`, `puncture_hamming8_at` — Suites `09, 10`.)

---

### Theorem II.6 — Maschke–Schur `4,096 -> 1` Uniqueness of Equivariant Section $q_{\mathrm{sec}}$ & Extended Golay `[24,12,8]` Lift
**Statement.**
1. Among all $16^3 = 4{,}096$ linear zero-defect sections $s : \mathbb{F}_2^3 \to \mathbb{F}_2^7$ of $H_3$ ($H_3 \circ s = I_3$), imposing cyclic shift equivariance $M(s(u)) = s(A(u))$ isolates **`1` unique canonical projection gauge $q_{\mathrm{sec}}$** (`(0x00, 0x72, 0x65, 0x17, 0x4B, 0x39, 0x2E, 0x5C)`).
2. Gluing two even `[8,4,4]` codewords $(a, b)$ and a reversed-generator dual word $x$ via chiral Turyn map $(a \oplus x,\; b \oplus x,\; a \oplus b \oplus x)$ lifts `256` states ($d_{\min} = 4$) to the `4,096`-codeword self-dual Extended Golay `[24,12,8]` code ($d_{\min} = 8$), correcting all `2,325` error patterns of weight $\le 3$ and explicitly flagging all `1,771` weight-4 ties as sextet seams.

**Proof.**
1. Because $\operatorname{im}(M) = S \oplus Q$ decomposes into two non-isomorphic simple $\mathbb{F}_2[M]$-modules ($x^3 + x + 1$ vs. $x^3 + x^2 + 1$), Maschke's theorem + Schur's Lemma force any $M$-equivariant linear section to land strictly in the unique complement $Q$, fixing $q_{\mathrm{sec}}$ uniquely (`4096 -> 1`).
2. Because the reversed `[8,4,4]` codes share only `{0x00, 0xFF}` and differ by weight $\ge 4$ on every nonzero pair, any nonzero triple $(a \oplus x, b \oplus x, a \oplus b \oplus x)$ has total weight $\ge 8$ (verified exhaustively across all `4,096` words). Packing radius $\lfloor (8-1)/2 \rfloor = 3$ gives $\binom{24}{0}+\binom{24}{1}+\binom{24}{2}+\binom{24}{3} = 2{,}325$ uniquely decoded cosets, leaving $4096 - 2325 = 1771 = \frac{1}{6}\binom{24}{4}$ weight-4 sextet cosets. $\blacksquare$

*Failing twin:* Gluing identical (non-reversed) `[8,4,4]` generators fails to reach $d_{\min} = 8$; minimum-weight coset leaders leave `21` Fano additive defects. (*Verified:* `theorem_4096_I_linear_sections_and_schur_q_sec`, `turyn_triadic_golay_4096`, `golay24_decode` — Suites `31, 36`.)

---

### Theorem II.7 — Exact `1.000x` `[8,4,4]` `EpochInverse` Stream Journal with $O(1)$ Two-Byte Random Access
**Statement.** Given any byte stream $b_0, \dots, b_{n-1} \in \{0..255\}$ and initial state $S_0 = 0$, encode $Y_t := S_t \oplus b_t$ and update $S_{t+1} := 0$ if $\operatorname{syn}_4(Y_t) = 0$, else $S_{t+1} := Y_t$. Then the output has exact length $n$ (`1.000x`, zero framing overhead), and any arbitrary byte $b_t$ is recovered in $O(1)$ from just two consecutive bytes $(Y_{t-1}, Y_t)$ via:
$$b_t = Y_t \oplus \mathbf{1}\bigl[\operatorname{syn}_4(Y_{t-1}) \neq 0\bigr]\, Y_{t-1} \qquad (Y_{-1} := 0).$$

**Proof.** By the recurrence, $S_t$ depends solely on $Y_{t-1}$: it equals `0` whenever $\operatorname{syn}_4(Y_{t-1}) = 0$ (or $t = 0$) and equals $Y_{t-1}$ otherwise. XORing $S_t$ into $Y_t = S_t \oplus b_t$ cancels $S_t$ identically, returning $b_t$ without reading bytes `0..t-2`. $\blacksquare$

*Failing twin:* Dropping the zero-syndrome reset collapses the recurrence into an $O(t)$ cumulative XOR chain requiring playback from byte `0`. (*Verified:* `epoch_inverse_844_encode`, `epoch_inverse_844_random_access` — Suite `43`.)

---

### Theorem II.8 — Integer-Trial Heap Calculus, Odd/Even Unit Splits, Universal Threshold Block $\Phi_m$ & All-Way Crossing Parity
**Statement.**
1. On any rational linear equation $\sum_i c_i x + c_0 = T$, setting integer trial whole $x_{\mathrm{trial}} := \operatorname{lcm}(\operatorname{den}(c_i))$ makes every term $c_i x_{\mathrm{trial}}$ an exact integer and recovers exact $x = x_{\mathrm{trial}} \cdot (T - c_0)/(\sum_i c_i x_{\mathrm{trial}})$ with zero intermediate fraction inversion. Any odd denominator $n = s p q \ge 3$ ($1 \le p < q$, $m = (p+q)/2$) splits $2/n = 1/(spm) + 1/(sqm)$, contrasting with even dyadic placement $\sum b_j / 2^j$ plus exact remainder *ro* and completion *skm* $= 1 - \mathrm{rem}$.
2. The universal threshold array $\Phi_m(d)(h) := \lfloor (d + h)/m \rfloor$ ($h \in \{0..m-1\}$) satisfies Hermite sum $\sum_h \Phi_m(d)(h) = d$, winding $\Phi_m(d + m) = \Phi_m(d) + 1$, exact apposition $\Phi_m(-d)(m-1-h) = -\Phi_m(d)(h)$, and Helly-2 interval preimages $\bigcap_k [m_k q_k - h_k,\, m_k(q_k+1) - h_k - 1]$ certified by at most `2` readings.
3. Across all `256` subsets $U \subseteq \mathbb{F}_2^3$ and all `7` nonzero shifts $h \in \mathbb{F}_2^3 \setminus \{0\}$ (`1,792` cells), internal pairs $e_h(U)$, exterior pairs $e_h(U^c)$, and crossing edges $c_h(U)$ obey $e_h(U) + e_h(U^c) + c_h(U) = 4$, $e_h(U) - e_h(U^c) = \lvert U \rvert - 4$, and $c_h(U) \equiv \lvert U \rvert \pmod 2$. Every odd subset (`128/128`) has nonzero crossings in **all `7` directions**, whereas balanced even subsets ($n = 4$, `70` total) split into `14` affine cosets (with `0` crossings) and `56` tetrahedral bases.

**Proof.**
1. Linearity gives $\sum c_i (x_{\mathrm{trial}} s) = s \sum c_i x_{\mathrm{trial}} = T - c_0$. For $2/n$, $\frac{1}{spm} + \frac{1}{sqm} = \frac{p+q}{spqm} = \frac{2m}{n m} = \frac{2}{n}$.
2. Write $d = qm + r$ ($0 \le r < m$): $\Phi_m(d)(h)$ equals $q$ on $m - r$ offsets and $q + 1$ on $r$ offsets, summing to $qm + r = d$; 1D Helly's theorem guarantees any intersection of closed intervals equals $[\max \ell_k, \min u_k]$.
3. Each $h \neq 0$ partitions $\mathbb{F}_2^3$ into `4` disjoint pairs $\{x, x \oplus h\}$: summing $\lvert U \rvert = 2 e_h(U) + c_h(U)$ and $\lvert U^c \rvert = 2 e_h(U^c) + c_h(U)$ immediately yields $e_h(U) + e_h(U^c) + c_h(U) = 4$, $e_h(U) - e_h(U^c) = \lvert U \rvert - 4$, and $c_h(U) \equiv \lvert U \rvert \pmod 2$. $\blacksquare$

*Failing twin:* Dropping a jump offset in $\Phi_m$ creates an exact kernel-pair collision; even subsets admit zero-crossing directions ($c_h = 0$). (*Verified:* `egyptian_aha_inline`, `universal_offset_block_10ops`, `intersect_carry_intervals`, `allway_fano_profile_8bit` — Suites `47, 48, 49, 50, 53`.)

---

### Theorem II.9 — Quotient-Remainder Apposition, Non-Commuting `+2` Complement Step & Slice Co-Annihilation
**Statement.**
1. Pairing forward quantity $a = dx + h$ with apposed counter-quantity $a_{\mathrm{app}} = (m - d)x + (m - 1 - h)$ ($0 \le h < m$) yields quotients $V = \lfloor a/m \rfloor$, $V_{\mathrm{app}} = \lfloor a_{\mathrm{app}}/m \rfloor$ and remainders $r_{\mathrm{left}} = a \bmod m$, $r_{\mathrm{app}} = a_{\mathrm{app}} \bmod m$ conserving identically $V + V_{\mathrm{app}} = x$ and $r_{\mathrm{left}} + r_{\mathrm{app}} = m - 1$.
2. Over $w$-bit integers ($M = 2^w$, $w \ge 2$), 1's-complement $\mathrm{Not}(x) = 2^w - 1 - x$ and 2's-complement $\mathrm{Neg}(x) = (2^w - x) \bmod 2^w$ fail to commute by exact constant `+2`:
   $$\mathrm{Neg}(\mathrm{Not}(x)) - \mathrm{Not}(\mathrm{Neg}(x)) \equiv +2 \pmod{2^w}.$$
3. Bitwise asymmetric difference splits $X - W = (X \mathbin{\&} \neg W) - (W \mathbin{\&} \neg X)$, and across dyadic slice $s \ge 1$ interior cut reversals cancel pairwise leaving total $\sum_{k=0}^s (s - k)\binom{s}{k} = s \cdot 2^{s-1}$.

**Proof.**
1. Observe $a + a_{\mathrm{app}} = m x + (m - 1) = m(V + V_{\mathrm{app}}) + (r_{\mathrm{left}} + r_{\mathrm{app}})$. Since $0 \le r_{\mathrm{left}} + r_{\mathrm{app}} \le 2m - 2$ and $r_{\mathrm{left}} + r_{\mathrm{app}} \equiv m - 1 \pmod m$, uniqueness forces $r_{\mathrm{left}} + r_{\mathrm{app}} = m - 1$ and $V + V_{\mathrm{app}} = x$.
2. Compute $\mathrm{Neg}(\mathrm{Not}(x)) \equiv -( -1 - x) = x + 1$ and $\mathrm{Not}(\mathrm{Neg}(x)) \equiv -1 - (-x) = x - 1$; subtracting yields $(x + 1) - (x - 1) \equiv +2 \pmod{2^w}$.
3. At each bit position, $(x_i - w_i) = x_i(1 - w_i) - w_i(1 - x_i)$; differentiating $(1 + t)^s$ at $t = 1$ gives $\sum k\binom{s}{k} = s \cdot 2^{s-1}$. $\blacksquare$

*Failing twin:* Assuming 1's- and 2's-complement commute loses the `+2` motion step. (*Verified:* `appose_remainders_and_not_transmutation` — Suite `49`.)

---

### Theorem II.10 — Three-Modulus Reciprocity, Remainder-Only Carry Coboundary, Ternary `[4,2,3]` & Mixed-Radix `CRT(8, 9) = 72`
**Statement.**
1. For any integer $z$ and moduli $W > M > 0$ ($\mu := W - M$) with Euclidean divisions $z = q_m(z) m + r_m(z)$:
   $$M r_W(z) - W r_M(z) + \mu z = M W \bigl(q_M(z) - q_W(z)\bigr).$$
   Taking the additive coboundary $\delta f(x, y) := f(x + y) - f(x) - f(y)$ cancels $\mu z$ identically, yielding relative carries from remainders alone:
   $$\frac{M\,\delta r_W(x, y) - W\,\delta r_M(x, y)}{M W} = \kappa_M(x, y) - \kappa_W(x, y) \in \{-1, 0, +1\}.$$
2. The ternary `[4,2,3]` tetracode ($H_3 = \begin{pmatrix}1&0&1&1\\0&1&1&2\end{pmatrix} \pmod 3$, `9` syndromes, $d_{\min} = 3$) recovers any single trit erasure uniquely; crossing binary `[7,4,3]` with ternary `[4,2,3]` produces the `10,368`-state (`144` codewords $\times$ `72` zero-slack cosets: `1 + 7 + 8 + 56`) product code indexed by ONE scalar syndrome $s_{72} = (9 s_2 + 64 s_3) \bmod 72$, correcting simultaneous 1-bit + 1-trit faults in a single lookup.
3. For every odd prime $p \mid (2^L - 3^k)$, Legendre characters satisfy $L \chi_2(p) + k \chi_3(p) \equiv 0 \pmod 2$; an integer $\mu \ge 2$ is prime iff $\lvert \{d \ge 2 : d \mid \mu\} \rvert = 1$.

**Proof.**
1. Substitute $r_W = z - W q_W$ and $r_M = z - M q_M$ into $M r_W - W r_M + (W - M)z = M W(q_M - q_W)$. Applying $\delta$ kills the linear term $\mu z$ and turns $\delta q_m$ into $\kappa_m \in \{0, 1\}$.
2. The 4 columns of $H_3$ are pairwise non-proportional in $\mathbb{F}_3^2 \setminus \{0\}$, so all `8` weight-1 vectors have distinct nonzero syndromes (`1 + 8 = 9`). Since $\gcd(8, 9) = 1$ with $9 \equiv 1 \pmod 8$, $9 \equiv 0 \pmod 9$, $64 \equiv 0 \pmod 8$, $64 \equiv 1 \pmod 9$, the Chinese Remainder Theorem bijects $(s_2, s_3) \leftrightarrow s_{72}$ with $(1+7)(1+8) = 72$ zero-slack cosets.
3. $2^L \equiv 3^k \pmod p \Rightarrow (2/p)^L (3/p)^k = +1 \iff L\chi_2(p) + k\chi_3(p) \equiv 0 \pmod 2$. $\blacksquare$

*Failing twin:* Two simultaneous bit flips in $\mathbb{F}_2^7$ exceed weight-`(1,1)` coset capacity; composite $\mu$ violates the prime one-null aperture. (*Verified:* `seked_rwy_three_modulus_reciprocity`, `ternary_tetracode_423_decompose`, `mod24_fano_prime_and_one_null_audit`, `seked_carry_coboundary_and_crt72_code` — Suites `56, 59`.)

---

### Theorem II.11 — Purified Galois Horizon Bit Decimation ($C_1 \leftrightarrow C_3$), Distinct Signed Zero (`+0 != -0`) & Unbounded Scope
**Statement.**
1. On cyclic `[7,4,3]` ($\mathcal{C}_{g_1}$ generated by $x^3 + x + 1$), Frobenius strides $d \in C_1 = \{1, 2, 4\}$ map $\mathcal{C}_{g_1}$ onto itself, whereas cross-coset decimation $i \mapsto d \cdot i \pmod 7$ with $d \in C_3 = \{3, 5, 6\}$ (uniquely realized by $10 \equiv 3 \pmod 7$ among the decimal wall primes $\{3, 7, 11, 13, 37\}$) maps $\mathcal{C}_{g_1}$ bijectively onto the conjugate code $\mathcal{C}_{g_2}$ ($x^3 + x^2 + 1$), whose exact intersection is $\mathcal{C}_{g_1} \cap \mathcal{C}_{g_2} = \{+0\ (\texttt{0x00}),\; -0\ (\texttt{0x7F})\}$.
2. Under $n$-bit cyclic end-around carry `rx_eac_n(a, b, n)`, empty absence `+0` (`0`) and full-inversion zero `-0` (`2^n - 1`) stay strictly distinct across all $2^{2n}$ pairs (`16,384` at $n = 7$): `x + ~x == -0`, `-0 + -0 == -0`, `+0 + +0 == +0`.
3. Across all `2,048` `(word8, horizon)` pairs, deletion (`[7,4,3]`) and contraction (`[7,3,4]`) at seat `h` satisfy $\mathrm{del}_7(w, h) \oplus \mathrm{con}_7(w, h) = b_h \cdot \texttt{0x7F}$.
4. Embedding `10`-bit seats `{1, 4, 8}` produces check label `13`, whose ambient single-bit leader is $2^{12} = 4096 \ge 1024$ — proving every finite parity code is strictly a **scene-local shadow of an unbounded relation**.

**Proof.**
1. Over $\mathbb{F}_2[x]/(x^7 - 1)$, $x \mapsto x^d$ fixes $g_1(x) = x^3 + x + 1$ iff $d \in \{1, 2, 4\}$ and swaps $g_1 \leftrightarrow g_2 = x^3 + x^2 + 1$ iff $d \in \{3, 5, 6\}$. Since $x^7 - 1 = (x+1)g_1(x)g_2(x)$, a word lies in both ideals iff it is divisible by $g_1 g_2 = 1 + x + \dots + x^6$, leaving only `0x00` and `0x7F`. Computing $10 \bmod p$ shows $10 \in \langle 2 \rangle \pmod p$ for $p \in \{3, 11, 13, 37\}$ and $10 \equiv 3 \in C_3$ uniquely at $p = 7$.
2. In ones'-complement addition $s = a + b$, carry-out occurs iff $a + b \ge 2^n$; for $b = (2^n - 1) - a$, $a + b = 2^n - 1 < 2^n$ (zero carry), leaving `-0 = 2^n - 1`; for `-0 + -0 = 2^{n+1} - 2`, wrap-around adds `1`, leaving `2^n - 1 = -0`.
3. Deleting seat `h` reads $w_{h \oplus a}$ directly; contracting XORs $b_h$ into every remaining seat, so their bitwise XOR equals `0x7F` iff $b_h = 1$.
4. Bit positions `1, 4, 8` XOR to `1 ^ 4 ^ 8 = 13`; in an unbounded Hamming check, syndrome `13` addresses bit index `12` ($2^{12} = 4096$), outside the 10-bit window `[0..9]`. $\blacksquare$

*Failing twin:* Wall primes $\{3, 11, 13, 37\}$ stay trapped inside $\langle 2 \rangle$; merging `+0 == -0` erases the horizon bit $b_h$. (*Verified:* `rx_eac_n`, `diamorph_horizon_hinge`, `purify_galois_closure_with_horizon_decimation` — Suite `61`.)

---

### Theorem II.12 — Modular Null-to-Output Connecting Lift (`35` Unordered `4 + 4` Partitions, Index `2`)
**Statement.** On the 8-seat / 28-contact ($K_8$ edges) / 56-section / 105-perfect-matching incidence system with zero-sum vertex space $A_{7,\mathbb{Z}} = \{a \in \mathbb{Z}^8 : \sum a_v = 0\}$, contact incidence $(R a)_{uv} = a_u + a_v$, and matching matrix $M$:
1. $R^T R = 6 I_8 + J_8$ acts as multiplication by `6` on $A_{7,\mathbb{Q}}$, and $R(A_{7,\mathbb{Z}})$ has index `2` inside $K_{\mathbb{Z}} = \ker_{\mathbb{Z}}(M^T)$ (Smith invariant factors $1^6, 2^1$).
2. Reducing modulo `2`, the 1-dimensional reader null $\langle (1,1,1,1,1,1,1,1) \rangle$ lifts integrally through **every one of the `35` unordered `4 + 4` balanced partitions** $Q \sqcup Q^c = \{0..7\}$ ($\lvert Q \rvert = 4$) to the signed contact vector $q_Q = \frac{1}{2} R(a_Q) \in K_{\mathbb{Z}} \setminus R(A_{7,\mathbb{Z}})$ (where $a_Q = +1$ on $Q$, $-1$ on $Q^c$) with $2 q_Q \in R(A_{7,\mathbb{Z}})$, realizing an exact index-2 connecting homomorphism onto $\mathbb{Z}/2\mathbb{Z}$.

**Proof.** Every pair $\{u, v\}$ appears in $R^T R$ with diagonal degree `7` and off-diagonal `1`, giving $R^T R = 6 I_8 + J_8$; since $J_8 a = 0$ on $A_7$, $R^T R a = 6 a$. On any `4 + 4` split $Q$, $a_Q \in A_{7,\mathbb{Z}}$ has entries $\pm 1$, so $(R a_Q)_{uv} \in \{-2, 0, +2\}$ is divisible by `2`, yielding integer vector $q_Q = \frac{1}{2} R(a_Q)$ with entries $+1$ inside $Q$, $-1$ inside $Q^c$, and `0` across the cut. Every perfect matching $m$ of $K_8$ pairs equal numbers of edges inside $Q$ and $Q^c$ (since $\lvert Q \rvert = \lvert Q^c \rvert = 4$), forcing $M^T q_Q = 0$. Solving $R(x) = q_Q$ over $A_{7,\mathbb{Q}}$ gives unique solution $x = \frac{1}{2} a_Q \notin \mathbb{Z}^8$, proving $q_Q \notin R(A_{7,\mathbb{Z}})$ while $2 q_Q = R(a_Q) \in R(A_{7,\mathbb{Z}})$. $\blacksquare$

*Failing twin:* Lifting an even-entry integer vector ($a \in 2\mathbb{Z}^8$) divides trivially into $R(A_{7,\mathbb{Z}})$, collapsing to `0` in the quotient. (*Verified:* `verify_modular_null_to_output_lift` — Suite `62`.)

---

### Theorem II.13 — Zero-Constant Mirror Step, Dynamic Signed-Zero Binary-Weight Swap, Bound-Free $s_2(3m)$/$s_2(9m)$ & No Midpoint Bias
**Statement.**
1. **Zero-Constant Mirror Step & Dual Carry:** From two's-complement negation $\neg x = -1 - x$ alone, every odd $x \in \mathbb{Z}$ obeys $(3x + 1)/2 = x - \lfloor (\neg x)/2 \rfloor$, and dual complement carry $Z_L \ge 0$ satisfies $W_L(\neg x_L) = M_L(\neg x_0) - Z_L$ and $Z_L - C_L = W_L - M_L$.
2. **Dynamic Signed-Zero Binary-Weight Swap:** For any odd $y$ with $y + 1 = 2^a o$ ($o$ odd), $N = 3^a o$, $e = v_2(N - 1)$, $y' = (N - 1)/2^e = 2^{a'} o' - 1$, positive horizon ($o > 0$, $\dots 0000_2$) obeys $s_2(3^a o) = s_2(o') + a'$ (odd run $a'$ drains binary weight), whereas negative horizon ($o < 0$, $\dots 1111_2$) obeys exact disjoint bit-concatenation $3^a \lvert o \rvert = (\lvert o' \rvert \ll (e + a')) \mathbin{|} (2^e - 1)$, forcing $s_2(3^a \lvert o \rvert) = s_2(\lvert o' \rvert) + e$ (even run $e$ drains binary weight).
3. **Bound-Free Carry Laws ($s_2(3m)$ & $s_2(9m)$):** Decomposing **any** integer $m \ge 1$ into maximal contiguous `1`-runs $2^p(2^r - 1)$:
   $$s_2(3m) - s_2(m) \le \mathrm{iso}_1(m), \qquad s_2(9m) - s_2(m) \le \mathrm{iso}_1(m) + 2\,\mathrm{runs}_{=2}(m) + 3\,\mathrm{runs}_{=3}(m),$$
   with $r \ge 2$ neutral on $\times 3$, $r \ge 4$ neutral on $\times 9$, and $r = 3$ the unique 2-step peak (`+3`).
4. **Recursive 3-Adic Amplification & No Forced Midpoint Symmetrization (Safeguard #17):** Whenever $a_r > v_3(2^{e_r} - 1)$, $e_r$ amplifies the 3-adic modulus $3^{a_{r+1}} \to 3^{A_{r+1}}$ with exact integral preimage lift $o = ((o' \ll (e + a')) - (2^e - 1))/3^a$. Along any shift $y = x + c$ of $3x + q$, the even/odd offset product $\varepsilon_{\mathrm{even}}\varepsilon_{\mathrm{odd}} = c(q - c)/4$ vanishes **only** at $c \in \{0, q\}$; perturbing odd core $o'$ by $\pm 2$ flips the next even-run regime on `100%` of blocks (`192/192`), and $63 = 2^6 \cdot 1 - 1$ cannot be cleaved independently across prime factors.

**Proof.**
1. Write odd $x = 2k + 1$: $\neg x = -2k - 2$, so $x - \lfloor \neg x / 2 \rfloor = (2k+1) - (-k-1) = 3k + 2 = (3x + 1)/2$.
2. For $o > 0$: since $y' + 1 = 2^{a'} o'$ clears exactly $a'$ trailing ones of $y'$, $s_2(y') = s_2(o') + a' - 1$; because $N = 3^a o = 2^e y' + 1$ adds `1` in bit `0` disjoint from $2^e y'$, $s_2(3^a o) = s_2(y') + 1 = s_2(o') + a'$. For $o < 0$: $\lvert y' \rvert = 2^{a'} \lvert o' \rvert + 1$ gives $3^a \lvert o \rvert = 2^e(2^{a'} \lvert o' \rvert + 1) - 1 = (\lvert o' \rvert \ll (e + a')) + (2^e - 1)$ with disjoint bit supports, forcing $s_2(3^a \lvert o \rvert) = s_2(\lvert o' \rvert) + e$ identically.
3. Subadditivity $s_2(u + v) \le s_2(u) + s_2(v)$ reduces $m = \sum_j 2^{p_j}(2^{r_j} - 1)$ to individual runs: $3(1) = 11_2$ (`+1`); for $r \ge 2$, $3(2^r - 1) = 2^{r+1} + (2^r - 4) + 1$ has binary weight $1 + (r - 2) + 1 = r$ (`+0`); for $r \ge 4$, $9(2^r - 1) = 2^{r+3} + (2^r - 16) + 7$ has weight $1 + (r - 4) + 3 = r$ (`+0`); at $r = 2$, $9(3) = 27 = 11011_2$ (`+2`); at $r = 3$, $9(7) = 63 = 111111_2$ (`+3`).
4. Under $y = x + c$, $y/2 = x/2 + c/2$ and $(3y + q - 3c)/2$ shifts odd step by $(q - c)/2$, giving product $c(q - c)/4$ vanishing solely at $c \in \{0, q\}$. Shifting $o' \mapsto o' \pm 2$ shifts $3^{a'} o'$ by $\pm 2 \cdot 3^{a'} \equiv 2 \pmod 4$, flipping $v_2(N - 1) = 1$ vs. $\ge 2$ on `100%` of blocks. $\blacksquare$

*Failing twin:* On $3x + q$ ($q \in \{5, 7, 13\}$), multi-bit carries break the exact binary-weight drain on `71`, `81` and `80` of the `100` odd blocks $y = 3, \dots, 201$; midpoint centering $c = q/2$ injects non-integral $q/4$ bias. (*Verified:* `collatz_complement_and_equipoise_check`, `audit_dynamic_horizon_binary_carry_and_coupled_tower` — Suites `24, 62`.)

---

## Part IV — Face III: Complete Proofs for Non-Inline Curvature, Flat Views, Networks, Timing, Sightlines & Spectral Cascades

### Theorem III.1 — Dual-Form Flat Delta-Cancellation (Non-Inline Curvature) & Direct-Contact Factor Purification
**Statement.**
1. For any modulus $m \ge 2$ and integers $u, v \in \mathbb{Z}$, define shifted threshold $\Phi_m(w)(h) := \lfloor (w + h)/m \rfloor$ ($h \in \{0..m-1\}$), cyclic shift $\sigma_u(h) := (u + h) \bmod m$, and standard carry 2-cocycle $\kappa_m(x, y) := \lfloor (x+y)/m \rfloor - \lfloor x/m \rfloor - \lfloor y/m \rfloor \in \{0, 1\}$. Then both forms equal $\Gamma_m(u, v, h) \in \{-1, 0, +1\}$ and cancel flatly to zero across the full period:
   $$\Gamma_m(u, v, h) := \Phi_m(u)(h) + \Phi_m(v)(h) - \Phi_m(u + v)(h) = \Phi_m(v)(h) - \Phi_m(v)(\sigma_u(h))$$
   $$= \kappa_m(v, h) - \kappa_m(v, \sigma_u(h)) = \kappa_m(u, h) + \kappa_m(v, h) - \kappa_m(u + v, h) - \kappa_m(u, v), \qquad \sum_{h=0}^{m-1} \Gamma_m(u, v, h) = 0.$$
2. On multi-input factor graphs, enforcing typed factor ports (`source -> factor -> target`) purifies shared-provenance indirect edges to `0` composable cycles; integral difference $M - D = 2P$ separates contact sums ($M = I + P$) from signed graph incidence ($D = I - P$) despite $D_2 = M_2$; four-corner bilinear response satisfies $P_\times = (x_1 - x_0)(y_1 - y_0)$ vs. $P_+ = 0$; and positive wrap-around remainder $\operatorname{posrem}_W(z) := z - W \lfloor (z - 1)/W \rfloor \in \{1..W\}$ keeps exact full multiples (`999999 -> 999999`) distinct from empty zero.

**Proof.**
1. Write $u + h = m\,\Phi_m(u)(h) + \sigma_u(h)$. Substituting into $\Phi_m(u+v)(h) = \lfloor (u + h + v)/m \rfloor = \Phi_m(u)(h) + \lfloor (\sigma_u(h) + v)/m \rfloor = \Phi_m(u)(h) + \Phi_m(v)(\sigma_u(h))$ immediately gives $\Phi_m(u)(h) + \Phi_m(v)(h) - \Phi_m(u+v)(h) = \Phi_m(v)(h) - \Phi_m(v)(\sigma_u(h))$. Subtracting $\lfloor v/m \rfloor$ from both terms turns $\Phi_m(v)(h) - \Phi_m(v)(\sigma_u(h))$ into $\kappa_m(v, h) - \kappa_m(v, \sigma_u(h))$; expanding $\Phi_m(w)(h) = \lfloor w/m \rfloor + \kappa_m(w, h)$ inside $\Phi_m(u) + \Phi_m(v) - \Phi_m(u+v)$ yields $\kappa_m(u, h) + \kappa_m(v, h) - \kappa_m(u+v, h) - \kappa_m(u, v)$. Since $\sigma_u$ is a bijection on $\{0..m-1\}$, summing $\Phi_m(v)(h) - \Phi_m(v)(\sigma_u(h))$ over $h = 0..m-1$ telescopes identically to `0`.
2. Direct algebraic expansion verifies $(I + P) - (I - P) = 2P$, $(x_1 y_1 - x_1 y_0 - x_0 y_1 + x_0 y_0) = (x_1 - x_0)(y_1 - y_0)$, and $1 \le z - W\lfloor(z-1)/W\rfloor \le W$ with equality $W$ iff $W \mid z$. $\blacksquare$

*Failing twin:* Dropping $-\kappa_m(u, v)$ at $(m = 3, u = 2, v = 5)$ gives sum `3 = m != 0`; collapsing multi-input factors into flat binary edges creates spurious provenance loops. (*Verified:* `purify_direct_contacts_and_non_curvature` — Suite `61`.)

---

### Theorem III.2 — Linear vs. Nonlinear Operator Zipper & Placed Triangle Curvature Defect
**Statement.** For composed morphisms $u : (S_u, D_u)$ and $v : (S_v, D_v)$ with exact residual $R := D - S$:
1. For *any* (possibly nonlinear) $S_v$, the exact composition identity is
   $$R_{v \circ u}(x) = R_v(D_u(x)) + S_v(D_u(x)) - S_v(S_u(x)),$$
   reducing to the linear product rule $R_v D_u + S_v R_u$ iff $S_v$ is additive.
2. On three states $(x_i, x_j, x_k)$ with transport maps $(S_{ji}, S_{kj}, S_{ki})$ and local residuals $\varepsilon_{ij} = x_j - S_{ji}(x_i)$, defining transported increment $\tau_{ijk} := S_{kj}(S_{ji}(x_i) + \varepsilon_{ij}) - S_{kj}(S_{ji}(x_i))$ isolates exact path curvature:
   $$\varepsilon_{ik} - \varepsilon_{jk} - \tau_{ijk} = S_{kj}(S_{ji}(x_i)) - S_{ki}(x_i).$$

**Proof.** Insert $\pm S_v(D_u(x))$ into $D_v(D_u(x)) - S_v(S_u(x))$ to obtain $R_v(D_u(x)) + S_v(D_u(x)) - S_v(S_u(x))$. On the triangle, $S_{ji}(x_i) + \varepsilon_{ij} = x_j$, so $\tau_{ijk} = S_{kj}(x_j) - S_{kj}(S_{ji}(x_i))$; substituting into $(x_k - S_{ki}(x_i)) - (x_k - S_{kj}(x_j)) - \tau_{ijk}$ cancels $x_k$ and $S_{kj}(x_j)$, leaving $S_{kj}(S_{ji}(x_i)) - S_{ki}(x_i)$. $\blacksquare$

*Failing twin:* Replacing $S_v(D_u) - S_v(S_u)$ with $S_v(R_u)$ on $S_v(y) = y^2$ drops the exact cross-term $2 S_u R_u$. (*Verified:* `linear_operator_zipper`, `nonlinear_operator_zipper`, `nonlinear_placed_triangle` — Suites `03, 04`.)

---

### Theorem III.3 — Rational Hodge–Helmholtz Split, Sparse Cographic Cut Decoding & Cycle-Zero vs. Edge-Bound Guard
**Statement.** On any connected directed graph $G = (V, E)$ with incidence matrix $B$, fundamental cycle matrix $C_{\mathrm{fund}}$, edge-connectivity (min-cut) $\lambda(G)$, edge readings $y \in \mathbb{Q}^E$, and physical distance/latency bounds $L_e \ge 0$:
1. $y$ splits orthogonally over $\mathbb{Q}$ as $y = B^T \phi \oplus r_{\mathrm{curl}}$ ($B r_{\mathrm{curl}} = 0$, $C_{\mathrm{fund}} y = C_{\mathrm{fund}} r_{\mathrm{curl}}$).
2. Whenever sparse edge faults $e$ satisfy $2 \lvert \operatorname{supp}(e) \rvert < \lambda(G)$, minimal-support cographic decoding of $s = C_{\mathrm{fund}} y = C_{\mathrm{fund}} e$ recovers $e$ and true node potentials $\phi$ uniquely with **`0` $L^2$ smearing**; on tie cuts (e.g. a 4-node diamond), nodes separated from the tie remain immune with exact potentials.
3. Kirchhoff cycle consistency ($r_{\mathrm{curl}} = 0$) is invariant under arbitrary vertex clock biases $\phi \mapsto \phi + \beta$ ($y_{uv} \mapsto y_{uv} + \beta_v - \beta_u$) and is therefore strictly blind to metric bound violations $\lvert y_e \rvert > L_e$; enforcing `abs(y_e) <= L_e` directly beside curl detects `cycle_consistent_but_metric_impossible == True`.

**Proof.**
1. Over $\mathbb{Q}$, $\ker(B) = (\operatorname{im} B^T)^\perp$, so solving the exact rational normal equations $(B B^T)\phi = B y$ (pinning $\phi_0 = 0$) yields orthogonal $r_{\mathrm{curl}} = y - B^T \phi \in \ker B$.
2. Because $\ker(C_{\mathrm{fund}}) = \operatorname{im}(B^T)$ is the cut space of $G$ whose minimum nonzero support weight is $\lambda(G)$, any two distinct fault vectors $e_1, e_2$ with $\lvert \operatorname{supp}(e_i) \rvert < \lambda(G)/2$ have $0 < \lvert \operatorname{supp}(e_1 - e_2) \rvert < \lambda(G)$, hence $e_1 - e_2 \notin \ker(C_{\mathrm{fund}})$ and $C_{\mathrm{fund}} e_1 \neq C_{\mathrm{fund}} e_2$.
3. Around every oriented cycle $C$, $\sum_{(u,v)\in C} (\beta_v - \beta_u) = 0$, leaving $r_{\mathrm{curl}} = 0$. On triangle readings `(11, -9, 2)` under bounds `(1, 1, 2)`, $11 - 9 - 2 = 0$ passes curl while $\lvert 11 \rvert > 1$ and $\lvert -9 \rvert > 1$ violate the edge bounds. $\blacksquare$

*Failing twin:* Least-squares Hodge projection on a 4-node diamond with a single `+5` fault smears `(0, 3, 7, 10)` into `(0, 29/8, 51/8, 25/2)`; curl-only checks miss `(11, -9, 2)` under bounds `[1, 1, 2]`. (*Verified:* `hodge_helmholtz_graph_solve`, `sparse_cographic_fault_decode` — Suites `19, 39, 59`.)

---

### Theorem III.4 — Unit-Disk Coprime Full Rank, `142857` Reciprocal Deconvolution & Unimodular Suffix Inversion
**Statement.**
1. A length-$m$ circulant filter with symbol $P_q(z) = \sum_{j=0}^{m-1} q_j z^j$ is invertible over $\mathbb{Q}$ iff no cyclotomic polynomial $\Phi_d(z)$ ($d \mid m$) divides $P_q(z)$.
2. For the decimal reciprocal kernel $q = (1, 4, 2, 8, 5, 7)$ ($m = 6$), $q_j + q_{j+3} = 9$ leaves odd Fourier modes $k \in \{1, 3, 5\}$ nonzero while $\Phi_3(z) = 1 + z + z^2$ divides $P_q(z)$, annihilating modes $\{2, 4\}$ (rank `4`), restored cleanly via `(280, 70, 140, 35, 56, 40)` deconvolution.
3. The upper-triangular first-difference matrix $D_m$ over $\mathbb{Z}^m$ has determinant $\pm 1$ and exact integer inverse equal to the suffix-sum matrix $W_m = D_m^{-1}$.

**Proof.** Over $\mathbb{Q}[z]/(z^m - 1)$, $z^m - 1 = \prod_{d\mid m} \Phi_d(z)$ with irreducible factors, so $P_q(z)$ is a unit iff $\forall d \mid m,\, \Phi_d \nmid P_q$. For $(1,4,2,8,5,7)$, evaluating at $\omega = e^{2\pi i/3}$ gives $(1+8) + (4+5)\omega + (2+7)\omega^2 = 9(1+\omega+\omega^2) = 0$, whereas at $-1$ it gives $1-4+2-8+5-7 = -11 \neq 0$. Finally, $(D_m W_m)_{ij} = \sum_k (\delta_{ik} - \delta_{i+1,k})\mathbf{1}_{k \ge j} = \delta_{ij}$. $\blacksquare$

*Failing twin:* Assuming `142857` drops mode $k = 3$ fails because $P_q(-1) = -11 \neq 0$. (*Verified:* `audit_cyclic_tomography_mask`, `reciprocal_142857_deconvolve` — Suites `23, 37`.)

---

### Theorem III.5 — Predecessor-Anchored Jitter, 8-Lane Slip Lock (`255/255`), Static-Tie Unblinding & Zero-Overshoot Delayed Control
**Statement.**
1. On event arrival timestamps $t_0, \dots, t_K$ with nominal period $P$ and bounded jitter $\lvert \varepsilon_k \rvert \le J$, predecessor deltas $\Delta t_k = t_k - t_{k-1}$ flag out-of-order swaps iff $\Delta t_k < 0$; step residuals $r_k = \Delta t_k - P = \varepsilon_k - \varepsilon_{k-1}$ stay inside $[-2J, +2J]$ with zero drift slope $(t_K - t_0 - KP)/K = 0$ and alternating sign flips $r_k r_{k-1} < 0$, strictly separate from full-turn slips $\Delta_k = \lfloor (t_k - t_0 + P/2)/P \rfloor - k$.
2. Across variable work counts $d_k$, carry phase twists via $\Phi_m(d + e) = \Phi_m(d) + R^d \Phi_m(e)$; aligning counts to $m \mid d_k$ freezes $R^{d_k} = I$ (a `3.2x` jitter reduction in the author's separate runs, not reproduced here), while scaling before floor obeys exact commutator $\lfloor bx/m \rfloor - b\lfloor x/m \rfloor = \lfloor b(x \bmod m)/m \rfloor$.
3. In 8-lane synchronous `[8,4,4]` windows, splitting active slip mask $\Delta$ into chart-translated check `AFT` plus nullspace shift `UN` (`returned = AFT ^ UN`) locks **all `255/255` nonzero slip masks across all `128` `(section, horizon)` charts** with replay guard `epoch_id > last_epoch_id`.
4. In a delayed feedback loop $u_t = e_t - g d_t$ (lag $\tau = 4$, gain $g = 17/25$), flushing the stale lag buffer to $\kappa e_t$ ($\kappa = 5/6$) whenever raw update flips polarity ($u_t e_t \le 0$) contracts error monotonically from `540` to `< 1/2` with **`0` overshoot**.
5. Two relaxation systems ($K_2$ at rate `-2`, $K_8$ at rate `-8`) sharing identical static equilibrium ($E = 5/2$) and instantaneous crossing $t^* = \ln(16)/6$ separate cleanly via $\frac{d}{dt}\log k(t)$ and interior variance (`1/2` vs. `1/8`), while singular conditioning checks exact rational range compatibility $R_{\mathrm{range}} = v_A - C_{AA} C_{AA}^+ v_A = 0$ with zero synthetic ridge noise.

**Proof.**
1. $\lvert \varepsilon_k - \varepsilon_{k-1} \rvert \le \lvert \varepsilon_k \rvert + \lvert \varepsilon_{k-1} \rvert \le 2J$, while telescoping $\sum_{k=1}^K r_k = (t_K - t_0 - KP)$ cancels bounded $\varepsilon_k$ as $O(J/K) \to 0$.
2. Write $x = qm + r$ ($0 \le r < m$): $\lfloor bx/m \rfloor = bq + \lfloor br/m \rfloor = b\lfloor x/m \rfloor + \lfloor b(x\bmod m)/m \rfloor$.
3. Every $\Delta \in \mathbb{F}_2^8 \setminus \{0\}$ decomposes uniquely as $\Delta = \mathrm{AFT} \oplus \mathrm{UN}$ with $\mathrm{UN} \in \ker H_8$, so $\mathrm{AFT} \oplus \mathrm{UN} = \Delta$ across all `255` masks and all `128` chart shifts.
4. Flushing whenever $u_t e_t \le 0$ replaces any sign-reversing lag term with $\kappa e_t$ ($0 < \kappa < 1$), ensuring $0 < e_{t+1}/e_t \le \kappa < 1$ at every crossing and eliminating overshoot identically.
5. Differentiating $k_r(t) = \frac{1}{4} e^{-rt}$ gives $\frac{d}{dt}\log k_r(t) = -r \in \{-2, -8\}$; a linear system $C_{AA} w = v_A$ is consistent iff $v_A \in \operatorname{im}(C_{AA}) \iff v_A - C_{AA} C_{AA}^+ v_A = 0$. $\blacksquare$

*Failing twin:* Check-only parity misses all `15/15` valid-word slips; un-flushed lag-4 feedback at $g = 17/25$ diverges past `540`. (*Verified:* `retime_8lane_untime_window`, `observe_8lane_integer_ticks`, `decompose_jitter_vs_drift_and_carry`, `stabilize_delayed_feedback_not_flush`, `audit_continuous_lag_and_chiral_jitter` — Suites `45, 46`.)

---

### Theorem III.6 — Three-Trial Projective Möbius Inversion, Pivoted Thiele Fractions & Degree-$d$ Power Scaling
**Statement.**
1. Any non-degenerate homographic ratio $y = (ax + b)/(cx + d)$ is uniquely inverted at target $T$ from three distinct samples $(x_0, y_0), (x_1, y_1), (x_2, y_2)$ in one exact cross-ratio step:
   $$[y_0, y_1; y_2, T] = [x_0, x_1; x_2, x] \quad\Longrightarrow\quad x = \frac{Q_T x_1 - P_T x_0}{Q_T - P_T},$$
   where $P_T = (y_0 - y_2)(y_1 - T)(x_1 - x_2)$ and $Q_T = (y_0 - T)(y_1 - y_2)(x_0 - x_2)$, exposing exact pole $x_\infty$ ($T \to \infty$) and saturation asymptote $y_\infty$ ($x \to \infty$) in $\mathbb{P}^1(\mathbb{Q})$.
2. Argmax-pivoted Thiele continued fractions reconstruct any reduced rational function $P(x)/Q(x)$ of degree $[p/q]$ from $p + q + 1$ pole-free samples over $\mathbb{Q}$.
3. On any homogeneous degree-$d$ equation $\sum w_j (c_j x)^d = T$, integer trial $x_{\mathrm{trial}} = \operatorname{lcm}(\operatorname{den}(c_j))$ makes $y_{\mathrm{trial}} = \sum w_j (c_j x_{\mathrm{trial}})^d \in \mathbb{Z}$ and solves $x = x_{\mathrm{trial}} (T / y_{\mathrm{trial}})^{1/d}$ cleanly over $\mathbb{Q}$.

**Proof.** $\mathrm{PGL}_2(\mathbb{Q})$ acts strictly transitively on ordered triples in $\mathbb{P}^1(\mathbb{Q})$ and preserves the cross-ratio $[u_0, u_1; u_2, u_3] = \frac{(u_0 - u_2)(u_1 - u_3)}{(u_0 - u_3)(u_1 - u_2)}$ identically; solving $[y_0, y_1; y_2, T] = [x_0, x_1; x_2, x]$ linearly for $x$ yields $(Q_T x_1 - P_T x_0)/(Q_T - P_T)$. Uniqueness of rational interpolation follows from $\deg(P_1 Q_2 - P_2 Q_1) \le p + q$ vanishing at $p + q + 1$ points. Scaling homogeneity pulls $s^d$ out of $\sum w_j (c_j x_{\mathrm{trial}} s)^d = s^d y_{\mathrm{trial}} = T$. $\blacksquare$

*Failing twin:* 2-trial linear secant misses the pole $5/2$ and saturation $3/2$ of $(3x + 2)/(2x - 5) = 25/4$. (*Verified:* `projective_mobius_aha`, `thiele_rational_aha`, `homogeneous_power_aha` — Suite `50`.)

---

### Theorem III.7 — $2^k - 1$ Operator Cube, Curved 2-Jet Acceleration Inversion & Two-Plane Optical Curl
**Statement.**
1. Perturbing a $k$-factor noncommutative product $\prod_{i=1}^k (A_i + \Delta A_i) - \prod_{i=1}^k A_i$ expands exactly into all $2^k - 1$ nonempty subset interactions $\sum_{\varnothing \neq M \subseteq \{1..k\}} T_M$ (`7` directions at $k = 3$), paired with Boolean Möbius polarization $\Xi_S = \sum_{T \subseteq S} (-1)^{\lvert S \setminus T \rvert} F(T)$.
2. Under a smooth coordinate chart $y = \Phi(x)$ with Jacobian $J = D\Phi(x)$ and second-derivative bilinear map $K[v, v] = D^2\Phi(x)[v, v]$, velocity and acceleration transform as $w = J v$ and $b = J a + K[v, v]$, forcing exact acceleration inversion $a = J^{-1}(b - K[J^{-1} w, J^{-1} w])$ (subtracting $K[v, v]$ **before** applying $J^{-1}$).
3. Cascading two thin optical planes with deflection matrices $U_1, U_2$ separated by distance $b$ yields compound Jacobian $A = I - U_1 - U_2 + b U_2 U_1$, whose antisymmetric curl $A - A^T = b(U_2 U_1 - U_1 U_2) = b[U_2, U_1]$ is strictly nonzero whenever $[U_2, U_1] \neq 0$.

**Proof.** Distributing the product over $\{A_i, \Delta A_i\}$ produces one term per subset $M \subseteq \{1..k\}$; subtracting $M = \varnothing$ leaves $2^k - 1$ terms. Differentiating $y(t) = \Phi(x(t))$ twice by the chain rule gives $\dot{y} = J \dot{x}$ and $\ddot{y} = J \ddot{x} + K[\dot{x}, \dot{x}]$; solving for $\ddot{x}$ yields $J^{-1}(\ddot{y} - K[\dot{x}, \dot{x}])$. For symmetric $U_1, U_2$, $(A - A^T) = b(U_2 U_1 - U_1^T U_2^T) = b[U_2, U_1]$. $\blacksquare$

*Failing twin:* Applying naive $J^{-1} b$ drops $J^{-1} K[v, v]$; additive thin-lens sums drop $b[U_2, U_1]$; frozen detectors return `0` on $y = x^2$ across `0 -> 1`. (*Verified:* `noncommutative_operator_cube`, `multilinear_boolean_cube_polarization`, `invert_2jet_curved_chart_and_contacts` — Suite `51`.)

---

### Theorem III.8 — Rational Cayley $\mathrm{SO}(3,\mathbb{Q})$ Parametrization, Abelian-Blind Loops & Alternate-Tree Fault Recovery
**Statement.**
1. For every rational Gibbs vector $u \in \mathbb{Q}^3$ with skew matrix $[u]_\times$, the float-free Cayley transform
   $$R(u) := (I + [u]_\times)(I - [u]_\times)^{-1} \in \mathrm{SO}(3, \mathbb{Q})$$
   is strictly orthogonal with $\det R(u) = +1$, and recovers $u$ from any $R$ with $\det(I + R) \neq 0$ via $[u]_\times = (R - I)(R + I)^{-1}$.
2. On a directed graph with edge matrices $T_e \in G$ ($\mathrm{SO}(3,\mathbb{Q})$ or $\mathrm{Aff}(1,\mathbb{Q})$) and rooted spanning forest $F$ giving vertex gauges $g_v$, each chord $c = (u, v)$ carries loop holonomy $H_c := g_v^{-1} T_c g_u$. Loops such as `[Rx(90), Ry(90), Rx(-90), Ry(-90)]` have zero abelian vector sum `(0, 0, 0)` yet nonzero holonomy $H_c \neq I_3$.
3. On a 2-edge-connected graph with a single faulted edge $e^*$, replacing $e^*$ in $F$ by any witness chord $c$ whose holonomy is tripped forms an uncorrupted alternate forest $F_{\mathrm{alt}}$, recovering the exact matrix fault $\Delta = T_{e^*}^{\mathrm{obs}} (T_{e^*}^{\mathrm{true}})^{-1}$ across all `6/6` edges of $K_4$.

**Proof.** Since $[u]_\times^T = -[u]_\times$ commutes with $(I \pm [u]_\times)^{-1}$, $R(u)^T R(u) = (I - [u]_\times)(I + [u]_\times)^{-1}(I + [u]_\times)(I - [u]_\times)^{-1} = I_3$ and $\det R(u) = \det(I + [u]_\times)/\det(I - [u]_\times) = +1$. If a single edge $e^*$ is corrupted, every chord cycle not containing $e^*$ closes ($H_c = I$), while every chord cycle containing $e^*$ trips ($H_c \neq I$). Removing $e^*$ and inserting a tripped chord produces a fault-free spanning forest $F_{\mathrm{alt}}$, giving exact $T_{e^*}^{\mathrm{true}} = g_v^{\mathrm{alt}} (g_u^{\mathrm{alt}})^{-1}$ and exact $\Delta = T_{e^*}^{\mathrm{obs}} (T_{e^*}^{\mathrm{true}})^{-1}$. $\blacksquare$

*Failing twin:* Abelian vector summing cancels `[Rx(90), Ry(90), Rx(-90), Ry(-90)]` to `(0, 0, 0)`, hiding real 3D rotational curvature. (*Verified:* `cayley_so3_rational`, `nonabelian_graph_holonomy` — Suite `52`.)

---

### Theorem III.9 — Positional Radix as Check Matrix & $K \ge 4$ Multi-Eye Sightline Error Correction
**Statement.**
1. Positional representation of any signed integer $x \in \mathbb{Z}$ in radix $b \ge 2$ obeys the sectioned check $\mathcal{H}_b(d, q_L; x) := x - \sum_{j=0}^{L-1} d_j b^j - q_L b^L = 0$ with carry 2-cocycle $d_j(x+y) = d_j(x) + d_j(y) + c_j - b c_{j+1}$, and infinite two's-complement check $H_\infty(x+y) \oplus H_\infty(x) \oplus H_\infty(y) = H_\infty(C(x, y))$.
2. Observing a 3D point $(X, Y, Z)$ from $K \ge 4$ calibrated pinhole viewpoints at distinct baselines $B_1, \dots, B_K$ defines triple epipolar checks
   $$s_{ijk} := (B_k - B_j) u_i - (B_k - B_i) u_j + (B_j - B_i) u_k = 0 \qquad \bigl(u_m = (X - B_m)/Z\bigr),$$
   forming a linear code of minimum distance $d_{\min} = K - 1 \ge 3$. Any single broken viewpoint $c$ is uniquely identified as the sole index whose complement triples vanish, recovering exact fault $e_c = s_{ijk}/\mathrm{coeff}_c$ and exact $(X, Y, Z)$ with `0` $L^2$ smear, rescuing single-eye occlusions, and collapsing binocular ghost ties ($U : 2 \to 0$).

**Proof.**
1. Direct Euclidean expansion of $x = \sum d_j b^j + q_L b^L$ and carry propagation $d_j(x) + d_j(y) + c_j = d_j(x+y) + b c_{j+1}$ establish both identities.
2. Substituting $u_m = (X - B_m)/Z$ into $s_{ijk}$ gives $((B_k - B_j)(X - B_i) - (B_k - B_i)(X - B_j) + (B_j - B_i)(X - B_k))/Z = 0$ identically. Every triple not containing faulty eye $c$ stays `0`, while every triple containing $c$ equals $\mathrm{coeff}_c \cdot e_c \neq 0$, yielding exact single-eye repair (`d_min = K - 1 >= 3`) and eliminating false depth ghosts once $K \ge 3$. $\blacksquare$

*Failing twin:* $K = 2$ viewpoints leave ghost ties ($U = 2$); two faulty viewpoints exceed $\lfloor (d_{\min} - 1)/2 \rfloor = 1$: most such pairs are flagged as ambiguous, but, as in any distance-3 code, a pair whose faults cancel in the one check that leaves out a third eye is "repaired" onto that third eye (`+1` on eye `0` with `+6/7` on eye `1` is repaired at eye `2`). (*Verified:* `base_as_h_in_tophat`, `visual_spatial_qec_scene`, `collatz_visual_spatial_scene` — Suite `54`.)

---

### Theorem III.10 — Square-Root-Free Jacobi Bond-Flux Chain, Sturm Three-Count Timing & Jacobi–Thiele Pole Isomorphism
**Statement.** Given any symmetric finite atomic measure $\mu = \sum_{j=1}^M \frac{w_j}{2}(\delta_{+x_j} + \delta_{-x_j})$ ($x_1 > \dots > x_M > 0$, $w_j > 0$, $\sum w_j = 1$):
1. The square-root-free monic orthogonal recurrence $p_{n+1}(t) = t p_n(t) - b_n p_{n-1}(t)$ ($b_n = h_n / h_{n-1}$) terminates at $p_{2M}(t) = \prod_{j=1}^M (t^2 - x_j^2)$, with bond flux $f_k(a) := a p_k(a) p_{k-1}(a) / h_{k-1}$ obeying exact site population $f_k + f_{k+1} = a^2 p_k(a)^2 / h_k$, reciprocal Stieltjes sum $\sum_{k=1}^n 1/f_k(a) = q_n^{(2)}(a)/(a p_n(a))$, and three-count timing $K(a) = z_n(a) + g_n(a) + t_n(a)$ (keeping unresolved tail $t_n$ explicit).
2. Evaluating $L(u) = \sum_{j=1}^M w_j / (u - x_j^2) = q_{2M}^{(2)}(\sqrt{u})/(\sqrt{u}\, p_{2M}(\sqrt{u}))$ at $2M + 1$ pole-free squared probes $u_i$ and passing $\{(u_i, L(u_i))\}$ to pivoted `thiele_rational_aha` reconstructs $L(u)$ identically over $\mathbb{Q}(u)$ and recovers all $M$ squared magnitudes $\{x_1^2, \dots, x_M^2\}$ as the exact denominator roots.

**Proof.** Because $\mu$ has $2M$ atoms $\pm x_j$, $p_{2M}(t) = \prod_{j=1}^M (t^2 - x_j^2)$ vanishes identically on $\operatorname{supp}(\mu)$, terminating the chain ($h_{2M} = 0$). Using $t p_k = p_{k+1} + b_k p_{k-1}$ at $t = a$ yields $f_k + f_{k+1} = (a p_k/h_k)(p_{k+1} + b_k p_{k-1}) = a^2 p_k(a)^2 / h_k$. The Casorati–Wronskian identity $q_k^{(2)} p_{k-1} - q_{k-1}^{(2)} p_k = h_{k-1}$ telescopes $\sum_{k=1}^n 1/f_k = q_n^{(2)}/(a p_n)$. Finally, a reduced $[M-1/M]$ rational function has $2M$ projective parameters and is therefore uniquely determined over $\mathbb{Q}(u)$ by any $2M + 1$ pole-free samples, forcing pivoted Thiele interpolation to match $L(u)$ and recover $\{x_j^2\}$ identically. $\blacksquare$

*Failing twin:* Truncating the Jacobi chain without tracking $t_n$ drops tail capacity; evaluating fewer than $2M + 1$ Thiele probes under-determines $\{x_j^2\}$. (*Verified:* `moments_to_jacobi_chain`, `jacobi_bond_flux_sexton`, `spectral_sturm_pade_thiele_bridge` — Suites `55, 59`.)

---

### Theorem III.11 — Nine Exact $\mathbb{Z}/\mathbb{Q}$ Harmonic Perspective Laws
**Statement.** Over exact integer/rational arithmetic, nine geometric perspective laws hold simultaneously (laws 1, 2, 3, 6 and 9 with a computed failing twin; laws 4, 5 and 7 as worked witnesses; law 8 as its own contrast):
1. **Overlapping Gluing & Loop Flip:** Consistent local flat views satisfy $\tau_{\gamma\beta} \circ \tau_{\beta\alpha} = \tau_{\gamma\alpha}$ on triple overlaps; handoff sign products $\prod \operatorname{sgn}\det J_{\beta\alpha} = \pm 1$ detect one-sided twists.
2. **Flat-View Stretch Tensor ($M = g^{-1} J^T J$):** Relative stretch $M$ separates size ($\det M$), shape defect ($M - \frac{\operatorname{tr} M}{d} I_d$), and distance defect ($M - I_d$); keeping both shape and size forces $M = I_d$ (already flat).
3. **Three Complementary Views of $S^2(\mathbb{Q})$:** Opposite-pole stereographic views $(x,y,z) = (\frac{2u}{1+r^2}, \frac{2v}{1+r^2}, \frac{r^2-1}{1+r^2})$ glued by inversion $(u/r^2, v/r^2)$ with $\lambda^2 = 4/(1+r^2)^2$; central straight-path view $(x/z, y/z)$ tearing at $z = 0$; equal-area wrapping ($\det M = 1$).
4. **Seam Shortcuts vs. Hidden Full Turns:** Wrapping seam steps into $(-P/2, P/2]$ minimizes periodic displacement; dually, $H(u) = 6u^5 - 15u^4 + 10u^3$ ($H(0)=0, H(1)=1, H'=H''=0$ at $\{0,1\}$) inserts $k \in \mathbb{Z}$ full turns invisibly to sampled endpoint positions, speeds, and accelerations.
5. **Corner-Gap Balance & Dual Swap:** Measuring full circle as `1` turn, $\sum_v (1 - \sigma_v) = \chi = V - E + F$, conserved identically under face-vertex swap $(V^*, E^*, F^*) = (F, E, V)$.
6. **Sightline Crossing & Blind Ring:** Two sightlines fix a point iff $\det[d_0, d_1] \neq 0$; three-landmark angle sightings fail strictly on the circumcircle $\det[x_i^2 + y_i^2, x_i, y_i, 1] = 0$.
7. **Shifting Weighted Anchor Kernel:** For moving weights ($\sum w_i = 1, \sum \dot{w}_i = 0$), $\dot{b} = \sum w_i v_i + \sum \dot{w}_i(x_i - b)$ leaves an exact rational $(2N - 2 - 2d)$-dimensional family of unresolved weight histories invisible to $(b, \dot{b})$ alone.
8. **Boundary-Drawing Majority Reversal:** Regrouping `9` fixed occurrences (`4/9` global share) into two transverse `3`-zone partitions flips regional majorities (`2–1` vs. `1–2`) with zero underlying change.
9. **Spanning-Forest Route Agreement:** On a graph of typed view maps, parallel routes agree iff all fundamental chord loops close; unclosed loops return exact typed discrepancy vectors.

**Proof.** Each of the nine laws follows directly by exact rational algebra:
1. On $U_\alpha \cap U_\beta \cap U_\gamma$, $\tau_{\gamma\beta}(\tau_{\beta\alpha}(p)) = (\varphi_\gamma \circ \varphi_\beta^{-1})(\varphi_\beta \circ \varphi_\alpha^{-1}(p)) = \varphi_\gamma(\varphi_\alpha^{-1}(p)) = \tau_{\gamma\alpha}(p)$; multiplying Jacobians around a closed chart loop multiplies $\operatorname{sgn}\det J_{\beta\alpha} \in \{\pm 1\}$.
2. If $M = \lambda I_d$ (zero shape defect) and $\det M = \lambda^d = 1$ (zero size defect) on positive-definite $M$, then $\lambda > 0$ forces $\lambda = 1$, hence $M = I_d$.
3. Direct squaring verifies $(2u)^2 + (2v)^2 + (r^2 - 1)^2 = (1 + r^2)^2$ ($r^2 = u^2 + v^2$), and replacing $(u, v)$ by $(u/r^2, v/r^2)$ negates $z$ while fixing $(x, y)$.
4. Differentiating $H(u) = 6u^5 - 15u^4 + 10u^3$ gives $H'(u) = 30u^2(1-u)^2$ and $H''(u) = 60u(1-u)(1-2u)$, both vanishing at $u \in \{0, 1\}$, so $k \cdot H(u)$ adds $k$ full turns with zero change to endpoint values, velocities, or accelerations.
5. Each $k$-gon face contributes $(k - 2)/2$ full turns of interior angles; summing across all $F$ faces using $\sum k_f = 2E$ gives $\sum_v \sigma_v = E - F$, hence $\sum_v(1 - \sigma_v) = V - E + F = \chi$, unchanged by $(V, E, F) \mapsto (F, E, V)$.
6. Four planar points $(x_i, y_i)$ satisfy a nontrivial circle/line equation $a(x^2 + y^2) + bx + cy + d = 0$ iff the $4 \times 4$ matrix $[x_i^2 + y_i^2,\, x_i,\, y_i,\, 1]$ is singular ($\det = 0$).
7. Imposing $\sum w_i = 1, \sum \dot{w}_i = 0, \sum w_i x_i = b \in \mathbb{Q}^d, \sum (w_i v_i + \dot{w}_i x_i) = \dot{b} \in \mathbb{Q}^d$ imposes $2 + 2d$ linear equations on $2N$ rational unknowns $(w, \dot{w})$, leaving exact kernel dimension $2N - 2 - 2d$ whenever rows have full rank (`4` at $N = 5, d = 2$).
8. On the `3x3` binary grid `((1,1,0), (1,0,1), (0,0,0))` (`4/9` total ones), row grouping gives counts `(2, 2, 0)` (`2–1` majority of `1`s) while column grouping gives `(2, 1, 1)` (`1–2` minority of `1`s).
9. Fixing a spanning forest $T$ uniquely defines a tree route between any two connected nodes; any parallel route differs from the tree route by a product of fundamental chord loops, so all parallel routes agree iff every chord loop closes. $\blacksquare$

*Failing twins:* Non-conformal stretch fails shape defect; off-ring point `(6, 6)` breaks circumcircle determinant `0`; swapped gluing order breaks triple cocycle. (*Verified:* `verify_nine_harmonic_perspective_laws`, `analyze_flat_view_stretch`, `check_three_landmark_blind_ring`, `compute_moving_anchor_weight_kernel` — Suites `62, 64, 65`.)

---

### Theorem III.12 — Two Blind Moment Towers, Neighbor-Gap Equipoise ($e = 2gR$), One-Way Continuous Seam & Cauchy–Binet Hankel Law
**Statement.**
1. **Two Blind Moment Towers + Source Positivity:** For even-weight Hankel matrix $H_n^{(0)} = (\sum w_r t_r^{i+j})$ and odd-shifted $H_n^{(1)} = (\sum w_r t_r^{i+j+1})$: positive real atoms `(1, 1/2, 1/3, +1/5)` pass both ($H^{(0)} \succ 0, H^{(1)} \succ 0$); signed real atoms `(1, 1/2, 1/3, -1/5)` pass $H^{(0)}$ and fail $H^{(1)}$; a conjugate pair `(1, 1/2, 1/3 + i/5, 1/3 - i/5)` fails both. Intersecting both towers with source positivity fixes every atom's sign.
2. **Neighbor-Gap Equipoise vs. the Rest & Closed Meeting-Time Law:** For any polynomial $F(x) = (x - a)(x - b)\prod_{k \neq a,b}(x - x_k)$ with simple rational roots ($a < b$, $\Delta = b - a$, $g = (\Delta/2)^2$), external rest $R := \sum_{k \neq a,b} ((a - x_k)(b - x_k))^{-1}$ obeys the exact source-only identity (listing **zero** external roots):
   $$e := 2 g R = 1 - \frac{\Delta}{4}(v_b - v_a), \qquad v(r) := \frac{F''(r)}{F'(r)}, \qquad \frac{dg}{d\tau} = 2(1 - e) = 2 - 4 g R.$$
   Holding $R$ at its $\tau = 0$ value integrates $dg/d\tau = 2 - 4gR$ to $g(\tau) = \frac{1}{2R}(1 - (1 - e)e^{-4R\tau})$, giving closed meeting time
   $$\tau^* = \frac{\ln(1 - e)}{4 R} = \frac{g}{2 e}\ln(1 - e) \quad (e < 1; \text{ no meeting for } e \ge 1, \text{ governed by exact rational closure margin } 1 - e),$$
   reducing to the free value $-g/2$ as $e \to 0$ when the dispersed rest $R$ is dropped. Between two heat times $0 \to \tau$, relaxing each initial zero to the nearest surviving zero defines the **two-time landing map** — a lossless split $(q, s, r)$ across time where the landing is the reading, each collected block is a tie fiber, and start-time dependence is the section shift.
3. **One-Way Continuous Signed-Zero Seam (`g -> 0+` vs. `g -> 0-`):** Under backward heat evolution $(\partial_\tau + \partial_{xx}) P_\tau = 0$, $P_\tau(x) = (x - c)^2 - g(\tau)$ with $g(\tau) = g_0 + 2\tau$ passes smoothly through $g = 0$ with constant slope $dg/d\tau = +2 > 0$ and $e = 2 g R = 0$ identically at $g = 0$ regardless of all external roots — joining real roots ($g > 0$, `+0`) and conjugate pairs ($g < 0$, `-0`) across a tear-free one-way seam.
4. **Cauchy–Binet Substance $\times$ Relation Determinant:** For any weighted atoms $\{(t_j, w_j)\}$:
   $$\det H_n^{(0)} = \sum_{\lvert S \rvert = n} \Bigl(\prod_{j \in S} w_j\Bigr) \prod_{i < j \in S} (t_i - t_j)^2.$$
   Positive real atoms keep every term positive; an off-axis conjugate pair $a \pm ib$ contributes exact negative squared difference $(2ib)^2 = -4b^2$, flipping $\det H_n^{(0)} < 0$ strictly when off-axis relations outweigh the real surplus (exact witness: real `(0, 10)` + conjugate `5 ± ib` gives $\det H_2 = 200 - 8 b^2$, `+72` at $b = 4$ vs. `-88` at $b = 6$).

**Proof.**
1. By part (4), $\det H_4^{(0)} = (\prod w_r)\prod_{p<q}(t_p - t_q)^2 > 0$ for all distinct real $t_r$ with $w_r > 0$ regardless of sign, whereas $\det H_4^{(1)} = (\prod w_r t_r)\prod_{p<q}(t_p - t_q)^2$ flips sign iff an odd number of $t_r$ are negative; a conjugate pair introduces factor $(2ib)^2 < 0$, making both determinants negative.
2. Logarithmic differentiation at any simple root $r$ gives $v(r) = F''(r)/F'(r) = 2\sum_{j \neq r} \frac{1}{r - x_j}$. Subtracting $v_a$ from $v_b$:
   $$v_b - v_a = \frac{4}{\Delta} + 2\sum_{k \neq a,b}\Bigl(\frac{1}{b - x_k} - \frac{1}{a - x_k}\Bigr) = \frac{4}{\Delta} - 2\Delta \sum_{k \neq a,b} \frac{1}{(a - x_k)(b - x_k)} = \frac{4}{\Delta} - 2\Delta R.$$
   Multiplying by $\Delta/4$ gives $\frac{\Delta}{4}(v_b - v_a) = 1 - \frac{\Delta^2}{2} R = 1 - 2 g R = 1 - e$, hence $e = 1 - \frac{\Delta}{4}(v_b - v_a)$ identically. Solving the linear constant-$R$ ODE $dg/d\tau + 4Rg = 2$ with $g(0) = e/(2R)$ yields $g(\tau) = \frac{1}{2R}(1 - (1 - e)e^{-4R\tau})$, which vanishes iff $1 - e > 0$ at $\tau^* = \ln(1 - e)/(4R) = \frac{g}{2e}\ln(1 - e)$, converging to $-g/2$ as $e \to 0$.
3. Differentiating $P_\tau(x) = (x - c)^2 - g(\tau)$ yields $\partial_\tau P_\tau + \partial_{xx} P_\tau = -g'(\tau) + 2 = 0 \Rightarrow g'(\tau) = +2$; at $g = 0$, $e = 2(0)R = 0$ for every finite $R$.
4. Factor $H_n^{(0)} = V W V^T$ where $V_{ij} = t_j^i$ ($0 \le i < n$) and $W = \operatorname{diag}(w_j)$, and apply the Cauchy–Binet formula together with the Vandermonde determinant $\det(V_S) = \prod_{i < j \in S}(t_j - t_i)$. $\blacksquare$

*Failing twins:* Dropping source positivity leaves the signed-atom tie open; flipping the sign of $(v_b - v_a)$ breaks $e = 1 - \frac{\Delta}{4}(v_b - v_a)$ on every pair; increasing $b$ from `4` to `6` flips $\det H_2$ from `+72` to `-88`. (*Verified:* `verify_continuous_seam_and_hankel_substance_relation` — Suite `63`.)

---

### Theorem III.13 — Three Exact Cross-Face Bridges (Thiele–Seam–Hankel Discriminant, Rational Stretch–Curl Identity & Pointwise Shear $\Gamma_m = 0$)
**Statement.** Three cross-face bridges unite rational interpolation, continuous seams, Hankel positivity, flat-view geometry, and periodic deconvolution purely over $\mathbb{Z}/\mathbb{Q}$ with zero floating-point arithmetic and zero square roots:
1. **Exact $\mathbb{Q}[u]$ Thiele–Equipoise–Cauchy–Binet Seam Discriminant:** Consider a symmetric pair of atoms crossing the continuous `+0/-0` seam at center $c > 0$ with half-gap squared $g \in \mathbb{Q}$ ($g > 0$: real pair $\pm(c \pm \sqrt{g})$; $g = 0$: double root $\pm c$; $g < 0$: off-axis conjugate quadruple $\pm(c \pm i\sqrt{-g})$), weighted by $w_0 > 0$, alongside $r$ distinct external real atoms $\pm x_j$ ($x_j^2 \neq c^2$, weights $w_j > 0$). In squared variable $u = t^2$, the Stieltjes transform is strictly rational over $\mathbb{Q}(u)$:
   $$L_g(u) = \frac{w_0\bigl(u - (c^2 + g)\bigr)}{Q_{\mathrm{pair}}(u)} + \sum_{j=1}^r \frac{w_j}{u - x_j^2}, \qquad Q_{\mathrm{pair}}(u) := u^2 - 2(c^2 + g)u + (c^2 - g)^2.$$
   - Pivoted Thiele reconstruction from $2(r + 2) + 1$ rational probes $u_k \in \mathbb{Q}$ recovers $Q_{\mathrm{pair}}(u)$ identically for all $g \neq 0$ with exact discriminant $\operatorname{disc}_u(Q_{\mathrm{pair}}) = 16 c^2 g$ (`> 0` on-axis `+0`, `< 0` off-axis `-0`), recovering $g = \operatorname{disc}_u/(16 c^2)$ and $c^2$ purely in $\mathbb{Q}$; at $g = 0$, numerator and denominator cancel $(u - c^2)$, an exact pole–zero cancellation that drops the degree `[r+1 / r+2] -> [r / r+1]` with $\operatorname{disc}_u = 0$ and backward-heat slope $\frac{d}{d\tau}\operatorname{disc}_u = 32 c^2 > 0$.
   - The top $u$-moment Hankel determinant ($M = r + 2$) factors identically over $\mathbb{Q}$ as
     $$\det H_M^{(u)} = \Bigl(\frac{w_0}{2}\Bigr)^2 \Bigl(\prod_{j=1}^r w_j\Bigr) \cdot \underbrace{16 c^2 g}_{\operatorname{disc}_u(Q_{\mathrm{pair}})} \cdot \Bigl(\prod_{j=1}^r Q_{\mathrm{pair}}(x_j^2)\Bigr)^2 \cdot \prod_{1 \le a < b \le r} (x_a^2 - x_b^2)^2,$$
     forcing $\operatorname{sgn}(\det H_M^{(u)}) = \operatorname{sgn}(\operatorname{disc}_u(Q_{\mathrm{pair}})) = \operatorname{sgn}(g)$ identically.
2. **Exact $\mathbb{Q}$ Stretch–Curl–Orientation Split of Flat-View Jacobians:** For any square rational Jacobian $J \in \mathbb{Q}^{d \times d}$ against source metric $g$, symmetric stretch $M = g^{-1} J^T J$ is blind to orthogonal rotations while skew curl $W = g J - J^T g$ is blind to symmetric stretches/shears and reflections. On Euclidean $2 \times 2$ views ($J = \begin{pmatrix} a & b \\ c & d \end{pmatrix}$, $g = I_2$), $(M, W, \det J)$ satisfy two exact square-root-free identities:
   $$\operatorname{tr}(J)^2 + \det(W) = \operatorname{tr}(M) + 2\det(J), \qquad (a - d)^2 + (b + c)^2 = \operatorname{tr}(M) - 2\det(J),$$
   separating all five regimes cleanly over $\mathbb{Q}$ (`identity_isometry`, `pure_rotation_isometry` where $M = I_2, \det J = +1, W \neq 0$, `orientation_reversing_isometry` where $M = I_2, \det J = -1, W = 0$, `symmetric_stretch_no_curl`, and `combined_stretch_and_curl`).
3. **Why Periodic Base-Shear Unblinding ($b' = b + m h$) Is Carry-Free (Pointwise $\Gamma_m = 0$ Bridge):** By Theorem III.1,
   $$\Phi_m((b + mh)r)(a) - \Phi_m(br)(a) = h r - \Gamma_m(br,\, mhr,\, a) = h r - \bigl(\Phi_m(br)(a) - \Phi_m(br)(\sigma_{mhr}(a))\bigr).$$
   Because $v = mhr$ is a multiple of $m$, cyclic shift $\sigma_{mhr}(a) = (a + mhr) \bmod m = a$ is the identity at every offset $a$, forcing **pointwise** $\Gamma_m(br, mhr, a) \equiv 0$ across all $m^2$ pairs $(r, a)$ (strictly stronger than period-sum cancellation $\sum_a \Gamma_m = 0$) and making $Y'_a - Y_a = h \sum_r r c_r$ exactly linear with zero carry distortion.

**Proof.**
1. Write $u_\pm = c^2 + g \pm 2c\sqrt{g}$ (or $c^2 + g \pm 2ic\sqrt{-g}$ for $g < 0$). Then $u_+ + u_- = 2(c^2 + g)$, $u_+ u_- = (c^2 + g)^2 - 4c^2 g = (c^2 - g)^2$, and $\frac{1}{u - u_+} + \frac{1}{u - u_-} = \frac{2(u - (c^2 + g))}{u^2 - 2(c^2 + g)u + (c^2 - g)^2}$, yielding $L_g(u) \in \mathbb{Q}(u)$ and $\operatorname{disc}_u(Q_{\mathrm{pair}}) = 4(c^2 + g)^2 - 4(c^2 - g)^2 = 16 c^2 g$. At $g = 0$, $Q_{\mathrm{pair}}(u) = (u - c^2)^2$ cancels $(u - c^2)$ against the numerator, dropping the reduced rational degree by `1`. Applying Cauchy–Binet to the $M$-atom $u$-Hankel matrix produces $(u_+ - u_-)^2 = 16 c^2 g$ times $\prod_j ((x_j^2 - u_+)(x_j^2 - u_-))^2 = \prod_j Q_{\mathrm{pair}}(x_j^2)^2$ times the remaining weights and real squared differences.
2. Expanding $(a + d)^2 + (b - c)^2 = a^2 + b^2 + c^2 + d^2 + 2(ad - bc) = \operatorname{tr}(J^T J) + 2\det(J)$ and $(a - d)^2 + (b + c)^2 = \operatorname{tr}(J^T J) - 2\det(J)$ establishes both identities identically over $\mathbb{Q}$.
3. Since $m \mid mhr$, $(a + mhr) \bmod m = a$ for every $a \in \{0..m-1\}$, so $\Gamma_m(br, mhr, a) = \Phi_m(br)(a) - \Phi_m(br)(a) = 0$ identically; multiplying by $c_r$ and summing over $r$ yields $Y'_a - Y_a = h \sum_r r c_r$ independently of $a$. $\blacksquare$

*Failing twins:* (1) Substituting wrong center $c + 1$ breaks $\operatorname{disc}_u = 16 c^2 g$ for every $g \neq 0$; (2) metric-only stretch $M = I_2$ cannot distinguish identity `[[1,0],[0,1]]`, rotation `[[3/5,-4/5],[4/5,3/5]]`, and reflection `[[3/5,4/5],[4/5,-3/5]]`; (3) a non-multiple shift $\delta$ ($m \nmid \delta$, with $m \nmid b$; e.g. $\delta = 1$ at $m = 6$, $b = 2$) preserves period-sum $\sum_a \Gamma_m = 0$ yet produces `12` nonzero pointwise carries $\Gamma_m \neq 0$, distorting individual bin differences. (*Verified:* `audit_spectral_seam_thiele_discriminant`, `analyze_flat_view_stretch`, `verify_shear_zero_gamma_bridge` — Suites `64, 65`.)

---

## Part V — Face IV: Complete Proofs for Closure, Calibration Duality, Anti-Topography & 18 Safeguards

### Theorem IV.1 — Double-Annihilator Calibration, Cyclotomic Shunts (`N_d` vs. `R_d`), Type-Free Bilinear Profiling & Pairwise-Safe 3-Way Schur Failure
**Statement.**
1. For any linear calibration $A \ell = b$ over $\mathbb{Q}^n$, permitted changes $\ker(A)$ and indirect invariant tests $\operatorname{row}(A)$ satisfy exact double-annihilation $(\ker A)^\perp = \operatorname{row}(A)$ and $\operatorname{row}(A)^\perp = \ker(A)$. Arithmetically, period-6 factors $(A, B, C, D) = (b-1, b+1, b^2+b+1, b^2-b+1)$ satisfy $A+B+D = C$, $BD - AC = 2$, $(AC)(BD) = b^6 - 1$, and integral left-invertible $B_7 : \mathbb{Z}^4 \to \mathbb{Z}^7$ obeys $\operatorname{im}(B_7) \bmod 2 = \ker H_3$.
2. For every $d \ge 1$, the normalized cyclotomic shunt $N_d(X) := (\Phi_d(X) - \Phi_d(1))/(X - 1)$ lies strictly in $\mathbb{Z}[X]$ ($N_6(X) = X$, $P_6(b) + 1 = (b + 1)^2$), whereas raw shunt $R_d(X) := (\Phi_d(X) - 1)/(X - 1)$ equals $N_d(X) + (\Phi_d(1) - 1)/(X - 1)$ and lies in $\mathbb{Z}[X]$ iff $\omega(d) \ge 2$ (tearing at $d = 1$ and prime powers $d = p^a$).
3. Probing any black-box bilinear map $Q$ on unit impulses $(i, j)$ extracts type-free $(\operatorname{Eq}, \operatorname{Im}, \operatorname{Miss})$ without bitfield priors, exposing hidden control bits as strict image containments $\operatorname{Im}(A) \subsetneq \operatorname{Im}(B)$.
4. For correlation matrix $C_F = (1 - \rho) I_3 + \rho J_3$ at $\rho = -1/5$ and coupling $v^2 = 32/125$, every 2-way Schur complement is strictly positive ($+9/25 > 0$) while the 3-way Schur complement is strictly negative ($-7/25 < 0$) — an irreducible 3-way obstruction invisible to every pairwise check.
5. Moving pins obey $d_{i\mid q} = d_{i\mid p} - d_{q\mid p}$; moving frames $y = C_t x$ obey covariant derivative $D_t y = \dot{y} - (\dot{C}_t C_t^{-1}) y = C_t \dot{x}$; and the `5` defect families (`Biases, Canaries, Pitfalls, Cleaves, Shunts`) form an orthogonal basis of $\{0, 1\}^5$.

**Proof.**
1. By rank-nullity, $\dim \operatorname{row}(A) + \dim \ker(A) = n$ and $\operatorname{row}(A) \subseteq (\ker A)^\perp$, forcing equality; applying $(\cdot)^\perp$ twice returns $\ker(A)$. Direct expansion checks $A+B+D=C$, $BD - AC = 2$, and $H_3 B_7 \equiv 0 \pmod 2$.
2. By the factor theorem in $\mathbb{Z}[X]$, $(X - 1) \mid (\Phi_d(X) - \Phi_d(1))$ unconditionally; since $\Phi_1(1) = 0$, $\Phi_{p^a}(1) = p$, and $\Phi_d(1) = 1 \iff \omega(d) \ge 2$, the tear term vanishes iff $\omega(d) \ge 2$.
3. Every pair of impulses uniquely probes $Q(e_i, e_j)$ without assuming output encoding.
4. $C_F$ has positive eigenvalues $1 + 2\rho = 3/5$ and $1 - \rho = 6/5$. Every 2-subset gives $1 - 2 v^2/(1+\rho) = 1 - (64/125)/(4/5) = +9/25 > 0$, while the full triple gives $1 - 3 v^2/(1 + 2\rho) = 1 - (96/125)/(3/5) = -7/25 < 0$.
5. Differentiating $y = C_t x$ gives $\dot{y} = \dot{C}_t x + C_t \dot{x} = (\dot{C}_t C_t^{-1}) y + C_t \dot{x}$. $\blacksquare$

*Failing twin:* Raw shunt $R_{p^a}(X)$ leaves a non-polynomial pole; pairwise-only checks miss the `-7/25` 3-way failure. (*Verified:* `calibration_not_not_and_period_six_bridge`, `cyclotomic_shunts_and_blind_modes`, `type_free_bilinear_trace_calibration`, `reciprocal_andnot_twill_and_boundary_schur`, `moving_pin_covariant_five_family_and_falsifiers` — Suite `58`.)

---

### Theorem IV.2 — Sequential Residual-Product Closure & Zero-Silo `PRCTCarrier` Transport
**Statement.** Let $L : X \to Y$ be a linear or affine observation map and $Q_1, \dots, Q_k : Y \to X$ be partial right inverses with returned defect operators $E_j := I_Y - L Q_j$. Define composite lift $Q^{[1]} := Q_1$ and $Q^{[j]} := Q^{[j-1]} + Q_j E_{j-1} \cdots E_1$.
1. The exact remaining defect obeys the sequential operator product
   $$I_Y - L Q^{[k]} = E_k E_{k-1} \cdots E_1 =: P.$$
2. Exact closure occurs across three ascending levels: Immediate ($P = 0$), Finite-Step Nilpotent ($P^m = 0$), and Invertible ($I_Y - P$ invertible, giving exact global lift $Q^* = Q^{[k]}(I_Y - P)^{-1}$); whenever $I_Y - P$ is singular, target $y$ admits a solution only if $\lambda(y) = 0$ for every dual fixed mode $\lambda \in \ker(I_Y - P^*)$.
3. Threading one exact-rational `PRCTCarrier` across arbitrary blade chains $C_j = \mathrm{Absorb}(B_j(C_{j-1}))$ preserves exact rational typing and lineage across all `21` blades while enforcing live edge-bound checks inside graph solves.

**Proof.** Induct on $k$. Base case $k = 1$: $I_Y - L Q^{[1]} = E_1$. Step $k - 1 \to k$:
$$I_Y - L Q^{[k]} = (I_Y - L Q^{[k-1]}) - L Q_k (E_{k-1} \cdots E_1) = (I_Y - L Q_k)(E_{k-1} \cdots E_1) = E_k \cdots E_1.$$
If $I_Y - P$ is invertible, then $L Q^* = L Q^{[k]}(I_Y - P)^{-1} = (I_Y - P)(I_Y - P)^{-1} = I_Y$. If $y = (I_Y - P) z$ and $\lambda \in \ker(I_Y - P^*)$, then $\lambda(y) = ((I_Y - P^*)\lambda)(z) = 0$. $\blacksquare$

*Failing twin:* Feeding a target $y$ with $\lambda(y) \neq 0$ for some $\lambda \in \ker(I_Y - P^*)$ trips the dual fixed-mode obstruction; swapping non-commuting $Q_1, Q_2$ alters $E_2 E_1$. (*Verified:* `PRCTCarrier`, `PRCTSwissMultitool.synthesize` — Suites `59, 60`.)

---

### Theorem IV.3 — Scene-Local Exclusion-Tie Adjunction (Rest), Non-Dual Commutator (Motion) & Self-Unfolding Fixpoint
**Statement.** For observers $S \subseteq \mathcal{O}$ and states $K \subseteq X$, define tie kernel $\mathrm{Tie}(S) := \{v \in X : \forall h \in S,\, h(v) = 0\}$ and invariant annihilator $\mathrm{Excl}(K) := \{h \in \mathcal{O} : \forall v \in K,\, h(v) = 0\}$.
1. **Rest Closure:** $(\mathrm{Tie}, \mathrm{Excl})$ is an antitone Galois connection obeying $\mathrm{Excl} \circ \mathrm{Tie} \circ \mathrm{Excl} = \mathrm{Excl}$ and $\mathrm{Tie} \circ \mathrm{Excl} \circ \mathrm{Tie} = \mathrm{Tie}$, unifying rational conservation $(\ker A)^\perp = \operatorname{row} A$, the `30 -> 172` Fano Moore closure lattice + `64` discriminators, relational precipitation $\Delta E = -\Delta U$, and cyclotomic blind-mode ideals (including $d = 1$ zero-drift jitter $\Phi_1(z) = z - 1 \mid P_r(z)$).
2. **Motion Generation:** Operational complement and boundary step do not commute (`+2` modular step, odd mirror carry-flip `-2`, remainder carry coboundary $\kappa_M - \kappa_W$), driving exact transitions and dimensional lifts.
3. **Finite-State Fixed-Point Dispatch (`PRCTWhole.unfold`):** Given an input file path (`.json/.csv/.tsv/.jsonl`) or inline payload, the engine checks the flat Delta-Cancellation gate first and dispatches a finite-state fixed-point loop over an explicit finite catalog of residual analyzers, marking each visited residual class closed so execution terminates in $\le \text{max\_rounds}$ steps — returning either exact collapsed invariants or an explicit minimal external discriminator (handling both phantom-join and clean lossless tables cleanly).

**Proof.**
1. $K \subseteq \mathrm{Tie}(S) \iff \forall v \in K, \forall h \in S, h(v) = 0 \iff S \subseteq \mathrm{Excl}(K)$, which forces antitonicity, extensivity, and triple-composition idempotence across all four domain pairings. For zero-drift residuals ($\sum r_k = 0$), $P_r(1) = \sum r_k = 0 \iff (z - 1) \mid P_r(z)$.
2. Proven by Theorems II.9(2), II.10(1), and II.13(1).
3. Because the fiber-kind catalog is finite and `visited_kinds` prevents re-entry under `max_rounds`, the queue empties in finitely many steps. $\blacksquare$

*Failing twin:* Clean lossless 6-column tables and live JSON/CSV file paths are verified directly alongside phantom-join and edge-bound failing twins. (*Verified:* `not_nt_galois_self_closure_audit`, `PRCTWhole.unfold`, `reveal_from_nots_and_nts` — Suites `60, 61, 63, 74`.)

---

### Theorem IV.4 — Anti-Topography Law (Positive Structure From Negative Renditions + Dispersed Whole)
**Statement.** Across relational tables, graphs, periodic shifts, rational roots, and spectral seams:
1. Whenever a positive form $P$ is already uniquely determined by its **negative rendition** (forbidden combinations $N(\Omega)$, zero-cycle checks $C_{\mathrm{fund}} y$, annihilators $\ker A$, boundary zeros $F = 0$, or denominator poles) together with **dispersed input from the whole** (complement pairing, cut connectivity $\lambda(G)$, full-period multiple shear $b' = b + mh$, external rest $R$, or dispersed rational probes), introducing an added smoothing, closure, or local-approximation topography $T$ is strictly unnecessary and actively degrades exactness:
   - *Tables:* positive-only conjunction closure adds `+28` hallucinated words on `[7,4,3]` vs. `0` under complement-paired negative exclusions.
   - *Networks:* least-squares $L^2$ projection smears a single `+5` fault on $K_4$ into `(0, 29/8, 51/8, 25/2)` vs. exact `(0, 3, 7, 10)` (`0` smear) under negative cycle checks + dispersed cut connectivity ($\lambda(K_4) = 3$).
   - *Periodic shifts:* non-multiple shift $\delta = 1$ at $m = 6$ injects `12` nonzero pointwise carries vs. `0` pointwise carries ($\Gamma_m \equiv 0$) under full-period shear $b' = b + mh$.
   - *Roots & Seams:* dropping dispersed rest ($R = 0$) biases every pair with $R \neq 0$, whereas at the continuous seam $g = 0$, the squared-variable Stieltjes function automatically **sheds** `1` rational degree instead of adding structure.
2. **Non-Vacuous Separation:** When a genuine non-flat or rotational obstruction survives after exhausting negative rendition + dispersed whole (such as a pure rotation `[[3/5, -4/5], [4/5, 3/5]]` with $W \neq 0$, curved 2-jet acceleration $K[v,v] \neq 0$, or non-abelian $\mathrm{SO}(3,\mathbb{Q})$ loop $H_c \neq I_3$), `check_topography_necessity` returns `MINIMAL_SURVIVING_RESIDUAL_ONLY`, retaining strictly that minimal obstruction rather than blindly flattening it.

**Proof.**
1. Each of the five dissuasion cases follows directly from the exact identities already proved in Theorems I.6 (`28 -> 0` complement pairing), III.3 ($2w < \lambda(G) \implies$ unique `0`-smear decoding vs. $L^2$ smear), III.13(3) (pointwise $\Gamma_m(br, mhr, a) = 0$ vs. nonzero carries when $m \nmid \delta$), III.12(2) ($e = 2gR = 1 - \frac{\Delta}{4}(v_b - v_a)$), and III.13(1) (factor cancellation $(u - c^2)$ at $g = 0$).
2. On $J = I_2$, distance defect $M - I_2 = 0$, skew curl $W = 0$, and $\det J = +1 > 0$ hold simultaneously (`DISSUADE_ADDED_TOPOGRAPHY`); on $J = \begin{pmatrix} 3/5 & -4/5 \\ 4/5 & 3/5 \end{pmatrix}$, $M = I_2$ yet $W = \begin{pmatrix} 0 & -8/5 \\ 8/5 & 0 \end{pmatrix} \neq 0$, tripping `MINIMAL_SURVIVING_RESIDUAL_ONLY`. $\blacksquare$

*Failing twin:* Replacing $I_2$ with rotation `[[3/5, -4/5], [4/5, 3/5]]` (or feeding curved 2-jet $K[v,v] \neq 0$ / non-abelian $H_c \neq I_3$) flips the gate from `DISSUADE_ADDED_TOPOGRAPHY` to `MINIMAL_SURVIVING_RESIDUAL_ONLY`, proving the gate separates gratuitous topography from genuine irreducible obstructions. (*Verified:* `check_topography_necessity`, `audit_anti_topography_principle` — Suites `66, 74`.)

---

### The Eighteen Structural Safeguards (Grouped by Operational Risk)
- **Scene & Typing Guards (Face I):** `1.` Downstream consensus blindness ($\operatorname{Eq}(q) \subseteq \operatorname{Eq}(f \circ q)$) · `7.` Whole-footprint absence pressure · `8.` Keep all five oppositions strictly disjoint · `13.` $O(n)$ partition kernels & lazy counting without listing · `16.` Explicit scope guards on every lens.
- **Discrete & Arithmetic Guards (Face II):** `2.` Preserve between-step $\nabla = u - 2v + w$ · `4.` Use nonzero discrepancy as exact coordinate locator (`192/192` $\pm 2$ carry flips) · `5.` No premature snapping or position-erasing XOR folds (`Wind13` ordered weights) · `9.` No independent per-prime splitting (breaks at $63 = 2^6 - 1$) · `17.` **No forced midpoint symmetrization** ($c(q-c)/4 = 0 \iff c \in \{0, q\}$; midpoint $c = q/2$ injects $q/4$ bias).
- **Geometry & Dynamics Guards (Face III):** `6.` Zero-aggregate conservation trap (in the author's separate runs, a stretch sum of `-0.24` hid terms from `-0.74` to `+0.78`) · `10.` Strict operation order (`FIRST -> NEXT`: subtract $K[v,v]$ before $J^{-1}$, center before scaling) · `12.` Loop-zero balance vs. edge-length bounds · `14.` Single flat view & seam-tear trap ($M = g^{-1} J^T J$, hidden turns) · `15.` Anchor-pinning, blind-ring & boundary-drawing reversal trap.
- **Verification & Parsimony Guards (Face IV):** `3.` Neutralization testing (`ABSORBED`, `DISPLACED`, `REFUSED`, `NO-NEUTRALIZER`) · `11.` Keep structural, transport, and semantic validity gates (plus bound-free proof vs. finite check) strictly separate, and pair every gate with a failing twin · `18.` **Dissuade gratuitous added topography** (`check_topography_necessity`: never pile on models, smoothing, or approximations when Negative Rendition + Dispersed Whole already fix the positive form; keep strictly the minimal surviving residual when an obstruction remains).

---

## Part VI — Unified 21-Blade Engine, Silicon Extension Suites (67–74), Eleven Playbooks & Complete CLI Reference

All `21` computational blades in `relative_perspectives` share one exact-rational `PRCTCarrier`, feed into the unified `analyze()` / `showcase()` front door, and remain callable through both `python3 -m relative_perspectives` and [`PRCT_TOOL_a1.py`](../PRCT_TOOL_a1.py).

### Additional Verification Suites `67–74` (`THE ONE` + number-format engines)

| Suite | Subsystem / Theorem Verified | Failing-Twin Separation |
|---:|:---|:---|
| `67` | **Carrier-Bias Gate & `Wind13Codec`** | Snapping the high byte of a BF16 word (sign and exponent bits) to its nearest `[7,4,3]` codeword changes the value by a relative `2^128 - 1` at worst on the sample; the exponent-preserving `Wind13` lattice stays within `1/17`. A one-step increment `0x3F7F -> 0x3F80` flips all `8` bits of the low byte for a value change of `256/255`. |
| `68` | **Monotone `GapNotSpaceCodec`** | Exact gap reconstruction (`y_x = y_0 + x + sum gaps[k]`); unsorted/duplicate sequence fails cleanly at encode time. |
| `69` | **`GF16ZeroByteECC` (`RS(15, 11)` over GF(16))** | Corrects every single-nibble (`225`) and every double-nibble (`23,625`) corruption, checked exhaustively. Beyond the radius the suite shows one triple error flagged `UNCORRECTABLE` and one decoded to a different codeword, as distance `5` allows. |
| `70` | **Exact `ExactDotF40` dot product & Certified Early Exit** | Signed tail trit preserves fixed-point boundary residual; sound envelope pruning vs. tight non-pruned envelope. |
| `71` | **Associative `MersenneTessLocalizer` ($2^{61}-1$)** | The hash of a concatenation equals the associative combination of the parts' hashes; given the clean copy, range bisection returns the changed byte positions. |
| `72` | **Four-Face `BoundedContextEngine`** | Four hand-chosen illustrations, not tests on unseen data: ambient contrast on a hub placed along the mean direction; `1.000x` `EpochInverse` paging; the reflected and unreflected rotations give different scores; exact `D_j` eviction keeps the outlier. |
| `73` | **Zero-`sympy` Collatz Operator Dissolution** | Exact $\mathbb{Z}[x, q]$ commutator $2(q - 1)$ separates commutative `q = 1` from `q = 3` (`+4`) and `q = 5` (`+8`), separating power-of-two XOR from composite `m = 24`. |
| `74` | **Unified `ObservationPacket`, `analyze()` & `showcase()`** | Runs all `8` showcase modalities and checks their persistence classes (`CLOSED`, `REPAIRABLE`, `INCOMPATIBLE`) and carrier kinds. The packet balance (`FOR + AFT + UN == WHOLE` or `FOR ^ AFT ^ UN == WHOLE`) holds by construction in most modalities, since the remainder is defined as what the view and lift leave; it is bookkeeping, not a separate finding. |

```mermaid
flowchart TD
    IN["Any Input (File Path, JSON, CSV, Equation, Graph, Residuals, Ticks, Bytes, BF16, Collatz)"] --> GATE["Direct-Contact & Carrier-Bias Gate"]
    GATE --> Q{"Open Tie Fiber Queue Nonempty?"}
    Q -->|Pop Fiber| CUT["Apply Transverse Cut / Horizon Decimation / Lift (Factor E_j = I - L Q_j)"]
    CUT -->|U -> 0| COL["COLLAPSED -> Rest Ledger (ObservationPacket Verified)"]
    CUT -->|Survives| LIFT["LIFT -> Higher-Space Fiber (Non-Flat Defect Only)"]
    CUT -->|Unseparable Here| IRR["IRREDUCIBLE -> Exact Minimal External Discriminator"]
    COL --> Q
    LIFT --> Q
    IRR --> Q
    Q -->|Queue Empty| FIX["Certified Fixpoint (+0 != -0, Non-Inline Curvature & All 18 Safeguards)"]
```

### The 21 Zero-Silo Blades (`PRCTSwissMultitool`)
| # | Blade | Face | Core Mathematical Capability | Primary Exact Output |
|---:|:---|:---:|:---|:---|
| `1` | `block` | II | Shifted threshold array $\Phi_m(d)(h)$ & Helly-2 intervals | Hermite $\sum_h \Phi_m = d$, carries, exact brackets |
| `2` | `aha` | II/III | Integer-trial linear, Möbius, Thiele & degree-$d$ power solver | Exact $\mathbb{Q}$ roots, poles, saturation asymptotes |
| `3` | `appose` | II | Apposed remainders & `+2` non-commuting complement step | $V + V_{\mathrm{app}} = x$, $r + r_{\mathrm{app}} = m - 1$, $\Delta E = -\Delta U$ |
| `4` | `directionality` | II | All-way odd crossing parity vs. even paired placement | $c_h(U) \equiv \lvert U \rvert \pmod 2$, `14` cosets vs. `56` bases |
| `5` | `table` | I | Multi-view roles, minimal probes, forbidden tuples & certainty | Roles, hitting sets, guarded target certainty ($I_{t,\mathrm{eq}}$) |
| `6` | `cleave` | I | Continuous quantization + intra-bin threshold seam splitter | Lossless $\operatorname{Hol}_{(a,b)}(x) = (a(x), b(a(x)) - x)$ |
| `7` | `views` | I | Split-view natural-join phantom detector & collider auditor | Irredundant repair views (`0` phantoms handled cleanly) |
| `8` | `series` | III | Zero-sum $S_n$ centering, confluent jets, Schur & poles | Weights $1 + E_i/\bar{E}$, orthogonal $r_{\mathrm{ret}}$, exact poles |
| `9` | `mesh` | III | Rational Hodge–Helmholtz, cographic faults & edge bounds | Node potentials $\phi$, `0`-smear fault bonds, bound guard |
| `10` | `tomography` | I/III | Float-free $\mathbb{Q}[z]$ base shear & Dirichlet carry kernel | $O(m)$ sheared inverse, $\operatorname{tr}(T_+^{-1}) = 1$ |
| `11` | `timing` | III | Arrival jitter, 8-lane slip lock, static ties & lag flush | `255/255` slip lock, `0`-overshoot delayed contraction |
| `12` | `arena` | II | 4-way byte codec, `4,096` router, `EpochInverse` & Golay | Unique $q_{\mathrm{sec}}$, `1.000x` $O(1)$ read, 3-bit Golay |
| `13` | `jet` | III | $2^k - 1$ operator cube, curved 2-jets & optical curl | $a = J^{-1}(b - K[v,v])$, Möbius $\Xi_S$, $b[U_2, U_1]$ |
| `14` | `nonabelian` | III | Rooted-tree gauge holonomy & Cayley $\mathrm{SO}(3,\mathbb{Q})$ | Rational $R(u)$, Wilson loops $H_c$, single-fault $\Delta$ |
| `15` | `unfreeze` | I/III | General $b^m - 1$ rings, `3:8` lag & tropical tie creases | Sub-cycle folds, lower-hull breakpoints ($U_{\mathrm{trop}} \ge 1$) |
| `16` | `relate` | I | Confluent cyclic fixpoints & inspectable `[8,4,4]` learner | Unique arc-support fixpoint, exact count tables |
| `17` | `vision` | III | $K \ge 4$ sightline error correction ($d_{\min} = K-1$) & radix-as-check | Exact `(X,Y,Z)`, single-eye repair, ghost collapse $2 \to 0$ |
| `18` | `flux` | III | Square-root-free Jacobi bond-flux & Sturm 3-count timing | $f_k + f_{k+1} = a^2 P_k^2$, $K = z_n + g_n + t_n$, class twists |
| `19` | `seked` | II | Three-modulus reciprocity, `[4,2,3]` & `CRT(8,9) = 72` | Remainder carry $\kappa_M - \kappa_W$, `72`-syndrome product code |
| `20` | `extension` | II | `10`-class reachability, `2,048` punctures & `172` Fano lattice | Depth-2 closure, `64` discriminators, overlapping `P + Q = I` |
| `21` | `calibrate` | IV | Double-annihilator $(\ker A)^\perp = \operatorname{row} A$, shunts & profiling | $N_d \in \mathbb{Z}[X]$, type-free `Eq/Im/Miss`, `10/10` falsifiers |

### Eleven Pen-and-Paper + CLI Playbooks

1. **Unified ONE Analysis & Silicon Engines:** Route any input automatically via `analyze` or run all 8 silicon/algebraic showcases together.
   - `python3 -B -O -m relative_perspectives showcase --summary`
   - `python3 -B -O -m relative_perspectives analyze collatz --summary`
   - `python3 -B -O -m relative_perspectives silicon --summary`
2. **Tabular Records & Minimal Probes:** Keep duplicate rows, separate `CONSTANT` / `ADDRESS` / `READER`, compute minimal hitting sets and forbidden tuples, and check target certainty on closed finite $I_{t,\mathrm{eq}}$.
   - `python3 -B PRCT_TOOL_a1.py synthesize-scene clinic.csv --target outcome --pins a=1,b=0 --nkots`
3. **Split Database Views & Phantom-Join Repair:** Subtract base table $R$ from natural join $\bowtie_k \pi_{V_k}(R)$ and cover every phantom row with minimal disagreement transversals.
   - `python3 -B PRCT_TOOL_a1.py repair-views joint.csv --views '{"AB":["a","b"],"BC":["b","c"],"AC":["a","c"]}'`
4. **Residuals, Quantizers & Rational Schur Splits:** Center via $p_i = n z_i - \sum z_k$, wrap quantizers losslessly via $\operatorname{Hol}_{(a,b)}(x) = (a(x), b(a(x))-x)$, and split covariance via $B = C P^T (P C P^T)^{-1}$.
   - `python3 -B PRCT_TOOL_a1.py analyze-residuals "10,12,15,9,11,14,13,16,10,22"`
   - `python3 -B PRCT_TOOL_a1.py wrap-cleave "-7/3,0,11/5,19/4" --mode quantize --step 1/3`
5. **Sensor Meshes, Zero-Smear Cut Faults & Edge-Bound Guards:** Compute chord holonomies $s = C_{\mathrm{fund}} y$, subtract minimal-support faults ($2w < \lambda(G)$), and pass `--edge-bounds` to catch vertex clock biases even when cycle curl vanishes.
   - `python3 -B PRCT_TOOL_a1.py holonomy-mesh --num-vertices 4 --edges '[[0,1,3],[1,3,7],[0,2,7],[2,3,8],[1,2,4]]' --locate-faults`
   - `python3 -B PRCT_TOOL_a1.py holonomy-mesh --edges '[[0,1,11],[1,2,-9],[0,2,2]]' --edge-bounds '1,1,2'` *(outputs `exact_conservative: true`, `cycle_consistent_but_metric_impossible: true`, `2` bound violations)*
6. **Periodic Base-Shear Tomography & Cross-Instrument Bijection:** Test $\gcd_{\mathbb{Q}[z]}(P_{m,b}, z^m - 1) = 1$, unblind via sheared base $b' = b + mh$, or check $\ker(f) = \ker(g)$ across aligned tables.
   - `python3 -B PRCT_TOOL_a1.py cyclotomic-shear --m 12 --b 3 --bounds "7:0:10,10:0:7,11:2:6"`
   - `python3 -B PRCT_TOOL_a1.py reciprocal-match a.csv b.csv --col-a reading --col-b code`
7. **Arrival Jitter, 8-Lane Cycle Slips & Zero-Overshoot Delayed Control:** Separate predecessor jitter $r_k \in [-2J, +2J]$, out-of-order swaps ($\Delta t_k < 0$), full-turn slips, and flush lag buffers on `u_t * e_t <= 0`.
   - `python3 -B PRCT_TOOL_a1.py timing-jitter --ticks -5,98,195,402,495 --period 100 --jitter-bound 8 --delay-tau 4 --lag-and-chiral`
8. **Binary/Ternary Streams, `EpochInverse` & Golay `[24,12,8]`:** Pack `1.000x` $O(1)$-seekable streams via zero-syndrome resets, decode 3-bit Golay errors, or run `CRT(8, 9) = 72`.
   - `python3 -B PRCT_TOOL_a1.py automaton-4096 --audit-all`
   - `python3 -B PRCT_TOOL_a1.py automaton-256 --byte 0x5A --hops "0x15,0x63,0x2F"`
9. **Post-Linear Inversion, Non-Abelian Loops & Tropical Creases:** Invert homographic ratios in 3 trials, subtract $K[v,v]$ before $J^{-1}$, repair single $\mathrm{SO}(3,\mathbb{Q})$ faults, and locate lower-hull tropical breakpoints.
   - `python3 -B PRCT_TOOL_a1.py aha "(3*x + 2)/(2*x - 5) = 25/4"`
   - `python3 -B PRCT_TOOL_a1.py nonlinear --mobius --thiele --jet --nonabelian --unfreeze --tropical --fixpoint`
10. **Multi-Eye Sightline Error Correction & Spectral/Calibration Engines:** Repair single broken cameras via $s_{ijk} = 0$, compute monic Jacobi bond-flux chains, check normalized shunts $N_d$, and audit `EM` / Schur boundaries.
    - `python3 -B PRCT_TOOL_a1.py vision --x 27 --y -5 --fault-cam 2 --fault-delta 5/3`
    - `python3 -B PRCT_TOOL_a1.py engines --flux --seked --extension --calibrate`
11. **Anti-Topography Gate, Exact $\mathbb{Z}/\mathbb{Q}$ Flat-View Stretch+Curl, Blind Rings, Moving Anchors, Equipoise, Hankel, Seam Discriminant & Shear Bridge (`perspective`) + Sequential Unfolding (`reveal`):** Test whether Negative Rendition + Dispersed Whole already fixes a structure before adding topography (`--anti-topography`), or evaluate user-supplied Jacobians $J$, 3-landmark blind rings, moving-anchor velocity tables, rational roots, real/conjugate weighted atoms, Thiele–Seam–Hankel discriminants, or pointwise shear bridges directly in exact $\mathbb{Z}/\mathbb{Q}$ — append `--summary` to any command for a concise terminal verdict, or import cleanly via `import relative_perspectives as rp`.
    - `python3 -B PRCT_TOOL_a1.py perspective --anti-topography --summary`
    - `python3 -B PRCT_TOOL_a1.py perspective --stretch-j '[["3/5","-4/5"],["4/5","3/5"]]' --seam-center 3 --seam-g 2,0,-2 --shear-bridge 6:2:1 --summary`
    - `python3 -B PRCT_TOOL_a1.py perspective --stretch-j '[[2,0],[0,"1/2"]]' --blind-ring '[[5,0],[0,5],[-5,0]]' --observer '[3,4]' --equipoise-roots '-3,-1,0,2,5' --hankel-atoms '0,10' --hankel-conj '[[5,6,1]]' --summary`
    - `python3 -B PRCT_TOOL_a1.py reveal --purify-contacts --horizon-decimation --harmonic-perspectives --summary`
    - `python3 -B PRCT_TOOL_a1.py reveal data.json --summary`
    - `python3 -B PRCT_TOOL_a1.py cowork data.csv --target outcome --summary`

### Complete CLI Reference (`26` Commands, All Supporting `--summary`)
- **Unified ONE Front Door & Silicon:** `analyze [INPUT]`, `silicon`, `showcase`, `self-test [--json | --summary]`
- **Core, Catalog & Unfolding:** `reveal [INPUT_OR_FILE]`, `cowork <INPUT>`, `multitool` (alias `swiss`), `catalog [--face I..IV] [--disambiguate R|epoch|im|negation|roles|all]`, `glossary [TERM] [--text]`, `audit-cleaves`
- **Face I (Relational & Views):** `synthesize-scene <FILE>`, `repair-views <FILE> --views JSON`, `reciprocal-match <A> <B>`, `wrap-cleave <DATA>`
- **Face II (Discrete, Arithmetic & Streams):** `aha <EXPR>`, `appose`, `automaton-256`, `automaton-4096`
- **Faces III–IV (Networks, Geometry, Timing, Sightlines & Calibration):** `analyze-residuals <DATA>`, `holonomy-mesh`, `perspective`, `cyclotomic-shear`, `timing-jitter`, `postlinear` (alias `nonlinear`), `vision`, `engines` (aliases `disk-engines`, `hunt`)

### Runtime Verification & Scope Boundary
`python3 -B -O -m relative_perspectives self-test --summary` (or `python3 -B PRCT_TOOL_a1.py self-test --summary` or `import relative_perspectives as rp; rp.verify_all()`) runs **`74` suites (`40,935` checks)** using non-strippable `require()` checks — passing identically under `python3 -B` and `python3 -B -O` with zero external libraries. Empirical floating-point benchmarks live outside the exact $\mathbb{Z}/\mathbb{Q}$ core with explicit numerical precision budgets.
