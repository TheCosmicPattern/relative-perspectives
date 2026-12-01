# Modular-Complement Operator Placement in $3x + q$ (`collatz_operators_dissolved.py`)

A Relative Perspectives application: the standard arithmetic and bitwise operators `+ - * / % & ^ !` are placed in their native algebraic roles inside a single relation, applying exact **negative rendition** (modular carrier-relative complement $C_m(x) = (-1 - x) \bmod m$) together with the **dispersed whole** (polynomial evaluation across all $x$ simultaneously).

Two standalone, zero-external-dependency paths execute every check identically under `python3 -B` and `python3 -B -O` (with `sympy` completely removed):

- Standalone CLI script: [`collatz_operators_dissolved.py`](../collatz_operators_dissolved.py) (`python3 -B -O collatz_operators_dissolved.py`)
- Package & suite integration: `relative_perspectives.discrete.dissolve_collatz_operators()` and Suite `73` in [`relative_perspectives/verify.py`](../relative_perspectives/verify.py)

---

## The Single Trajectory Relation

A $3x + q$ shortcut orbit returning after $k$ odd branches and $L$ halvings obeys the exact integer balance:

$$2^L \cdot v = 3^k \cdot v + C \quad\Longleftrightarrow\quad \mu \cdot v = C \qquad (\mu := 2^L - 3^k),$$

with exact rational barycenter $v = C / \mu$. Each arithmetic or bitwise operator occupies a distinct structural role inside this identity:

| Operator | Structural Role in $3x + q$ | Exact Mechanism |
| :--- | :--- | :--- |
| `*` | Odd-step scaling | Multiplies by $3$ prior to carry accumulation ($M = 3^k$ across $k$ odd branches). |
| `/` | 2-adic halving reduction | Exact floor division $x // 2$ removing trailing zero valuations $W = 2^L$. |
| `+` | Shift & accumulated remainder offset | Adds odd offset $q$ and carry accumulation $C$, related bitwise via $x + y = (x \oplus y) + 2(x \mathbin{\&} y)$. |
| `&` | Binary carry overlap | Captures bit-carry intersections $2(x \mathbin{\&} y)$ and contiguous $2^e - 1$ runs. |
| `^` | Carry-free bitwise sum | XOR remainder modulo $2$; matches modular complement $C_m(x)$ **if and only if** $m = 2^k$. |
| `-` | Sign-mirror duality | Couples $3x + q$ and $3x - q$ across sign: $F_{3,q}(-x) = -F_{3,-q}(x)$. |
| `%` | Modular residue projection | Isolates finite residue classes modulo $m$ ($x \bmod 2^k$ parity gating) whose kernel records integer wrap count. |
| `!` | Carrier-relative complement | Maps $x \mapsto (-1 - x) \bmod m$ inside modulus $m$, swapping even and odd placement. |

---

## The Modular Complement Field (`mod_not_field`)

On $K = \mathbb{Z}/m\mathbb{Z}$, the carrier-relative complement is the exact involution:

$$C_m(x) := (m - 1 - x) \bmod m \equiv (-1 - x) \pmod{m}.$$

- $C_m(C_m(x)) = x$ identically for every $x \in \mathbb{Z}/m\mathbb{Z}$.
- Note the structural boundary separating base-$2$ bitwise complement from general modular complement: bitwise XOR `(~x) & (m - 1)` coincides with $C_m(x)$ **only when $m = 2^k$** (such as $m = 8$ or $m = 16$), and diverges on composite mixed-factor moduli such as $m = 24$ (since $24$ is not a power of two). Keeping both forms explicit prevents conflating bit-width masking with modular arithmetic.

---

## Uniqueness of $q = 1$ Under Complement Equivariance

Applying the odd affine step $x \mapsto 3x + q$ around $C(x) = -1 - x$ over exact $\mathbb{Z}[x, q]$ yields the commutator identity:

$$D_2(x, q) := \bigl(3 \cdot (-1 - x) + q\bigr) - \bigl(-1 - (3x + q)\bigr) = 2(q - 1).$$

- Over $\mathbb{Z}$ and $\mathbb{Z}/m\mathbb{Z}$ ($m = 24$), the odd branch commutes with carrier complement **if and only if $q = 1$** ($D_2 = 0$).
- Any non-unit odd offset $q \neq 1$ injects the nonzero residue defect $2(q - 1)$ (for example, $q = 3$ injects defect $+4$, failing twin verified alongside $q = 5$ injecting $+8$). That exact defect explains why sign-mirrored negative trajectories track cleanly in $3x + 1$ while $3x + q$ ($q \neq 1$) opens additional cycles tied to $\mu = 2^L - 3^k$ (such as $2^5 - 3^3 = 5$).

*Scope Note:* This establishes exact algebraic operator placement and equivariance defects inside the $3x + q$ carrier relation; it is not a claim solving the classical Collatz stopping conjecture.
