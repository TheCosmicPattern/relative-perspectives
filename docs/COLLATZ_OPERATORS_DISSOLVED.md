# Operators Dissolved in the `3x+q` Structure, and the mod NOT Field

A PRCT application: the arithmetic and bitwise operators `+ − * / % & ^ !` are each shown in their **native place**
inside the one Collatz-family relation, by exactly the PRCT discipline: **negative rendition** (the mod NOT, the
carrier-relative complement) together with the **dispersed whole** (every `x` at once, and the positive ↔ negative
correlary). No added topography; the positive structure is fixed by its negative rendition and the whole.

Verifier: [`collatz_operators_dissolved.py`](../collatz_operators_dissolved.py), nine exact `Z/Q` checks with no
floating point and no third-party package: eight identities and counts (D1–D6, D4b, D5b) and the control CT, the
claim that can fail, whose failing twin is `q ≠ 1` (`python3 -B -O collatz_operators_dissolved.py`). The same computation is `relative_perspectives.discrete.dissolve_collatz_operators()`
and suite `73` of the self-test. The operator numbers `OP_02` to `OP_09` are those of the author's Operators atlas.

## The one relation

A `3x+q` shortcut orbit that returns carries the exact ledger `2^L · v = 3^k · v + C`, that is `μ·v = C` with
`μ = 2^L − 3^k`, barycenter `v = C/μ`. Every operator is a part of this one relation, not a tool applied to it:

| operator | atlas | native place in `3x+q` |
|---|---|---|
| `*` | OP_04 | the odd-step multiplier `3`; `M = 3^k` is `k` odd steps |
| `/` | OP_05 | the halving; `W = 2^L` is `L` halvings, floor quotient `x//2` |
| `+` | OP_03 | the offset `q` and the accumulated `C`; by the atlas bridge `x+y = (x⊕y) + 2(x&y)` (D1) |
| `&` | OP_06 | the carry fiber `2(x&y)` in `+`; the bit overlap of the `2^e−1` runs |
| `^` | OP_07 | the carry-free sum `x⊕y`; the literal bit pattern (`1, 101, 10001`), De Morgan dual of `&` |
| `−` | OP_02 | the correlary negation `x↦−x`: `F₃,₁(−x) = −F₃,₋₁(x)` (couples `3x+1 ↔ 3x−1` across sign) (D5) |
| `%` | OP_08 | the residue class `x mod 2^k` (the block determinant); kernel = the dropped winding `x//2^k` (D6) |
| `!` | OP_09 | the carrier-relative complement `K∖H = NOT(x) = −1−x`; the **mod NOT field** (D3) |

The ledger with the operators in place (D2): the cycle of `3x+5` through `19` has `k = 3` odd steps and `L = 5`
halvings, `W = 32`, `M = 27`, `C = 95`, so `32·19 = 27·19 + 95` and `μ = 2^5 − 3^3 = 5 = q`, giving `v = C/μ = 19`.

## The mod NOT field (`OP_08 %` + `OP_09 !`)

On `K = Z/mZ` (a field when `m` is prime), define the **carrier-relative complement**

```
NOT(x) = (m − 1) − x  ≡  −1 − x   (mod m).
```

It is an **involution** (`NOT∘NOT = id`, the OP_09 double complement, valid while the carrier `K` is fixed), it is
exactly the **reflected remainder** `(m−1) − (n mod m)` of OP_08, and for odd `m` it has the single fixed point
`(m−1)/2` (the scene centre) (D3). This is the negative-rendition field: the positive residue and its complement are
one object.

The bitwise complement inside a width, `(m − 1) ⊕ x`, is the same map **only when `m = 2^k`**; at `m = 24` the two
differ. Keeping both explicit keeps bit-width masking apart from modular arithmetic.

## The emergent uniqueness of `3x+1` (operator level)

```
3 · NOT(x) + q  =  NOT(3x + q)  +  2(q − 1).
```

Computed over `Z[x, q]` from the two operators, the difference has no `x` term (D4). The odd step is
**NOT-equivariant exactly at `q = 1`** (defect `0`); every other `q` leaves the defect `2(q−1)`, which is precisely the
`+` operator's residue (OP_03): at `x = 7`, `q = 5` leaves `8` (D4b); `q = 3` leaves `4` (the control CT). So `3x+1`
is the one system whose odd step commutes with the mod NOT, and its correlary carries its cycles cleanly: from every
start up to `2000` in size, `3x−1` on the positives reaches the cycles through `1, 5, 17`, and `3x+1` on the
negatives reaches the cycles through `−1, −5, −17`, the same cycles negated (D5b). For `q ≠ 1` the offset shows up as
further cycles, which the relation `μ = 2^L − 3^k` selects (D2: `3x+5`, `2^5 − 3^3 = 5 = q`).

*Open in the working notes:* the notes of 2026-11-26 read the cycle minima "as the repunit `11` in the situationally
relative base `p = n−1`". As written every integer `n` is `11` in base `n − 1`, so the sentence does not yet select
anything; the selection that is verified here is the ledger `μ = 2^L − 3^k`. What the repunit reading adds is kept as
an open question, not as a result.

*This is mechanism and placement, combined with the Operators atlas and the `3x+q` correlary; it is not a proof of the
Collatz conjecture. The classical question remains open.*
