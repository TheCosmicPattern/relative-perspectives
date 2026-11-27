# Operators Dissolved in the `#x+q` Structure, and the mod NOT field (`a1`)

A PRCT application: the arithmetic/bitwise operators `+ − * / % & ^ !` are each shown in their **native place**
inside the one Collatz-family relation, by exactly the PRCT discipline — **negative rendition** (the mod NOT /
carrier-relative complement) together with the **dispersed whole** (every `x` at once, and the positive↔negative
correlary). No added topography; the positive structure is fixed by its negative rendition and the whole.

Verifier: [`collatz_operators_dissolved.py`](collatz_operators_dissolved.py) — 8 exact `Z/Q` checks, zero floats, each
with a control that can fail. Grounds on the Operators atlas (`OP_02..OP_09`).

## The one relation

A `3x+q` shortcut orbit that returns carries the exact ledger `2^L · v = 3^k · v + C`, i.e. `μ·v = C` with
`μ = 2^L − 3^k`, barycenter `c = C/μ`. Every operator is a part of this one relation, not a tool applied to it:

| operator | atlas | native place in `#x+q` |
|---|---|---|
| `*` | OP_04 | the odd-step multiplier `3`; `M = 3^k` is `k` odd steps |
| `/` | OP_05 | the halving; `W = 2^L` is `L` halvings, floor quotient `x//2` |
| `+` | OP_03 | the offset `q` and the accumulated `C`; by the atlas bridge `x+y = (x⊕y) + 2(x&y)` |
| `&` | OP_06 | the carry fiber `2(x&y)` in `+`; the bit overlap of the `2^e−1` runs |
| `^` | OP_07 | the carry-free sum `x⊕y`; the literal bit pattern (`1, 101, 10001`), De Morgan dual of `&` |
| `−` | OP_02 | the correlary negation `x↦−x`: `F₃,₁(−x) = −F₃,₋₁(x)` (couples `3x+1 ↔ 3x−1` across sign) |
| `%` | OP_08 | the residue class `x mod 2^k` (the block determinant); kernel = the dropped winding `x//2^k` |
| `!` | OP_09 | the carrier-relative complement `K∖H = NOT(x) = −1−x`; the **mod NOT field** |

## The mod NOT field (`OP_08 %` + `OP_09 !`)

On `K = Z/mZ` (a field when `m` is prime), define the **carrier-relative complement**

```
NOT(x) = (m − 1) − x  ≡  −1 − x   (mod m).
```

It is an **involution** (`NOT∘NOT = id`, the OP_09 double-complement, valid while the carrier `K` is fixed), it is
exactly the **reflected remainder** `(m−1) − (n mod m)` of OP_08, and it has the single fixed point `(m−1)/2` (the
scene centre). This is the negative-rendition field: the positive residue and its complement are one object.

## The emergent uniqueness of `3x+1` (operator-level)

```
3 · NOT(x) + q  =  NOT(3x + q)  +  2(q − 1).
```

The odd step is **NOT-equivariant exactly at `q = 1`** (defect `0`); every other `q` leaves the defect `2(q−1)`,
which is precisely the `+` operator's residue (OP_03). So `3x+1` is the unique system whose odd step commutes with the
mod NOT — the reason its correlary negatives `{−1, −5, −17}` carry its cyclicality cleanly, while `3x+q` (`q≠1`)
carries an offset that shows up as extra cycles. The cycle minima read as the repunit `11` in the situationally
relative base `p = n−1`; the H relation `μ = 2^L − 3^k` selects them (e.g. `3x+5`: `2^5 − 3^3 = 5 = q`).

*This is mechanism and placement, combined with the Operators atlas and the `#x+q` correlary; it is not a proof of the
Collatz conjecture. The classical gate remains open.*
