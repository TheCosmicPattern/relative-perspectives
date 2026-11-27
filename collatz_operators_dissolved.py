r"""The arithmetic/bitwise operators dissolved into their native place in the #x+q / correlary structure, combined with
PRCT (negative rendition + dispersed whole) and the Operators atlas, and the mod NOT field defined. Zero floats.

Each operator is shown where it shows up on its own (not a tool imposed), the same dissolution as the carriers:

  +  (OP_03)  the offset q / the accumulated C ; via the atlas bridge x+y = (x^y) + 2(x&y) = (x|y)+(x&y)
  -  (OP_02)  the correlary negation x -> -x : F_{3,1}(-x) = -F_{3,-1}(x)  (couples 3x+1 <-> 3x-1 across sign)
  *  (OP_04)  the odd-step multiplier 3 ; M = 3^k is k odd steps
  /  (OP_05)  the halving ; W = 2^L is L halvings, floor quotient x//2
  %  (OP_08)  the residue class x mod 2^L (the block determinant) ; kernel = winding x//2^L (dropped quotient)
  &  (OP_06)  the carry fiber in x+y (the 2(x&y) term) ; the bit overlap of the 2^e-1 runs
  ^  (OP_07)  the carry-free sum (x^y) ; the literal bit pattern (1,101,10001), De Morgan dual of &
  !  (OP_09)  the carrier-relative complement K\H = NOT(x) = -1-x ; the mod NOT field; commutes with the odd step iff q=1

MOD NOT FIELD (OP_08 % + OP_09 !): on K = Z/mZ (a field when m is prime), NOT(x) = (m-1) - x == -1 - x (mod m) is the
carrier-relative complement (K\H), an involution (double-complement returns, OP_09 section), equal to the reflected
remainder (m-1)-(n mod m) (OP_08). Its one fixed point is the center (m-1)/2.

THE EMERGENT UNIQUENESS (operator-level): 3*NOT(x) + q = NOT(3x+q) + 2(q-1). The odd step commutes with the mod NOT
EXACTLY at q=1; q!=1 leaves the defect 2(q-1) -- the + operator's residue. 3x+1 is the unique system whose odd step
is NOT-equivariant, which is why its correlary (the negatives -1,-5,-17) carries its cyclicality cleanly.

Type: D1-D6 DERIVED (exact identities, all x / all residues). Control CT can fail; failing twin is q!=1 in D4."""
import sympy as sp

ok_n = 0
def ok(tag, cond, msg):
    global ok_n
    print(f"[{'PASS' if cond else 'FAIL'}] {tag}: {msg}"); assert cond, tag; ok_n += 1

x, y, q, m, k, L, v = sp.symbols('x y q m k L v', integer=True)

# ---- D1: the atlas arithmetic-bitwise bridge grounds the + operator (dissolved into ^ and &) ----
import random
bridge = all((a + b) == (a ^ b) + 2*(a & b) == (a | b) + (a & b) for a, b in
             [(random.randint(0, 1<<20), random.randint(0, 1<<20)) for _ in range(2000)])
ok("D1", bridge,
   "+ dissolved (atlas bridge): x+y = (x^y) + 2(x&y) = (x|y)+(x&y) on 2000 pairs -- + (OP_03) is the carry-free sum ^ "
   "(OP_07) plus twice the carry fiber & (OP_06); the operators are not separate tools but one identity")

# ---- D2: the Collatz ledger IS the operators in their native place: 2^L v = 3^k v + C ----
# built purely from * (3^k), / (2^L), + (C): verify the ledger closes for a concrete returning orbit (19 in 3x+5)
def ledger(v0, qq):
    W, M, C, xx = 1, 1, 0, v0
    for _ in range(400):
        if xx % 2 == 0: W, M, C, xx = 2*W, M, C, xx//2          #  /  (OP_05): halving
        else: W, M, C, xx = 2*W, 3*M, 3*C + qq*W, (3*xx + qq)//2  # * (OP_04) and + (OP_03)
        if xx == v0: return W, M, C
    return None
W19, M19, C19 = ledger(19, 5)
ok("D2", W19*19 == M19*19 + C19 and (W19 & (W19-1)) == 0 and M19 == 3**3,
   f"ledger = operators in place: 2^L*v = 3^k*v + C with W=2^L={W19} (/), M=3^k={M19} (*), C={C19} (+); for v=19,q=5 "
   f"the identity {W19}*19 = {M19}*19 + {C19} holds -- *, /, + are the odd multiplier, the halving, the offset")

# ---- D3: the mod NOT field -- NOT(x) = (m-1)-x == -1-x (mod m), an involution, fixed point (m-1)/2 ----
def NOTm(xx, mm): return (mm - 1 - (xx % mm)) % mm
inv = all(NOTm(NOTm(a, mm), mm) == a % mm for mm in range(2, 60) for a in range(mm))      # double-complement returns
eqv = all(NOTm(a, mm) == (-1 - a) % mm for mm in range(2, 60) for a in range(2*mm))        # == -1-x mod m
fixed = all((NOTm((mm-1)//2, mm) == (mm-1)//2) for mm in range(3, 60, 2))                   # odd m: center fixed
ok("D3", inv and eqv and fixed,
   "mod NOT field: NOT(x) = (m-1)-x == -1-x (mod m) is an involution (double-complement returns, OP_09), equals the "
   "reflected remainder (OP_08), with the single fixed point (m-1)/2 -- the carrier-relative complement K\\H as a field "
   "involution (Z/mZ a field when m prime)")

# ---- D4: the odd step commutes with the mod NOT iff q=1 -- the emergent uniqueness of 3x+1 (symbolic, all x) ----
lhs = 3*(-1 - x) + q                       # 3 * NOT(x) + q
rhs = (-1 - (3*x + q)) + 2*(q - 1)         # NOT(3x+q) + 2(q-1)
ok("D4", sp.expand(lhs - rhs) == 0,
   "operator-level uniqueness: 3*NOT(x)+q = NOT(3x+q) + 2(q-1) as an identity in x,q -- the odd step commutes with the "
   "mod NOT EXACTLY at q=1 (defect 2(q-1) is the + operator's residue). 3x+1 is the unique NOT-equivariant odd step")
# concrete: q=1 defect 0, q=5 defect 8
d1 = (3*(-1-7)+1) - (-1-(3*7+1)); d5 = (3*(-1-7)+5) - (-1-(3*7+5))
ok("D4b", d1 == 0 and d5 == 2*(5-1),
   f"witness at x=7: q=1 commutation defect = {d1} (exact), q=5 defect = {d5} = 2(q-1) -- the failing twin's defect is "
   "literally the +q offset operator (OP_03), placed")

# ---- D5: the minus operator conjugates 3x+1 <-> 3x-1 across sign (the correlary) -- exact, all x ----
# F_{3,1}(-x) = -F_{3,-1}(x), checked on both parities (shortcut map, exact)
def Fr(xx, qq):  # real shortcut on the natural parity (no floor issues: (3x+q) even on the odd branch here)
    return sp.Rational(xx, 2) if xx % 2 == 0 else sp.Rational(3*xx + qq, 2)
conj = all(Fr(-n, 1) == -Fr(n, -1) for n in range(1, 500))
ok("D5", conj,
   "minus (OP_02) in place: F_{3,1}(-x) = -F_{3,-1}(x) for x=1..499 -- the correlary negation conjugates 3x+1 to 3x-1 "
   "across sign; the operator '-' IS the positive<->negative coupling (cycles {-1,-5,-17} <-> {1,5,17})")

# ---- D6: % in place -- the block residue class with its dropped winding (OP_08 exact sequence) ----
def blockclass(x0, kk):
    return x0 % (2**kk), x0 // (2**kk)     # residue (kept) + winding (kernel, dropped)
r, w = blockclass(27, 4)
ok("D6", r == 27 % 16 and w == 27 // 16 and 27 == w*16 + r,
   f"% (OP_08) in place: x mod 2^k is the block-determining residue (the first-k parities, section 10), kernel = the "
   f"winding x//2^k; 27 = {w}*16 + {r} -- the Euclidean split x = (x//m)*m + (x%m), the mod's exact sequence")

# ---- CT: control that CAN fail -- claim the odd step commutes with NOT for ALL q (false; only q=1) ----
commute_all_q = all(sp.expand((3*(-1-x)+qq) - (-1-(3*x+qq))) == 0 for qq in range(1, 8))
ok("CT", not commute_all_q and sp.expand((3*(-1-x)+1) - (-1-(3*x+1))) == 0,
   "control: 'the odd step commutes with NOT for all q' is REJECTED (only q=1 has zero defect); confirming q=1 is the "
   "unique NOT-equivariant system, not a fitted claim")

print(f"\n{ok_n} checks pass. The operators are dissolved into their native places in the one #x+q structure: + = ^+2& "
      "(D1), the ledger 2^L v = 3^k v + C is */ /+ (D2), the mod NOT field NOT(x)=(m-1)-x=-1-x is OP_08%+OP_09! (D3), "
      "the odd step is NOT-equivariant iff q=1 with defect 2(q-1) the + residue (D4), the minus conjugates 3x+1<->3x-1 "
      "(D5), and % splits block-residue from winding (D6). 3x+1's uniqueness is operator-level: it is the one system "
      "whose odd step commutes with the mod NOT, so its correlary carries its cyclicality cleanly. Combined with PRCT "
      "(negative rendition + dispersed whole) and the Operators atlas. Classical gate stays UNRESOLVED.")
