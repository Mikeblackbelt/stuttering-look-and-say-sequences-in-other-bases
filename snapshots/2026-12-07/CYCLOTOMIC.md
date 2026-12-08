# Why x^(2(b-2)) - 1 divides the characteristic polynomial

Setting: stuttering look-and-say in base b (rule d^n -> n^n d, n written in base b), elements
split after a 0 followed by a nonzero digit, D = decay matrix on a set of elements closed under
decay. Write [S] for the basis vector of element S, and dec(S) for the multiset of elements in
the decay of S, so D[S] = sum of [e] over e in dec(S).

## Status

- **Proved (b >= 4; the same mechanism checks out by computer at b = 3):** if the element set contains the strings A, F_n, W(F_n) defined below,
  then x^(2(b-2)) - 1 divides the characteristic polynomial of D.
- **Checked by computer, not proved in general:** these strings are common elements (reachable
  from "10"). True for b = 3..13 by direct search; not checked directly for b >= 14 (there the
  factor x^(2(b-2)) - 1 does appear in the computed polynomial for b = 14, 15, 16).
- **"Exactly" is false as a general statement:** in base 4 the cyclotomic part is
  Phi_1^2 Phi_2^2 Phi_4 Phi_5, which is bigger than x^4 - 1. It is exactly x^(2(b-2)) - 1 for
  b = 3 and b = 5..16 (computed). No proof that the rest of the polynomial is free of roots of
  unity for all b; that would need control of the big irreducible factor for every base.

## Definitions

- A = (b-1)^b (b-2)^(b-1) ... 2^3 1^2 0   (digit d repeated d+1 times, for d = b-1 down to 1, then 0).
- A' = A without its final 0.   W(T) = A' 2 T for an element T whose first digit is not 2.
- F_0 = 10,  F_(n+1) = the first element of the decay of F_n.

## Lemma 1. dec(A) = b copies of "10", and A.

d^(d+1) -> (d+1)^(d+1) d for 1 <= d <= b-2, (b-1)^b -> (10)^b (b-1), and 0 -> 10. Concatenating:
(10)^b (b-1) (b-1)^(b-1) (b-2) ... 3^3 2 2^2 1 1 0 = (10)^b A. Each "10" is followed by a
nonzero digit, so it splits off.

## Lemma 2. If T is an element with first digit not 2, and dec(T) = T_1, T_2, ..., T_m in order,
then dec(W(T)) = b copies of "10", W(T_1), T_2, ..., T_m.

W(T) is itself an element, since A' 2 has no zeros and T is an element. In A' 2 T the runs are those of A', then a single 2 (the run before it is 1^2 and T does not
start with 2), then the runs of T. As in Lemma 1 the A' part gives (10)^b (b-1)^b ... 2^3 2^2 1,
the single 2 gives 1 2, so the string becomes (10)^b A' 2 followed by the stutter of T. The
stutter of T starts with a nonzero digit, and A' 2 contains no 0, so the splits are: the b
copies of "10", then exactly the splits of the stutter of T, with A' 2 glued to T_1.

## Corollary. Put v(T) = [T] + [A] - [W(T)]. Then D v(T) = v(T_1).

D v(T) = ([T_1] + ... + [T_m]) + (b[10] + [A]) - (b[10] + [W(T_1)] + [T_2] + ... + [T_m]).

## Lemma 3. F_n has period exactly L = 2(b-2), and no F_n starts with 2.

Claim: for 3 <= k <= b-1, F_(2k-4) starts with the run k^k and F_(2k-3) with the run k^(k+1).
Then F_(2b-5) starts with (b-1)^b, whose stutter starts 1 0 1 ..., so F_(2b-4) = 10; and
F_1 = 1110, the others start with a digit >= 3, so the period is exactly 2b-4.

Proof of the claim for k >= 5: the stronger statement P_k: "F_(2k-4) starts
k^k (k-1) 1^3 (k-2), and the next digit is not k-2". Stutter once: k^(k+1) 1 (k-1) 3^3 1^2 (k-2) ...
(uses k-1 != 1, 3). Stutter again: (k+1)^(k+1) k 1^3 (k-1) 3^4 ..., which is P_(k+1) (next digit
3 != k-1 since k != 4), as long as k+1 <= b-1 is a single digit. Base case: F_0, ..., F_5 are 10, 1^3 0, 3^3 1^2 0, 3^4 2^2 1^2 0, 4^4 3 2^5 1^2 0,
4^5 1 3 5^5 2^3 1^2 0 (length 18), with all run lengths <= 5, so for every b >= 6 they and
F_6 = 5^5 4 1^3 3 5^6 ... are the same strings as in base 18. This gives the claim for
k = 3, 4 and P_5 for all b >= 6. The bases b = 3, 4, 5 (and the whole claim for b = 3..18) were
checked directly by `verify_cycle.py`.

## Theorem. x^L - 1 divides charpoly(D), L = 2(b-2), b >= 4.

By the Corollary and Lemma 3, D v(F_n) = v(F_(n+1)) with indices mod L. The L vectors v(F_n)
are linearly independent: W(F_n) starts with (b-1)^b (b-2)^(b-1) and contains "1^2 2", so it is
not A and (for b >= 4) not any F_m, and the W(F_n) are distinct; so [W(F_n)] occurs in v(F_n)
only. Hence D restricted to their span is the cyclic shift of order L, with characteristic
polynomial x^L - 1.

Remark (untested): the same Corollary may explain part of the factor x^k, when W(T) is in
the element set and the orbit never starts with 2: any element T whose first-element orbit
falls into this cycle after j steps gives v(T) - v(F_n) killed by D^j.

## Computer checks

`verify_cycle.py 3 18`: Lemma 1, Lemma 2 along the cycle, the period and the leading-run claim
all hold for b = 3..18 (pure string computation, no matrices).

## Finer splitting: where the factor really comes from (2026-12-01)

Fact (Conway-style): S = L R splits for all time iff the last digit c of L, which never
changes, is never the first digit of a descendant of R. Comes uses only c = 0. The cycle F_n
shows first digits 1, 3, 4, ..., b-1 all occur, so the only other digit that can work is c = 2.

`atoms.py` cuts after 0 and after 2 (when the first digits of the descendants of R avoid 2) and
then PROVES the splitting valid per base by a finite check: the set of adjacent pairs of atoms
is closed under (x, y) -> (last atom of decay x, first atom of decay y) and every pair has
different junction digits.

| base | Comes elements | atoms | cyclotomic part (atoms) | big factor |
|------|----------------|-------|-------------------------|------------|
| 3    | 15             | 16    | x - 1                   | same, degree 8   |
| 4    | 82             | 64    | (x-1)^2 (x+1)           | same, degree 25  |
| 5    | 96             | 94    | x - 1                   | same, degree 46  |
| 6    | 364            | 415   | x - 1                   | same, degree 221 |
| 7    | 422            | 383   | x - 1                   | same, degree 220 |
| 8    | 664            | 667   | x - 1                   | same, degree 310 |
| 9    | 575            | 535   | x - 1                   | same, degree 312 |
| 10   | 714            | 716   | x - 1                   | same, degree 415 |

So x^(2(b-2)) - 1 is produced by Comes's coarser splitting: W(T) = A'2 . T is really a compound
of the atom A'2 and T. In the atom system only x - 1 is left (the vector [A'0] - [A'2], fixed
by decay).

## What exactness for all b >= 5 now reduces to

1. (combinatorial) The first-element map on Comes elements has exactly one cycle, the F cycle.
   This gives (x^L - 1)/(x - 1) and nothing else from the kernel of elements -> atoms.
2. (combinatorial) Among atoms, the only pair "same string, final digit 0 vs 2" that is
   periodic under the last-atom map is A'0 / A'2. This gives the single x - 1.
3. (arithmetic) The big factor p_b has no cyclotomic factor. It has the root lambda_b > 1, so
   this follows if p_b is irreducible.

1 and 2 are statements about prefixes and suffixes and look provable for all b in the style of
Lemma 3; they are not proved here. 3 is known only base by base (b <= 16, by the Galois
certificates). No method is known to me that gives 3 for all b: the degree of p_b moves
irregularly with b (310, 312, 415, 477, 584, ...), so there is no visible uniform family.

## Checks of the reduction (2026-12-01, `reduction_check.py`)

- Exact linear algebra, bases 4 and 5: the map P (Comes elements -> atom counts) satisfies
  P D = D_atoms P. Its kernel has dimension 20 (base 5) and 27 (base 4), and the decay acts on
  the kernel with characteristic polynomial
  - base 5: x^15 (x+1)(x^2-x+1)(x^2+x+1) = x^15 (x^6-1)/(x-1);
  - base 4: x^20 (x+1)(x^2+1)(x^4+x^3+x^2+x+1) = x^20 (x^4-1)/(x-1) * (x^5-1)/(x-1).
- Cycles of the first-element map on Comes elements: one cycle of length 2(b-2) for every
  b = 3 and 5..13; base 4 has two cycles, of lengths 4 and 5 (the second through 1^2 0).
  This is the reason base 4 is the exception: kernel part = product over cycles of
  (x^len - 1)/(x - 1).
- The last-element map has a single fixed point (A) for b = 3..13.
- Stronger experiment: from about 3,500-5,400 starting strings per base (all short ones plus
  random ones), the first-element orbit always reached "10" for b = 5..12, within 23 steps.
  Two random starts (bases 10 and 12) were stopped by a length cap, so they are inconclusive,
  not counterexamples. In base 4 the start 1^2 0 falls into the 5-cycle instead.

Conjecture 1' (b >= 5): the first-element orbit of every element reaches "10".
Statement 1 follows from it. Not proved.

Cycles for bases 14-16 (2026-12-01, `cycles_14_16.log`): see log; appended to the checks of statements 1 and 2.

Finer splitting, bases 11-13 (2026-12-01, local, `atoms_11_13.log`):
    base 11 atoms 826 longest 9031 final digits used [0, 2] pairs 1856 splitting PROVED valid: True
      charpoly = x^348 * cyclotomic[1] * (degree 477);  big factor equals the Comes-system one: True
    base 12 atoms 1045 longest 203838 final digits used [0, 2] pairs 2257 splitting PROVED valid: True
      charpoly = x^460 * cyclotomic[1] * (degree 584);  big factor equals the Comes-system one: True
    base 13 atoms 1195 longest 35952 final digits used [0, 2] pairs 2632 splitting PROVED valid: True
      charpoly = x^510 * cyclotomic[1] * (degree 684);  big factor equals the Comes-system one: True
