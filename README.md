# Stuttering look and say sequences in other bases: a finer splitting, a cyclotomic factor, and symmetric Galois groups

**Author:** Michael Matiychenko
**Contact for this paper:** mem10068@nyu.edu
**Status:** work in progress (December 2026). A preprint is written and is being circulated for comment.

## What this is

In 2022 Jonathan Comes introduced *stuttering look-and-say sequences*
([arXiv:2206.11991](https://arxiv.org/abs/2206.11991)): a run of `n` copies of a digit `d`
is replaced by `n` copies of `n`, followed by `d`, with `n` written in base `b`.
For base 10 he showed that the growth rate is an algebraic integer of degree 415, and he
tabulated the degree for bases 2 to 11. The computation for base 12 did not finish.

This project extends those results. This repository is a public record of what has been
found so far. It does **not** contain the proofs, the code or the data; see
[Verifying the record](#verifying-the-record) for how the private material is fingerprinted.

## Results so far

Stated here without proof. "Computed" means established by exact computation and checked
by a second, independent method. "Proved" means there is a written proof.

1. **Degrees in new bases (computed).** The degree of the growth rate is

   | base   | 12  | 13  | 14  | 15  | 16   | 17   | 18   | 19   | 20   |
   |--------|-----|-----|-----|-----|------|------|------|------|------|
   | degree | 584 | 684 | 803 | 930 | 1062 | 1214 | 1350 | 1536 | 1677 |

2. **Galois groups (computed, certified).** For every base from 2 to 20 the Galois group
   of the minimal polynomial of the growth rate is the full symmetric group. In particular,
   the Galois group of Comes's degree-415 polynomial is S<sub>415</sub>.

3. **A cyclotomic factor (proved under a hypothesis that is verified for bases 4 to 20).**
   The characteristic polynomial of the decay matrix in base `b` is divisible by
   x<sup>2(b-2)</sup> - 1. For base 10 this is the factor x<sup>16</sup> - 1 visible in
   Comes's formula. The paper explains where it comes from. For base 3 and bases 5 to 20
   the cyclotomic part is exactly this factor (computed).

4. **A finer splitting (proved base by base, bases 3 to 20).** Strings split in more places
   than were previously used. With the finer splitting the cyclotomic factor above
   reduces to x - 1, and the large irreducible factor is unchanged.

5. **The finer splitting cannot be refined (computed, bases 3 to 19).** No piece of the
   finer splitting splits further.

To my knowledge none of these appears in the literature. If you know otherwise, please
write to the address above or open an issue; that is exactly the kind of feedback this page is for.

## What is not here, and why

The proofs, the polynomials, the certificates and the code are being kept private until the
paper is posted. They are available on request to anyone who wants to check the claims:
write to mem10068@nyu.edu or open an issue on this repository.

## Verifying the record

[`HASHES.txt`](HASHES.txt) lists SHA-256 fingerprints of the private files: the paper, the
working notes, the polynomial and certificate file for each base, and the code. There are two
dated sets, one for 4 December 2026 (bases 2 to 16) and one for 7 December 2026 (bases 2 to 20).
When the files are released, anyone can recompute the fingerprints and confirm that the files
existed in that form on the dates of the corresponding commits.

## Acknowledgements

This research was supported, in part, by a grant of computer time from the City University of
New York High Performance Computing Center under NSF Grants CNS-0855217, CNS-0958379 and
ACI-1126113.

The computations and the search for proofs were carried out with the assistance of an AI
system (Claude, Anthropic). The results were verified by independent computations.

## Licence

All rights reserved. See [`LICENSE`](LICENSE).
