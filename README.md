# Stuttering look and say sequences in other bases: a finer splitting, a cyclotomic factor, and symmetric Galois groups

**Author:** Michael Matiychenko
**Contact for this paper:** mem10068@nyu.edu
**Status:** preprint, 8 December 2026. The paper, the programs and the data are in this repository.

## What this is

In 2022 Jonathan Comes introduced *stuttering look-and-say sequences*
([arXiv:2206.11991](https://arxiv.org/abs/2206.11991)): a run of `n` copies of a digit `d`
is replaced by `n` copies of `n`, followed by `d`, with `n` written in base `b`.
For base 10 he showed that the growth rate is an algebraic integer of degree 415, and he
tabulated the degree for bases 2 to 11. The computation for base 12 did not finish.

This project extends those results to bases 2 to 20.

## Results

"Computed" means established by exact computation and checked by a second, independent
method. "Proved" means there is a written proof in the paper.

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

5. **The finer splitting cannot be refined (computed, bases 3 to 20).** No piece of the
   finer splitting splits further.

To my knowledge none of these appears in the literature. If you know otherwise, please
write to the address above or open an issue.

## What is in this repository

| Path | Contents |
|------|----------|
| [`paper/paper.pdf`](paper/paper.pdf) | The paper. |
| [`code/`](code) | The programs. |
| [`data/`](data) | For each base 2 to 20, a file `base<b>.json` with the polynomial and its Galois certificate; see [The data files](#the-data-files). |
| [`snapshots/`](snapshots) | The files as they were on 4 and 7 December 2026; see [Verifying the record](#verifying-the-record). |
| [`HASHES.txt`](HASHES.txt) | SHA-256 fingerprints. |

### The programs

| File | Purpose |
|------|---------|
| `bases.py`, `dcheck_lib.py` | Comes's elements, the decay matrix and its characteristic polynomial by a multi-modular method (numpy). |
| `galois.py`, `ddf.py` | Search for the Galois certificate; degrees of the irreducible factors modulo a prime. |
| `atoms.py`, `second_impl.py` | The finer splitting and the second derivation of each polynomial (FLINT). |
| `newbase.py`, `newbase_checks.py` | The whole computation for one base with FLINT; used for bases 17 to 20. It writes `new_base<b>.json`, which is the file stored in `data/` as `base<b>.json`. |
| `verify_new.py` | Check of a result of `newbase.py` without FLINT. |
| `finest.py` | Check that the finer splitting cannot be refined. |
| `verify_cycle.py`, `reduction_check.py`, `kernel_flint.py` | String checks for the cyclotomic factor; the kernel computation. |
| `crosscheck.py`, `crosscheck_cluster.py`, `check59.py` | Factor patterns recomputed with sympy and with FLINT. |

The programs read and write the data files in the current folder, so run them from inside
`data/`, for example

```
cd data
python ../code/verify_cycle.py 4 12      # the cycle behind the cyclotomic factor, bases 4 to 12
python ../code/crosscheck.py 10          # refactor the base-10 polynomial at the certificate primes
```

They need Python 3 with numpy, sympy and python-flint (the results were produced with
python-flint 0.9.0, FLINT 3.6.0). Small bases run in seconds on a laptop; base 20 took many
hours and tens of gigabytes on a cluster.

### The data files

Each `data/base<b>.json` is one JSON object:

| Key | Meaning |
|-----|---------|
| `base`, `elements` | The base and the number of Comes's elements. |
| `x_power`, `cyclotomic` | The characteristic polynomial of the decay matrix is x<sup>`x_power`</sup> times the cyclotomic polynomials with the listed indices times the large factor. |
| `factor` | Integer coefficients of the large factor, constant term first. Its degree is the degree of the growth rate. |
| `certificate` | The evidence for the symmetric group: for each condition of Proposition 5.1 of the paper, the primes used and the degrees of the irreducible factors modulo each. |
| `atoms`, `pairs`, `longest_atom`, `atom_x_power`, `atom_cyclotomic`, `atom_factor_equal`, `hypothesis_4_4` | Bases 17 to 20 only: the finer splitting and the check of the hypothesis of Theorem 4.4. For smaller bases these numbers are in the tables of the paper. |

## Verifying the record

Before the paper was released, this repository held only statements of results and
[`HASHES.txt`](HASHES.txt), a list of SHA-256 fingerprints of the files, in two dated sets
(4 December 2026, bases 2 to 16; 7 December 2026, bases 2 to 20). The files behind those
fingerprints are now in [`snapshots/`](snapshots), unchanged, so the fingerprints can be
recomputed, for example with `sha256sum snapshots/2026-12-07/*`.

Three kinds of fingerprinted file are not released: the working notes (`paper.html`,
`RESULT.md`) and the two archives, which contain those notes. Their fingerprints stay in
the list. A third set, dated 8 December 2026, gives the fingerprints of the two files that
changed after 7 December: the paper and `second_impl.py` (a speed fix that does not change
its results). The paper has two lines there; the second is the LaTeX source released on 8 December
(still in the git history), which differs from the first only in three layout fixes. The
paper in `paper/` is a later, revised version.

## Acknowledgements

This research was supported, in part, by a grant of computer time from the City University of
New York High Performance Computing Center under NSF Grants CNS-0855217, CNS-0958379 and
ACI-1126113.

The computations and the search for proofs were carried out with the assistance of an AI
system (Claude, Anthropic). The results were verified by independent computations.

<br>

With Gratitude to *Yu*

## Licence

The programs (`.py` files) are under the MIT licence. The paper, the notes and the data
files are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [`LICENSE`](LICENSE).
