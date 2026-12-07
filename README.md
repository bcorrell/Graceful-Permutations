# Programs and data for "An upper bound on the number of graceful permutations"

Everything here is plain Python 3 (standard library only) or C++17. Apart from
`moriyama_extract.py`, no program needs input other than the files in this
folder.

Notation of the paper: G(n) = number of graceful permutations of [n];
G(n;x) = number of those with first entry x; N(m) = number of admissible
sequences of length m; N_x(m) = number of admissible sequences in which x
occurs at most once among the a_k; N°(m), N°_x(m) = the same numbers when the
graph H(s) is required to contain no cycle (Section 6.3).

## Programs

| file | what it does | how to run |
|---|---|---|
| `brute.py` | Enumerates all graceful permutations of [n] by depth-first search, compares G(n) with OEIS A006967, and checks for every permutation that the edge encoding s(pi) is admissible, that the encoding is 2-to-1, and the counting identity. Also prints G(n;x). | `python3 brute.py 12` |
| `enum.cpp` | Faster enumeration that places the edges of lengths n-1, n-2, ..., 1 one at a time (the algorithm of Adamaszek). `./enum N` prints G(N); `./enum N X` prints G(N;X). Used to recompute G(n) for n <= 24 and G(n;x) for x = 2..5. | `g++ -O2 -o enum enum.cpp && ./enum 20` |
| `relaxed_dp.py` | Exact count N(m) by dynamic programming over pairs of multiplicity profiles; prints N(k), the maximum number of extensions of a sequence of length k-1, and the number of states. Asserts the formula \|U(s)\| = 1 + (p1+q1)/2 + z for every state. | `python3 relaxed_dp.py 40` |
| `relaxed_dp.cpp` | The same in C++ with 128-bit counters (m <= 60 takes about a minute). `./relaxed_dp M X` computes N_X(m). | `g++ -O2 -o relaxed_dp relaxed_dp.cpp && ./relaxed_dp 60` |
| `capped_dp.py` | Dynamic programming with rows/columns of capacity one; checks parts (b), (c), (d) of the corollary to the main inequality. | `python3 capped_dp.py` |
| `check_master.py` | Checks the main inequality itself and the four parts of its corollary, for all admissible sequences of length j <= J, all sets R, C in [1, j+2] with \|R\| + \|C\| <= 2 that the sequence respects, and all T, T' in [0, j+3]. J = 15 takes about 90 seconds. | `python3 check_master.py 15` |
| `checks2.py` | End-entry inequalities and the bipartite bound for all graceful permutations of [n], n <= N; additive permutations (A002047) by backtracking; the block construction; the sharpness example; the sandwich prod Z_t <= N(g^2) <= prod i^(2i-1). | `python3 checks2.py 12` |
| `checks3.py` | The j longest edges of a graceful permutation form at most floor(sqrt(j)) paths (n <= N); sharpness of part (b) of the corollary for every x; every admissible sequence has an extension. | `python3 checks3.py 11 30` |
| `acyc_dp.cpp` | Dynamic programme for N°(m) (`./acyc_dp M 0`) and N°_x(m) (`./acyc_dp M X`), M <= 62; floating-point counters. `./acyc_dp 44 0` reaches 2.2e7 states and needs about 5 GB of memory; `./acyc_dp 62 16` has about 1.1e6 states. | `g++ -O2 -o acyc_dp acyc_dp.cpp && ./acyc_dp 62 5` |
| `acyc_dp.py` | The same with exact integers (small cases). | `python3 acyc_dp.py 30 2 3` |
| `acyclic_check.py` | Checks by plain enumeration that H(s(pi)) has no cycle for every graceful permutation pi of [n], n <= 11, that G(n) <= 2N°(n-1) and G(n;x) <= N°_x(n-1), and prints N°(m), N°_x(m) for m <= 13 for comparison with `acyc_dp`. | `python3 acyclic_check.py` |
| `analyze.py` | Reads `b006967.txt` and `N_60.txt`; checks G(n) <= 2N(n-1) <= 2Pi(n-1) for n <= 59 and prints growth statistics and several fits. | `python3 analyze.py` |
| `section6.py` | Recomputes every number quoted in Section 6 and in the introduction (Tables 1 and 2, the fits, the recurrences for x = 2, the comparison with the data of Moriyama) from the data files below. | `python3 section6.py` |
| `moriyama_extract.py` | Produces `G_60_71_moriyama.txt` and `Gnx_moriyama.txt` from the original files of Moriyama's data set (which are not included here) and checks them against the end-entry inequalities. | see the header of the file |

## Data

| file | content |
|---|---|
| `b006967.txt` | `n G(n)` for 0 <= n <= 59, copied from the b-file of OEIS sequence A006967 (https://oeis.org/A006967). Values for n <= 24 were recomputed with `enum.cpp`. |
| `G_60_71_moriyama.txt` | `n G(n)` for 60 <= n <= 71, taken from the data set of M. Moriyama (see below). Not verified independently. |
| `Gnx_moriyama.txt` | `n G(n;1) ... G(n;min(n,20))` for 5 <= n <= 71, obtained by summing Moriyama's counts of graceful permutations with prescribed first and last entry over the last entry. The 55 values that we recomputed with `enum.cpp` (file `Gnx.txt`) agree. |
| `N_60.txt` | output of `./relaxed_dp 60`: columns `m  N(m)  max. number of extensions  #states`. |
| `Nx_X.txt` | output of `./relaxed_dp 74 X` for X = 1..16 (same columns). |
| `Nacyc_0.txt` | output of `./acyc_dp 46 0`, stopped after m = 44: columns `m  N°(m)  N°(m)/N°(m-1)  #states`. |
| `Nacyc_X.txt` | output of `./acyc_dp 62 X` for X = 1..16: columns `m  N°_X(m)  quotient  #states`. |
| `Gnx.txt` | `n x G(n;x)` for x = 2..5 from `enum.cpp`. |

### Third-party data

`G_60_71_moriyama.txt` and `Gnx_moriyama.txt` are derived from

> M. Moriyama, *Endpoint-resolved counts of graceful permutations of paths,
> n = 5 to 71*, data set, Zenodo, 2026, doi:10.5281/zenodo.23801688,
> licensed CC BY 4.0; mirrored at
> https://github.com/Moriyamax/graceful-path-endpoints (folder `data/`).

The derivation (a change of the labels from 0..n-1 to 1..n and a summation
over the last entry) is done by `moriyama_extract.py`.

## Expected results

* `brute.py 12` prints `match=True 2-to-1=True` on every line.
* `relaxed_dp.py 16` ends with `N(16)=1132144`, and the maximum number of
  extensions is `1 + floor(sqrt(k-1))` throughout.
* `capped_dp.py`, `check_master.py 15`, `checks2.py 12`, `checks3.py` and
  `acyclic_check.py` each end with `ALL CHECKS PASSED`.
* `analyze.py` starts with five lines ending in `True`.
* `section6.py` prints `True` for every check, and its tables agree with
  Tables 1 and 2 of the paper.
