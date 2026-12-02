# The real order-34 determinant certificate

For a real 34 by 34 sign matrix X the search gives **max |det X| = 2^86**. Equivalently, the maximum determinant in absolute value of a 33 by 33 0/1 matrix is 2^53. The lower bound was already attained by Orrick, Solomon, Dowdeswell and Smith. The upper bound comes from the unrestricted Gram traversal. `PROOF.md` specifies the reductions needed to interpret that traversal.

[Orrick et al., construction](https://arxiv.org/abs/math/0304410) · [Orrick example in 0/1 form](https://tomas.rokicki.com/matresults/best33.html) · [Background on determinant bounds](https://arxiv.org/abs/2104.06756)

## Running from a new extraction

Use Python 3.12 or later, a C compiler, a C++17 compiler with `__int128` (GCC or Clang), POSIX shell and make. The experiment used Python 3.12 and Apple Clang 21 on arm64. Install the package versions listed in `requirements.txt` in a private Python environment. The original nauty 2.9.1 source distribution, copyright notice and Apache license are in `vendor/`. The build verifies its SHA-256. All paths are relative to this package. No sign matrices, Gram lists, source trees or compiled executables must be obtained from the original investigator's machine.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
AUDIT_UBSAN=1 python build.py
python replay.py
```

`replay.py` generates each diagonal block list, then the cross correlations, determinants, modular column tests with integer separation, independent rational column tests, the additional row-and-column tests, and the four lower-bound checks. It compares all 17 diagonal signed-permutation class sets by SHA-256 and then the entire square Gram class set by SHA-256. `AUDIT_UBSAN=1` builds all local C++ programs with the undefined-behavior sanitizer and halts on its first failure.

A second traversal uses the simpler one-stage prefix Schur envelope and drops all adaptive scores for partially built degree realizations. It shares the global certified third-moment cutoff and graph row-order implementation with the faster traversal. A separate output directory preserves the two ledgers.

```sh
python replay.py --simple
```

For a shorter check, the standard-library-only command below independently solves the exact column equations on all 324 archived square candidates. It also checks every archived integer separation coefficient. This command alone checks the last step and leaves search coverage to the full replay.

```sh
python exact_column_audit.py reference --limit 0
```

The full search can be split by block size. For example, run the following first two commands in separate processes (or one after the other), then run the third after both finish. Completed raw block lists are written atomically and reused. An interrupted size reruns from its first degree level.

```sh
python replay.py --from-size 9 --to-size 16 --blocks-only
python replay.py --from-size 17 --to-size 25 --blocks-only
python replay.py --from-size 26 --to-size 25
```

## Checkpoints

The original traversal tested 549,206 cross arrangements. The row count across the square ledgers includes duplicate signed-permutation classes. There are 324 rows, representing 92 distinct full Gram classes. Their signed-class-set SHA-256 is `f5c68a27e269cc30d60b0239082c7008b1ab041c4bb489cd29a251ac8f28baa7`. Canonical class-set digests avoid sensitivity to intermediate representatives. `reference/classkeys.json` contains all 17 diagonal counts and digests. The modular and rational checks each yield 188 empty candidates, 132 strictly separated candidates and four surviving candidates. All four already have |det X|=2^86, proving the upper bound without any dual-Gram test.

| Smaller parity class | Larger parity class | Square rows | Empty | Strict separation | Survive |
|---|---|---:|---:|---:|---:|
| 9 | 25 | 0 | 0 | 0 | 0 |
| 10 | 24 | 0 | 0 | 0 | 0 |
| 11 | 23 | 0 | 0 | 0 | 0 |
| 12 | 22 | 5 | 2 | 3 | 0 |
| 13 | 21 | 7 | 4 | 3 | 0 |
| 14 | 20 | 10 | 0 | 10 | 0 |
| 15 | 19 | 22 | 6 | 16 | 0 |
| 16 | 18 | 31 | 3 | 25 | 3 |
| 17 | 17 | 249 | 173 | 75 | 1 |

For the additional equality characterization, only two self-pairs of Gram classes pass the two-axis test, and both are realized. In the 17+17 case each block is 16I+J with both symmetric entries of each of the eight star edges changed to −1 (equivalently the negative graph is K1,8 plus eight isolates). In the 16+18 case the 16-block is 16I+J and the negative graph of the 18-block is K2,8 plus eight isolates. All cross entries vanish. `controls.py` directly computes the determinant and canonical Gram classes on both axes for four actual sign matrices. The conclusion concerns Gram classes. It does not count inequivalent sign-matrix factorizations.

`reference/grams.jsonl` rows contain the smaller block size, the normalized determinant, two lists of off-diagonal changes from 16I+J, and the sparse off-diagonal cross block. `reference/outcomes.jsonl` stores the corresponding zero-based index, status, and an integer separating hyperplane in the `sep` case. The coordinate order is defined in `exact_column_audit.py`.

## Independent enumeration and exact equality checks

`two_replay.py` generates all possible sign baselines by successively adding a vertex with maximal negative-triple incidence. The partial graph search uses triangle-density averaging and rational cubic interpolation, checks determinants by modular integer elimination, and restores odd magnitudes by an exact quadratic Jacobi identity. It shares neither the degree-sequence traversal nor its Schur-prefix bounds. Its 17 final weighted signed-class sets agree with the default traversal. `TWO-GRAPH.md` gives the coverage proof. `independent_cross.py` then offers a second independent traversal of cross supports with full 34 by 34 FLINT determinants. The exact equality test only needs the first two nonconstant power moments and uses Python integers and fractions throughout.

```sh
AUDIT_UBSAN=1 python two_replay.py
python independent_cross.py --directory runfull32
python exact_pairs.py reference
```

## Additional consequences for minors

`equality-structure.txt` and the following exact enumeration classify the constant row and column sums on the twin blocks of the two equality Grams. They imply that the largest possible absolute determinant of a 33 by 33 minor of an optimal sign matrix is 11·2^78 and that of a 32 by 32 minor is 23·2^73. The computation includes witnesses and the distribution of cofactors. Reference outputs are included in `reference/`.

```sh
python equality_quotients.py
python minor_census.py
python typeI_lift.py 2
```

Every equality matrix has a 2-group of effective automorphisms by the elementary argument in odd-symmetry.md. After build.py, run python oddprimes.py (using SymPy) to compute and exactly verify the signed symmetry group orders of the four positive controls.

## Lean proof of deletion of a maximum-incidence vertex

For a signed complete graph on at least four vertices, `SignedTriangles.delete_max_density` proves that deleting any vertex lying in the largest number of negative triangles cannot increase their fraction among all triangles. `SignedTriangles.reachable_of_density` builds the reverse vertex-addition chain. Each added vertex has maximum incidence in the resulting graph, and every layer of size at least three satisfies the target density cutoff. This justifies the density pruning in the [independent census](TWO-GRAPH.md). Its determinant thresholds and canonical graph generation are checked separately there.

The [Lean source](lean/TriangleDeletion.lean) includes the statements and their axiom reports. With Elan installed, run these commands from the repository root. The project pins Lean 4.32.2 and the mathlib revision. The cache command downloads the compiled dependencies for the imports in this file.

```sh
cd lean
sed -n 's/^import //p' TriangleDeletion.lean | xargs lake exe cache get
lake build
lake env lean TriangleDeletion.lean
lake env leanchecker --verbose TriangleDeletion
```
