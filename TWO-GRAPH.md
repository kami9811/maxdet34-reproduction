# Independent diagonal Gram census at order 34

Starting with the parity-block threshold, this second traversal uses negative triples, an elementary vertex deletion, and exact determinant tests. It generates the complete list of signed-permutation classes without the degree sequences, Schur-prefix filters, restoration weight thresholds, or search programs of the main computation.

Run `python two_replay.py` after installing the package requirements. The argument `--out DIRECTORY` names a separate output directory. Prepending `AUDIT_UBSAN=1` adds the undefined-behavior sanitizer to the two independent C++ binaries. The pinned nauty 2.9.1 source in the main package gives ordinary graph canonical labels. Python-FLINT supplies rational inverses during the final edge restorations.

## Necessary triangle budgets

For a parity class of size s, its real symmetric block C has diagonal 17 and odd off-diagonal entries. At the record threshold it requires det C ≥ 1024·16^(s−1)/(50−s). The elementary rounding argument in PROOF.md shows that replacing an off-diagonal exceptional entry by its sign preserves positive definiteness and increases the determinant. Hence the sign baseline C=16I+S satisfies the same threshold. Let T be the number of triples i,j,k for which Sij Sjk Ski is negative. Then tr S=s, tr S²=s², and tr S³=s³−12T.

For x=S/16, log(det C/16^s)=tr log(I+x). For two distinct rational nodes a,b>−1 the Hermite cubic matching f(x)=log(1+x) and its derivative at the nodes majorizes f by the negative fourth derivative. Its leading coefficient is positive because the trapezoidal rule strictly overestimates the integral of f' on [a,b]: f' is strictly convex. The trace of this upper bound therefore decreases with T. At each quoted first forbidden T, two_moment_certificate.py substitutes the three exact moments directly into the four cardinal interpolation polynomials. Its rational atanh expansion has an explicit geometric tail. Each resulting upper bound is strictly below log(64/(50−s)), which is the necessary normalized log determinant. The seventeen admissible triangle maxima at s=9 through 25 are

    1, 29, 52, 74, 94, 113, 131, 146, 159, 167, 171, 169, 158, 139, 109, 64, 4.

Only the choice of interpolation nodes uses an approximation. Every inequality about those chosen rational nodes is tested exactly.

## Constructing every signed graph

The sum over vertices of the number of incident negative triples is 3T. Deleting a vertex of largest incidence produces T'≤T(k−3)/k when k≥3 is the current size. Thus the negative triple density T/binom(k,3) cannot increase on this deletion. A valid s-vertex graph can therefore be obtained from two vertices by adding a vertex of largest final incidence at each step. At size k impose the maximum, over the target sizes s≥k, of floor(T_s binom(k,3)/binom(s,3)). Filter again by T_s at the final size.

Represent a signed graph by the ordinary graph of its negative edges. Switching at coordinates M reverses all signs on the cut M by its complement. To adjoin a vertex choose the set M of its negative neighbors. Of M and its complement only the smaller need be chosen, since negating the new coordinate interchanges them. Equal-size choices are both retained. If k is the old size, e the number of old negative edges and c the number of old negative edges on this cut, the new vertex has N=e+|M|(k−|M|)−2c incident negative triples. In particular N≥|M|(k−|M|)−e. For each old vertex i its extra incidence is its degree after the old graph is switched on M. All of these counts are integers. True transposition twins in the current graph are interchangeable, so the new vertex's neighbors in each twin class may be a prefix of that class.

Switching the neighborhood of any pivot makes all edges through it positive. Canonicalize the remaining ordinary graph using nauty. Among pivot choices retain those minimizing negative-triple incidence and then maximizing the sorted ordinary degree sequence; choose the smallest resulting canonical key. All these comparisons are isomorphism invariants. Two vertices whose correlations to every other coordinate are identical or opposite can be interchanged by a signed transposition, so only one of such tied pivots is needed. The canonical graph has first coordinate all positive. The largest layer in this independent search comprises 927,204 classes at size 16.

## Computing the exact determinants

Subtract the first row from every other row of C, and divide those s−1 rows by 2. The first row is (17,1,…,1). The remaining left column is −8, the remaining diagonal is 8, and all other entries are 0 or −1. The integer determinant of the transformed matrix equals det(C)/2^(s−1).

The routine twodet.cpp computes this integer modulo a power of two. In each column of the trailing square submatrix, factor out powers of two until there is an odd candidate pivot. Accumulate these powers in the determinant prefactor. Replacing an even residue by its unsigned right shift gives an arbitrary lift of half the true entry modulo the next smaller power of two; multiplication by the accumulated factor restores its correct residue in the original ring. Row exchanges and addition of multiples of another row are determinant-preserving up to the recorded sign. Each odd pivot inverse is calculated by Newton doubling modulo 2^64 for s≤19, or 2^128 otherwise. Machine multiplication and subtraction in an unsigned word are the corresponding ring operations. The ordinary row Hadamard bound on C gives |det(C)/2^(s−1)| ≤ 2·((289+s−1)/4)^(s/2), which is below 2^62 for s≤19 and below 2^81 for s≤25. Hence the signed residue recovers the integer uniquely. These sign matrices with positive determinant are positive definite. If two eigenvalues of C−17I were ≤−17, its zero trace would make its squared Frobenius norm at least 2·17²+34²/(s−2)>s(s−1) for s≤25, whereas its exact value is s(s−1). A single negative eigenvalue gives negative determinant. All positive candidates subsequently have their determinant recalculated by FLINT.

## Restoring arbitrary exceptional off-diagonals

Starting from every accepted sign baseline, visit locations i<j in increasing order. For an edge with entry g=±1, try replacing it by 3g,5g,…,17g. The magnitude 17 is the two-row Gram bound. Every intermediate matrix of a genuine final candidate passes the threshold by the rounding lemma, whichever fixed order is used. For a change by δ in the two symmetric positions use the exact quadratic

    det(C')/det(C) = 1 + 2δ (C⁻¹)_ij − δ² [(C⁻¹)_ii(C⁻¹)_jj − (C⁻¹)_ij²].

The negative quadratic coefficient follows from positive definiteness; when the threshold first fails for a positive magnitude in this progression, it also fails for all greater magnitudes. Positive definiteness is retained whenever the changed determinant stays positive since the unchanged complementary principal block and both diagonals in its two-row Schur complement stay positive. The code fully evaluates every generated labelled matrix and uses signed canonical labels solely for comparing the complete class sets with reference/classkeys.json. All seventeen counts and corresponding SHA256 signed-class/determinant digests match.
