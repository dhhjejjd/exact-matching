# Exact Matching research notes

[Quadratic margins](integer.md) proves an interior period bound and gives a deterministic witness algorithm for bounded cycle changes. See [implementation](integer.py) and [tests](check_integer.py).

[Two prescribed edges](pins.md) gives a sufficient condition for forcing a residue.

# A cancellation obstruction for Exact Matching

For the [Exact Matching problem](https://doi.org/10.4230/LIPIcs.STACS.2023.29),
mark a red edge by x and a blue edge by 1. A possible deterministic
test on a bipartite graph further multiplies entry (i,j) by
t raised to an integer weight w(i,j) and tests whether the coefficient
of x^k in the determinant is nonzero as a Laurent polynomial in t.
Row and column indices start at zero.

**Claim.** For each integer d >= 1 there is a labeled graph with n rows
and n columns, n = Theta(d^2 2^d), on which a feasible target k has
identically zero coefficient simultaneously for every polynomial weight
of total degree at most d+1. This includes simultaneous use of all the
monomials with separate variables. Moreover

* the minimum and maximum feasible counts are both at distance Theta(n)
  from k,
* every matching of at most p-1 edges extends to a perfect matching,
  where p = Theta(sqrt(n)).

The same pairwise cancellation works for any additive weight that on
each diagonal i-j is a polynomial in i of degree less than d, with
coefficients chosen separately for every diagonal. These two classes
can be added. Only the weights inside one all-blue block matter.
Thus the result also covers arbitrary changes to weights outside it.

The degree threshold is log2 n minus O(log log n) along this family.
There is no restriction on the number of tests in the stated classes.
The labels must stay fixed, though affine changes preserve the total
degree bound. Arbitrary relabeling, block decomposition, general
edge weights and other algorithms remain possible. This is a limitation
of a determinant test, not a lower bound for Exact Matching.

## Two matchings with equal moments

Represent a bipartite cycle by a signed sum of its edges, alternating
+1 and -1. Let T_h add h to both coordinates. We construct a single
cycle Z with an even number of rows by taking d successive differences
of an initial cycle.

Set B = 4d. Start with B rows and columns. At each column c_j the
positive edge uses r_j and the negative edge uses r_(j+1), with cyclic
subscripts. For s = 1,...,d put a = 4(s-1), D_s = (d+s)B. Use labels

    (c_a,...,c_(a+3)) = (a, a+1, a+D_s, a+3)
    (r_a,...,r_(a+3)) = (a, a+1, a+D_s, a+1+D_s)

except that the last two row labels in this tuple are exchanged for
even s. All labels within a side are distinct.

Write Z_0 for this cycle and S_0 = 0. Recursively set

    h_s = S_(s-1) + D_s
    Z_s = Z_(s-1) - T_(h_s) Z_(s-1)
    S_s = S_(s-1) + h_s.

**Intersection check.** Every old vertex label is a base label plus
a subset sum of the previous shifts, between zero and S_(s-1).
For an old and a translated label to coincide, the difference of their
base labels must be

    D_s + (S_(s-1) - old offset) + translated copy's pre-shift offset.

It is a multiple of B. Within either side the only positive base
differences divisible by B are D_t. The two nonnegative extra terms
are subset sums. Any positive one is at least (d+1)B, greater than
the entire spread of the D_t. Thus t=s and the offsets are forced
to be the maximum and zero respectively. Exactly the two rows and
one column of the designated two-edge path coincide. These paths
survive all earlier steps since the reserved residues for different
stages are disjoint.

The maximum-offset copy has sign (-1)^(s-1) relative to the base.
The exchange of row labels for even s makes its two edges agree in
sign with the translated path before subtraction. Both edges cancel.
Removing the common path leaves two internally disjoint paths joining
its row endpoints. Together they form one alternating cycle. The middle
column disappears. The row count obeys m_s = 2m_(s-1)-2, giving

    m = (B-2) 2^d + 2.

In particular m is even. The two perfect matchings differ by one
m-cycle, so their determinant signs are opposite.

**Weights.** Summing a polynomial against Z_d amounts to applying d
finite differences in direction (1,1) and summing against Z_0. Each
difference lowers total degree by at least one. Every affine function
sums to zero against Z_0 since each row and column occurs with both
signs. This proves equality of the two matching sums through degree
d+1. For the diagonal variant the differences preserve i-j and kill
each univariate polynomial of degree less than d outright.

## A target far from both extremes

All labels are below L = S_d + (2d+1)B. Let p = ceil(sqrt(L)).
The recurrence gives S_d = sum_s 2^(d-s) D_s, hence L = Theta(d^2 2^d)
and L <= (2d 2^d + 1)B. We have m >= p-1 by this bound and
m >= 3d 2^d for d >= 2, with d=1 checked directly.

Use the cycle as block A and add 2p blocks of p-1 rows and columns
each, complete internally. There are n = m + 2p(p-1) >= L labels on
each side, so fill unused labels arbitrarily. A directed arc between
blocks supplies all edges from the source rows to the destination
columns. Use only the following two directed rings sharing A.

* The positive ring has A and p-1 other blocks. All its internal
  block edges are blue and its p arcs red.
* The negative ring has A and p+1 other blocks. Those p+1 blocks
  have red internal edges. All p+2 arcs are blue. A stays blue.

In a perfect matching each block sends as many edges out as it receives.
The arc counts are therefore constant u and v on the respective rings,
each at most p-1. The red count is

    k + p u - (p+1) v,     k = (p+1)(p-1).

Coprimality forces u=v=0 at the target. Internal perfect matchings
exist, and flipping A pairs all target matchings with equal weights
and opposite signs. The extremes occur at (p-1,0) and (0,p-1).
For either, remove p-1 edges of a fixed internal matching in each
participating block and match the exposed rows to the next exposed
columns around that ring. The distances are p(p-1) and (p+1)(p-1).

Finally take any nonempty row set. If it meets every block, its
neighbors include every column by the incoming arcs. Otherwise an
arc exits its block support by strong connectivity. This adds at
least p-1 columns outside that support to the distinct neighbors
provided by internal perfect matchings. After deleting the endpoints
of any matching of size at most p-1, Hall's condition therefore still
holds on the remaining graph.

## Checks and context

Run `python check.py` for the recursive construction, diagonal and
mixed moments and feasible target flow check through d=9.
Run `python expansion.py` for an independent subset-sum expansion
through d=6. The asymptotic claims use the proof above. No Lean
formalization or priority claim is made.

[Zero-cycle labeling](https://arxiv.org/abs/1702.05773) studies a related
obstruction for group labels. Here we need opposite determinant signs
and exact integer equalities for a specified family of weights.
The [affine-slice example](https://github.com/fermionoid/deterministic-exact-matching/blob/99e5b2330b0fb963e7c27561a66a92100cf820fa/research/affine-slice.md)
concerns a different matrix with entries proportional to (lambda+i)^j.
Our finite-difference argument concerns polynomial **exponents**.


## Follow-up

[Reciprocal labelings](reciprocal.md) give a general-graph promise algorithm, a sharp linear list size in a restricted model and an exponential obstruction to counting sign-changing directions.

[Constant matching sums](flatten.md) gives an odd subdivision preserving all red counts while making every low-degree polynomial objective constant on all perfect matchings.
