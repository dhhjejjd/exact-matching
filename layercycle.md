# When a pair sum lands on a vertex slot

In the [edge mixing theorem](edgemix.md) a sum g_i+g_j could
coincide with any number of other sums. Here we allow it to equal
a vertex gap g_k as well. We give a sharp threshold for the
representative test in terms of the number of such slots, and
a different polynomial algorithm that handles the first failure
case when the constant column is absent.

## 1. One crossing is safe, two can cancel

Start with the paired matrix of edgemix.md. Group edge columns
by sum. At a crossing add the grouped edge column to the vertex
column. Use distinct positive gaps. Consider any square minor.
A representative uses one original column per chosen slot.

With at most one crossing in the minor, a nonzero representative
determinant suffices. Indeed expand the crossing into its vertex
and edge parts. Within each choice use the edge mixing theorem.
Across the two choices the total degree in the constants c_i
differs by one. Every high row using a vertex contributes one,
every edge column uses one high row, and the constant column if
present contributes one. Hence cancellation across choices is
impossible. Necessity follows by expansion. For rank intersect
the original column matroid with the slot partition matroid.

Here is the sharp obstruction. Take gaps 3,4,6,7,9 with undirected
edges {4,9}, {4,3}, {6,3}, {6,7}. Select low then high rows of
4 and 6, and slots 9,3,7,13. In that order the matrix is

    a b 0 0
    0 c d 0
    0 0 b a
    c 0 0 d

The letters here denote directed adjacency variables. In particular
the last row uses 6+3=9 and 6+7=13. The two products abcd have
opposite signs. The rank is three by the leading minor. Choosing
vertices 9,3 and edges {4,3},{6,7} for 7,13 gives a triangular
representative of rank four. This is the translated rectangle
cancellation of [timelift.md](timelift.md), now inside a simple
undirected paired instance. Scaling separate copies by successive
powers of 100 gives an unbounded additive rank gap.

A useful sufficient condition with many crossings is to grade each
vertex by a formal vector e_i. Grade c_i by e_i and a_ij by e_i+e_j.
Every representative term has degree equal to the sum of its low
row grades e_i plus the grades of its chosen columns (zero for
the constant, e_j for a vertex and e_i+e_j for an edge).
Quotient over Q by all differences between edges of the same slot.
For each crossing take vertex grade minus grouped edge grade.
If these differences are linearly independent in the quotient,
distinct vertex-versus-edge choices cannot cancel. The same
representative algorithm then works. This is a polynomial sufficient
test, not a necessary condition.

## 2. A signed algorithm beyond the representative test

Consider any matrix with rows partitioned into layers. In the
base matrix each nonzero cell is one variable, used at most once
within each layer. Reuse between layers is arbitrary. Additionally
allow independent private variables added to arbitrary cells, each
used exactly once. Form the simple bipartite incidence graph of
layers and columns using only base cells.

**Theorem.** If the simple cycles of this graph are pairwise
vertex-disjoint, arbitrary submatrix rank is deterministic polynomial
time over the rational function field. The graph can be connected
and have arbitrarily many cycles.

In particular, with the constant column omitted, take low and high
as the two layers. Each c_i in the high rows is private. For fixed i
the sums g_i+g_j are distinct as j varies, so each remaining high
cell has at most one variable. Only crossing slots can meet both
layers. At most two crossings suffice for the theorem, regardless
of the number of edge-edge collisions. The four-row example is
therefore decidable without splitting away its cancellation.

### Square base minors

The cycle condition survives restrictions. Reject if there is no
support perfect matching. Discard cells in no perfect matching.
Each matching assigns each column to one layer, with layer loads
equal to the row counts. Two assignments differ by a circulation
on the incidence graph oriented from layers to columns. Thus
bridge usage is fixed. After discarding unsupported cells every
remaining bridge must be used, making its column a leaf. Each
connected component therefore contains at most one cycle, since
two disjoint cycles in one component would require a connecting
bridge with a nonleaf column. Components give square diagonal
blocks after permutation. Their determinants multiply even if
variables are shared.

A tree component has one assignment. In a unicyclic component
choose a cycle incidence and branch on whether its column is
assigned to that layer. The circulation difference is now zero
on one cycle edge, hence everywhere. Each feasible branch is a
single assignment. Inside it, after removing unsupported cells
again, the determinant is a signed product of generic determinants
within layers. Each such product is nonzero. With two feasible
branches we must compare the products including signs.

### Comparing products with different variable placements

As in [onebalance.md](onebalance.md), split each branch into
connected components of its allowed row-cell-column support.
Each component determinant is irreducible. Indeed it is homogeneous
of degree one in the variables of each row and each column.
In any factorization the factors are homogeneous for each grading
by comparing minimum and maximum degrees. Each vertex therefore
belongs to just one nonconstant factor, and every allowed cell
occurs and joins vertices assigned to the same factor. Connectivity
finishes the proof.

By unique factorization, cancellation requires a bijection of
associated factors, with multiplicities. For two factors first
require identical variable sets. Test whether every perfect matching
of one satisfies every row and column equation of the other.
For each equation minimize and maximize the number of selected
labels in it over perfect matchings, requiring both values one.
Repeat in reverse. This tests equality of the two labelled matching
families.

Equality also determines the signs up to one common factor. Two
matchings differ on one alternating cycle exactly when their union
contains just two perfect matchings. This is intrinsic to the
labelled family. On a cycle with h changed edges from each matching
the sign ratio is (-1)^(h-1) in either representation. Such moves
connect the family by flipping the cycles of a symmetric difference
one at a time. Hence the two polynomials are associates precisely
when the family tests pass.

Pair equal classes greedily. If any factor is left over the sum is
nonzero. Otherwise transport one matching from the first branch
factor by factor using the labels. Compare the two permutation
signs in original row and column order. This includes all block
and allocation signs. Opposite signs give zero, equal signs give
a nonzero sum in characteristic zero. The comparison is between
factor products, so repeated factors are harmless.

### Rank and private variables

For column independence extend a nonsingular row minor one column
at a time by trying each unused row. A pivot exists exactly when
the new column increases rank, by elimination. For each actual
column offer its base vector and a unit vector for every private
entry. Intersect the vector matroid with the partition matroid
allowing one choice per column, as in [slotforest.md](slotforest.md).
The private monomial identifies all unit choices in a minor
expansion. To test vector independence reject repeated units and
project away their coordinates before testing the base columns.
This proves the rank claim.

## Checks and limits

Run `python layercycle.py` alongside onebalance.py, slotforest.py
and slotpivot.py. It compares against integer signed expansions on
the translated rectangle, a pair of rectangles joined by a bridge,
six rings with both sign outcomes, and 1,000 seeded layered cases
with private entries. These checks are finite and not formalized.
The implementation covers the layered algorithm. The grading test
above is a separate sufficient condition. With a constant column,
the high c_i cells need not be private. Neither arbitrary overlapping
cycles nor general Exact Matching are settled by this argument.
