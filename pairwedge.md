# Few dense pairs and a barrier to optimizing one support

The rank formula in [torickernel.md](torickernel.md) takes a minimum
over a column support S and a set P of proportional pairs. Two
results point in different directions.

* Optimizing P for a prescribed S is NP-hard even for two-term
  translated rows with distinct positive shifts.
* The actual rank has a deterministic fixed-parameter algorithm
  in the number of pairs with at least three shared variables.
  In particular, the hard instances of the inner optimization
  have parameter zero.

Neither statement proves hardness of deciding rank. In the
reduction the matrix always has full column rank.

## 1. Bypassing the support search

Use the paired variable lists of torickernel.md over Q. An occurrence
may be missing. Let k count lists with at least three variables
occurring on both sides. We give a (k+2)^{O((k+1)^2)} poly(input)
bit algorithm for arbitrary rectangular rank.

First peel variables occurring only once. Offer for each column
its remaining base vector and a unit vector for each peeled cell.
Intersect the column partition matroid with independence of the
offered vectors. As in [slotforest.md](slotforest.md), expansion
of a minor in private variables determines the chosen cells, so
the common independent size equals rank. Repeated unit vectors
are dependent and distinct units simply delete their coordinates
in a base independence query. No row or column restriction of
the base increases the number of large lists. We use ordinary
[matroid intersection](https://math.mit.edu/~goemans/18433S11/matroid-intersect-notes.pdf).

### Binomial elimination

In a base query remove whole pairs having at most two occurrences
per row. Call the remaining pairs large, at most k in number. A
removed row with one term pins its column coordinate to zero in
the right kernel. A two-term row x_i z_a + x_j z_b = 0 propagates
a signed variable ratio along an edge from a to b. A self-loop
is allowed. In each connected component propagate from a root.
A pin or inconsistent cycle forces the whole component to zero.
Otherwise every coordinate is a signed Laurent monomial in the
removed variables times one free scalar. Comparing exponent vectors
and signs is exact even when weights repeat.

With n columns and c free components the removed rows have rank
n-c. Add the rank of the remaining rows evaluated on the resulting
kernel basis. In each of these rows the coefficient of a large-list
variable is now zero or a signed Laurent monomial times one coordinate
vector in dimension c. Retaining both rows of a large pair kept
these variables independent of the elimination field.

### A projection preserving every coefficient

The wedge of selected rows is nonzero exactly for independence.
Expand it in the remaining variables. For a given pair a single
chosen row contributes a coefficient vector. Two chosen rows with
coefficient vectors L_i,H_i contribute

    L_i wedge H_i                       for x_i^2,
    L_i wedge H_j + L_j wedge H_i       for x_i x_j, i distinct from j.

Keep the sign from the exterior product, including both assignments.
Different pairs have disjoint variables, so each global coefficient
is precisely a wedge of such local coefficients. No sum over
different allocations between groups is needed.

Each global coefficient uses at most 4k component coordinates,
even when the number of terms per row is unlimited. If c>4k map
coordinate vector i to (1,i,...,i^(4k-1)), numbering from one.
Every set of at most 4k coordinate vectors maps to an independent
set by Vandermonde. Its exterior powers are injective on that
coordinate subspace, so **each** nonzero coefficient survives.
Leave smaller dimensions unchanged. For k=0 elimination already
finished the computation.

### Local bases

For each pair and degree one or two keep a linear basis from the
corresponding projected coefficient list over the Laurent fraction
field. In degree one pool the two possible row choices. This pooling
is legitimate because we ask whether *some* subset of rows works.
Include degree zero with scalar one. By multilinearity some product
of the original lists is nonzero exactly when some product of basis
choices of the same degrees is nonzero. Enumerate these choices and
maximize the sum of degrees with nonzero wedge.

The ambient local dimension is O(k^2). Each coordinate has at most
two Laurent terms. Test basis extension by wedging the candidate
and retained vectors in a fresh exterior algebra on these coordinates.
Each coordinate of that wedge is a determinant of order h=O(k^2)
with at most h! 2^h terms before collection. There are at most
2^{O(k^2)} coordinates. Exponents come from sums of polynomial
length walks and the integer coefficients use polynomial bit length
by the Vandermonde entry bounds and the factorial estimate. All
local lists have at most quadratic input size. The final product
enumeration has (k+2)^{O(k)} choices with smaller expansion costs.
This proves the stated bound. The method bypasses enumeration of
column subsets and uses no random substitutions.

This also applies after the two-layer network linearization in
torickernel.md. The parameter counts large lists in that matrix,
including any shared diagonal. It need not stay small in general.

## 2. Fixed-support optimization

For a fixed S ask whether an admissible P has gain |P|-dim D at
least a supplied threshold. The problem is in NP by the explicit
transversal certificate. We reduce from maximum independent set
on simple cubic graphs, using the hardness result of
[Alimonti and Kann](https://par.cse.nsysu.edu.tw/resource/paper/2016/160607/Some%20APX-completeness%20results%20for%20cubic%20graphs.pdf).
In the construction S contains all columns.

Use a common slot 0 and one distinct large integer label per edge.
At each vertex call its three incident labels a,b,c and form a
hexagon of slots in the following cyclic order:

    0, a, b, c, c-a, c-b.

The last two slots are private. Pair opposite sides, reversing
the traversal on the second side. For example (0,a) is translated
to (c-a,c). Each pair uses two fresh variables in corresponding
positions. Swap the two rows if needed to obtain a positive
translation. The three translation magnitudes are
|c-a|, |c-a-b| and b.

Up to signs the three relation vectors v of torickernel.md are

    e_c - e_(c-a) - e_a + e_0,
    e_(c-a) - e_(c-b) - e_b + e_a,
    e_(c-b) - e_0 - e_c + e_b.

They sum to zero and any two are independent on the two private
coordinates. Thus dimensions add over gadgets for **any** choice
of P, and the gain equals the number of vertices where all three
pairs are chosen.

For one full gadget the three low differences together with D
span all six side differences, of rank five. Hence these low
differences are independent modulo its two relations. If two
adjacent vertices are full, the two five-dimensional spans share
at least the difference from 0 to their common edge label.
Their combined dimension is at most nine, whereas the four relations
and six required low representatives need ten. This failure cannot
be repaired by other pairs. Conversely nonadjacent full gadgets
share only slot 0. Their difference spaces sum directly, as seen
by deleting the common coordinate. Choosing just the full gadgets
of an independent set is therefore admissible. The best gain is
exactly the independence number.

### Labels and the original shift model

For m edges take Q=4m^3+1 and raw labels j+Q j^2+Q^2 j^3 for
j=1,...,m. Add five times the largest raw label to each. Equal
sums of three labels determine the same multiset by digit separation
and Newton identities. The same holds for two labels by padding.
Distinct ordered differences are unique. Simplicity prevents two
vertices from sharing two edges, so the private differences never
repeat. Choose b at each vertex by matching vertices to incident
edges. Hall holds since any vertex subset touches at least 3/2
times its size in edges.

Small differences |c-a| are distinct by uniqueness up to reversal.
They are separated in size from b and a+b-c. The latter cannot
equal a single label by two-sum uniqueness. Equal values of a+b-c
at different vertices would force c to equal the other c by
three-sum uniqueness, and then the other two labels would also
agree as a set. Thus all shifts are distinct and polynomially
bounded. Translate every slot by a common amount large enough to
exceed every shift. This changes no differences. One may now
use the shifts as source gaps and the translated slots as disjoint
target gaps in the paired adjacency model, connecting each source
to its two low slots. Select just the source row pairs and the
indicated slots, omitting the constant.

### Why this is only an inner barrier

All rows have two terms. Along either path of length at most three
from 0 to an incident edge label, propagation uses distinct pairs
and gives a nonconstant signed monomial ratio. The two endpoints
of an original edge use disjoint variables to reach the same slot.
Their ratios disagree, forcing the root to zero. Connectivity then
forces all coordinates to zero. Even deleting one row leaves its
hexagon connected and some original edge between untouched vertices.
Thus these instances are full column rank, and S empty already gives
the optimal global bound. Hardness for prescribed S cannot rule out
a polynomial global algorithm.

## Checks

Run `python pairwedge.py` alongside torickernel.py, slotforest.py
and slotpivot.py. The two rank routines are checked against 400
seeded exact signed expansions. The cubic examples K4, K3,3 and
the triangular prism check distinct labels, full rank and every
subset of full gadgets against the earlier certificate verifier.
These finite checks are not a formalization. The present results
do not decide unrestricted Exact Matching.
