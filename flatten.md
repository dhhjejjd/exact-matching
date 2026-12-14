# Exact Matching with constant matching sums

A restriction of the [Exact Matching problem](https://doi.org/10.4230/LIPIcs.STACS.2023.29)
still encodes every instance. Start with any even-order simple graph G
with n vertices, e edges and a red target k between 0 and n/2.

**Reduction.** For any fixed D >= 2 there is a deterministic construction
of a labeled odd subdivision, with extra forced pairs if needed, on
O_D(n+e) vertices. It has the following properties.

* Perfect matchings correspond bijectively, with exactly the same red
  counts. The relative Pfaffian signs can be preserved.
* For every symmetric polynomial P of total degree at most D, the sum
  of P(i,j) on a matching is identical for **all** perfect matchings.
  The labels are consecutive integers. On bipartite inputs the graph
  stays bipartite and symmetry is unnecessary when the two sides
  specify the argument order.
* The reduction remains polynomial in input size for D = O(log(n+2)).

Thus minimizing any such weight on the target family can leave the whole
family intact. This holds even for a sequence of lexicographic objectives
in the same labels. In particular, if the original target Pfaffian terms
sum to zero, the corresponding weighted terms with the transported signs
still cancel identically. The statement concerns polynomial **exponents**.
It gives no hardness lower bound for Exact Matching. A graph-dependent
permutation of the labels or suppression of the paths can undo the effect.

## A path through two virtual zeros

Put d = D-1. Orient each original edge from x to y for the construction,
using original vertex labels 1 through n. In a bipartite graph always go
from the row side to the column side. For this edge we will create an
odd path whose alternating sum, starting positive, is

    P(x,0) - P(0,0) + P(0,y).                              (1)

For nonsymmetric P read every path edge with its local row endpoint
first. The two virtual zeros disappear before assembling the graph.

Use the [signed cycle construction](README.md) with B = 4d+2 instead
of 4d and the following changes. Reserve rows x,0 and columns 0,y at
indices 0,1. Thus the initial signed cycle contains the path

    x --(+)-- 0_col --(-)-- 0_row --(+)-- y.

For s=1,...,d put a=4s-2 and delta=(d+s)B. Use the following integer
coefficients at indices a through a+3.

    rows       a, a+1, a+delta, a+1+delta
    columns    a, a+1, a+delta, a+3

Exchange the last two row coefficients for even s. Multiply all these
row coefficients by g and all column coefficients by h, with g,h > n.
Leave the reserved labels unscaled. At each column j join the row of
index j positively and the next row cyclically negatively.

Start S=0. At step s set t=S+(d+s)B, subtract a copy translated by
(gt,ht), and increase S by t. Here are details verifying that the old
gluing argument applies. On each side labels have form m u + b with
m=g or h and 0 <= b <= n. Translation changes only u. The original
nonzero endpoint has a unique nonzero remainder on that side. The
virtual zero has coefficient 0 and no other base coefficient is 0
modulo B. Hence the only positive base coefficient differences divisible
by B between equal remainders are the reserved wedge spacings (d+j)B.
A collision needs such a difference equal to (d+s)B plus two nonnegative
subset sums of earlier shifts in coefficient units. Any positive extra
is at least (d+1)B, exceeding the spread of all spacings. Thus only
the designated pair of two-edge paths meets, at the extreme offsets.
Its signs agree before subtraction by the even-step exchange. The two
edges cancel, leaving one alternating cycle, as in the original proof.

The unshifted three-edge path survives. The final cycle has
m_d = (B-2) 2^d + 2 rows and as many columns. Its signed sum vanishes
on P since d finite differences leave at most an affine polynomial,
which sums to zero on the initial cycle. Remove the three reserved edges
and both zero vertices. The complementary path has length 2m_d-3,
congruent to 1 modulo 4. Its first remaining sign at x was negative,
so reversing the signs gives precisely (1).

## Distinct labels and size

Choose multipliers greedily, one side of one path at a time. On that
side all private vertices have forms m u + b with u positive and
b in [0,n]. Distinct forms never collide for m>n. They exceed every
original label. Each private form and previously used label excludes
at most one m. There are O(d 2^d) forms per side and O(e d 2^d)
previous private labels. Trying consecutive integers starting at n+1
therefore suffices with m = O(n+1+e d^2 4^d). The largest coefficient
u is O(d^2 2^d) by the recurrence for S. These bounds give the stated
size and polynomial construction time. Fill unused labels through
the maximum, and one further label if needed, with forced blue pairs.
An overall translation of labels preserves the claim. For separate
bipartite numbering fill both sides to the same maximum separately,
pairing unused labels across the sides.

## Matching correspondence and signs

On a path either both ends use it or neither does, by parity of the
interior. Both states have unique completions. Mark only the first
edge red if the original edge was red. The on-state minus off-state
sum is (1), so relative to the sum of the off-state costs every
matching adds one endpoint contribution per vertex and subtracts
(n/2)P(0,0). This is independent of the matching, by symmetry or
fixed bipartite roles.

Choose the product of directed skew signs along each path to be the
original directed edge sign. Traversing backwards negates the product
because the length is odd. The ratio of matching signs on an alternating
cycle is minus the product of the directed signs around that cycle.
This follows by comparing the two cyclic pairings in traversal order.
Hence every sign ratio is preserved. For ordinary bipartite determinant
signs the same conclusion follows because replacing an edge by a path
of length 1 modulo 4 preserves the cycle half-length parity.

## Exponentially many directions on the minimum face

Apply this construction at fixed D to the all-blue chains of diamonds
in [the reciprocal-label note](reciprocal.md), with chain length parameter
l and target zero. The original graph has O(l) vertices and edges.
For **any** skew signing of the new graph, path products induce an
original signing. Each original negative single-cycle direction lifts
to a distinct negative single-cycle direction. All are on the minimum
face at once. Thus at least 2^(4l) sign-changing primitive directions
survive on O_D(l) vertices, for every signing. This rules out bounding
their number polynomially just by restricting to minima of these
objectives. It does not show that their signed sum must vanish for
every signing.

## Optional high-degree version at an interior target

The following polynomial enlargement keeps the target correspondence
and equality of weights **at the target**. It removes the visible
degree-two paths as a degree obstruction. It does not hide all block
structure. Use the core above with W vertices, H=n+1, q=W+5 and
a=q-1. Label additional vertices consecutively. In the bipartite
version preserve the sides. Add 3q dummy blue pairs to the core to
make block A. Each satellite block consists of a private matching of
a pairs with an input and an output side.

Run two directed rings from A back to A through disjoint satellites.
An arc means all undirected edges from the output side of its source
to the input side of its destination. At A use all its vertices for
either role in a general graph, or use rows for output and columns
for input in the bipartite case.

* The first ring has Hq-1 satellites with blue internal edges and red arcs.
* The second has H(q+1) satellites with red internal edges and blue arcs.

Balance at each satellite gives constant arc counts u,v on the rings,
both at most a. Let c count selected red core edges. Since all red
core edges meet original vertices, 0 <= c <= n even for partial
matchings. With K = H(q+1)a the red count is

    K + c + H(q u - (q+1) v).

At target K+k, reduction modulo H gives c=k. Coprimality then forces
u=v=0. All added pairs are forced there. Either ring alone can carry
a units, using all W core vertices externally and enough dummy pairs
to expose 2a vertices in A. This realizes counts 0 and K+Hqa,
both linearly far from K+k in the enlarged order when the target
exists. The total order is Theta(H q^2).

In fact any matching of at most r=floor(a/4) edges extends to a perfect
matching, with no target restriction. Set both flows to f=a-r.
At each satellite expose f pairs including every index touched by a
prescribed arc and excluding all prescribed internal pairs. At most
2r indices are required and at most r forbidden, and the sets are
disjoint. At A keep all prescribed internal edges. Use every remaining
core vertex externally. Complete the external selection to 4f vertices
by using both ends of every dummy pair touched by a prescribed arc,
then fresh pairs. The mandatory total is even and at most W+2r.
Enough fresh pairs exist since 2f <= 3q-r. In the bipartite case the
mandatory totals on both sides agree because the core is balanced and
every prescribed internal edge uses one vertex of each side. Partition
the selection among the four arc ends with f per end, respecting all
prescribed arcs. Complete each arc independently by completeness and
use all unexposed internal pairs. This also gives minimum degree at
least a directly from the arc construction.

## Checks

Run `python flatten.py` for local moments through D=8 and direct
matching enumeration on subdivisions of K4, K6 and K3,3. It compares
projected edge sets, symmetric moments and relative Pfaffian signs.
Run `python capacity.py` for sample capacity inequalities of the
optional version. These are finite checks, not a Lean formalization.
No priority claim is made.

