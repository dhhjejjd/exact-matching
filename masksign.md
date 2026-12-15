# One adaptive integer weighting for every extendible edge profile

A fixed library can fail on the [middle-count examples](widthbarrier.md).
Here the weights are chosen **after** seeing the coloring. The cost
of constructing them depends on the number of different vertex
sets exposed along a tree of edges. We also give a way to obtain a
tree from the affine span of matching vectors.

## Result

Take a simple graph on n ordered vertices with red indicators c_e,
a red budget B and a rooted binary tree with the edges as leaves.
For a node with edge set S record the mask of a perfect matching M:
the vertices covered by M intersect S. Keep only masks occurring for
some perfect matching with at most B red edges. Let W be the sum
of the numbers of masks over the tree. No masks are supplied.

For each node and mask U call a red count i extendible if some such
matching uses i red edges from S and has mask U. Let H be the
number of extendible triples (S,U,i), at most (n/2+1)W.

**Theorem.** In deterministic time polynomial in input size and W
we can count the distinct partial matchings at each extendible
triple, recover witnesses, and construct a single integer weighting
1 <= a_e <= H+1 with the following property. For every extendible
triple the coefficient of y^i in the Pfaffian on U using edges in
S with upper entries a_e y^{c_e} is nonzero. We use the vertex
order restricted to U. At the root this preserves exactly the
attainable red counts through B. If only the root needs to be
preserved, the range can be reduced to 1 through n/2+2.

These are nonvanishing statements. The weighted coefficients need
not equal the counts. An infeasible count due solely to insufficient
outside budget can still have a nonzero local coefficient.

## Listing and counting

For a partial specification of the membership bits of U delete at
each specified vertex every incident edge on the wrong side of the
cut. A minimum-red perfect matching test now decides whether that
prefix can be extended. Branch only on successful prefixes. This
uses O(n) tests per listed mask plus a root test per node.

At a fully specified mask, the matching splits into independent
perfect matchings on U using S and on its complement using the
remaining edges. Record the latter minimum red cost b(S,U) from
the same optimum. Every internal matching of cost at most
B-b(S,U) extends. In particular the extension test depends only
on the triple.

At a leaf the empty and single-edge options suffice. At a join
take disjoint child masks A,C with union U and child counts j,l
summing to i. Discard parent triples failing the mask or budget
test. Sum products of child counts. Every extendible union has
extendible restrictions, and every accepted pair of partial
matchings extends since a cheapest outside matching can be used.
Unique restriction prevents double counting. Following a contributing
split down the tree recovers an example.

## Avoiding cancellation at every node

Process the same joins bottom up starting with edge weights one.
Suppose both children already have nonzero signed coefficients on
their extendible triples. Multiply each left edge uv by

    t^{c_uv} z_u z_v.

For a parent triple the signed coefficient is now a polynomial
whose summands are

    sign(A,C) left(A,j) right(C,l) t^j product_{v in A} z_v.

Here the sign is the permutation taking the sorted left and right
lists in concatenation to sorted union order, by Pfaffian expansion.
For fixed U,i the monomial determines A,j and hence C,l. There
is no cancellation between these nonzero summands. Every earlier
triple below the left child is just rescaled by a common factor
depending on its own mask and count.

Specialize the tags one at a time, keeping every current polynomial
nonzero in the remaining tags. A nonzero coefficient in those tags
rules out at most the current univariate degree many values. Thus
positive integers through one plus the sum of those degrees suffice.
Test by collecting the sparse terms after substitution. Each node
has polynomially many terms in W. Each edge accumulates polynomially
many factors of polynomial bit length. The signed sums also have
polynomial bit length by the matching count bound.

Finally revisit each edge weight separately. All H coefficients
are nonzero at the current point and affine in that weight. Each
excludes at most one value. Evaluate at zero and one by the same
signed recurrence, retaining zero values in these temporary tables.
Choose a value in 1 through H+1 avoiding all roots. Repetition gives
the stated bound. Protecting only root coefficients at this last
step gives the smaller range.

## Obtaining a layout by linear algebra

Suppose there is an affordable perfect matching. Let L be any
rational subspace containing all differences of affordable matching
indicator vectors and lying in the kernel of the unsigned
vertex-edge incidence matrix D. Write r(S) for the dimension of
its projection onto S, computed by column rank of a row basis of L.
Use the symmetric submodular connectivity function

    lambda(S) = r(S) + r(complement S) - dim L.

The affine dimension of the masks at S is at most lambda(S).
Indeed the mask differences are images under v -> D(v restricted
to S, extended by zero). On L this map kills both subspaces
supported entirely on one side. They sum directly and have total
dimension 2 dim L - r(S) - r(complement S). Projection onto pivot
coordinates injects an affine space of dimension h into h
coordinates, so there are at most 2^lambda(S) binary masks.

Consequently, given a basis of L, the whole procedure is FPT in
the branch-width k of this connectivity function. Apply
[Korhonen and Oum, v2](https://arxiv.org/abs/2601.04756v2)
to find a tree in 2^{O(k^2)} times polynomial work, then root it
by subdividing an edge. For zero or one edge handle the input
directly. On a supplied tree of width k the bound is single
exponential in k.

For general graphs one computable choice is the span of differences
of **all** perfect matchings on the union of affordable edges.
Find that union by forcing edges one at a time. Fix a reference
matching and maintain known differences. Optimize each member of
a rational basis of their orthogonal complement in both directions
by ordinary weighted matching on the union. Any differing value
gives a new independent difference. Otherwise the span is exact
for that union. This need not be the true budget span. For example
on a three-by-three bipartite graph with red off-diagonal edges
and budget two, all edges occur, but only the identity and three
swaps are affordable. Their matrices are symmetric, whereas the
union admits nonsymmetric three-cycles.

For Birkhoff-von Neumann graphs including bipartite graphs use the
[one forbidden sum algorithm](double.md) instead. Clear denominators
of each normal vector and minimize red cost subject to its sum
differing from that on the reference. Accept exactly those witnesses
within budget. This computes the actual affordable span. Conversely,
given an oracle for actual budget spans one could test avoidance
of one integer sum by checking a reference and whether the label
annihilates the span, then search budgets. We do not assume such
an oracle in general graphs.

## Finding a layout without the budget span

There is a stronger parameterization for general graphs. Let p be
the minimum, over binary edge trees, of the maximum number of
affordable masks on a tree cut. No layout or linear space is
supplied. The procedure above, including counting and simultaneous
weighting, takes **2^{O(p^2)} poly(input)** deterministic time.
The parameter here is a number of masks, not its logarithm.

Start with one affordable matching, or report none. Maintain a
sample of affordable matchings and let L0 be the span of their
differences. This time L0 is a lower approximation. For each
sampled pair M,N consider each alternating cycle of their symmetric
difference. If its signed difference is outside L0, flip just that
cycle on whichever matching does not increase in cost. One direction
always has this property. Add the result and restart. Each addition
increases dimension. At closure all these cycle differences lie in L0.

For **any** cut S the connectivity of L0 is now at most the number
of distinct sampled masks minus one. To see this, quotient L0 by
the sum of its two subspaces supported on opposite sides. This
quotient has dimension lambda for L0. Two samples with the same
mask have every alternating cycle wholly on one side: at each
vertex the two incident matching choices agree on side membership.
By closure their difference therefore vanishes in the quotient.
Differences from one fixed sample generate L0, so at most one
generator per other mask suffices in the quotient.

Consequently even the unknown optimum mask tree has L0 connectivity
width at most p-1. Find a minimum connectivity tree for L0 by the
same decomposition theorem, trying successive bounds starting at
zero. Write k for the resulting width. At each cut enumerate actual
affordable masks by the prefix test, stopping on that cut after
2^k+1 distinct outputs. Compare each mask with the affine image of
the reference plus L0 under the cut map. If one lies outside,
add its affordable witnessing matching, close under cycles again
and rebuild the tree. This also increases dimension. The affine
image contains at most 2^k binary points by the dimension argument
above, so a truncated enumeration necessarily yields a restart.

There are at most as many additions as graph edges across the
whole algorithm. At termination the tree has at most 2^{p-1}
actual masks per cut, sufficient for the earlier algorithm. This
does not require the sampled span to become exact. If the actual
budget span is desired, at each triple retain an affine basis of
its partial matching indicators. Pair child basis elements for
each contributing split and take an affine basis of the union.
All recombinations at a split are legal, and affine combinations
on each side give affine combinations of pairs by multiplying
their coefficients. At the root take the affine hull over the
retained counts. Each basis has at most one more element than
the number of edges, so this also fits the bound.

## Scope and reproduction

Unlike [routing.md](routing.md), which records crossing edge identities
on a vertex tree, the layout here partitions edges and forgets
internal matching identities at each mask. On the hard distribution
in widthbarrier.md at the middle budget, the active rectangles can
be read off from blue components. The trailing all-red complete
block is independent at that budget. It can be handled separately
for nonvanishing by assigning diagonal two and off-diagonal one
there (identity plus the all-ones matrix). Each blue rectangle
can likewise be made nonsingular. All other edges may keep weight
one because they cannot participate at that count. Thus that
distribution itself admits a two-value adaptive solution even
without any layout search.

Run `python masksign.py` with NetworkX and SymPy. The main solver uses
a supplied or balanced tree, returns counts and weights, and checks
every local extendible signed sum by direct enumeration on 48 seeded
graphs and a cancelling square. Three further cases exercise sample
closure and layout refinement. The test layout routine uses exhaustive
subset search in place of the external FPT decomposition algorithm.
It does not implement final affine basis recovery or witness backtracking.
The tests are
finite, without formal verification. W and k can both be large.
No unconditional polynomial bound for general Exact Matching follows.
