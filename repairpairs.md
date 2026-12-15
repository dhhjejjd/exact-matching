# Marked pairs near the deficiency bound

Let H be a graph on an even number of vertices with unmarked
edges. We also have p lists of marked edges on the same vertices.
Choose one edge per list and complete them to a perfect matching
using only H. Lists may overlap. Parallel edges can be distinguished
by their role. In particular taking p copies of the red list and
H blue asks for exactly p red edges. Different lists also allow
prescribed multiplicities of many colors.

Put 2d = |V| - 2 nu(H), where nu is maximum matching size.
Necessarily p >= d. Write b=p-d. We will use a separate promise
on odd cycles in the union graph G.

For each list, consider vertex-disjoint odd cycles each using
exactly one marked edge, from this list, with all remaining
edges unmarked. Require that **deleting any two cycles of the
family** leaves a graph with a perfect matching using exactly
p-1 marks (with no list restrictions). Assume every such family
has size at most t, with t >= 1. One may drop the mark count
or the pairwise deletion requirement when bounding t from above.

**Theorem.** Decision and witness recovery take deterministic time

    (2+p+t)^O((p+1)(t+1)) N^O(b+1)

for input length N, given the bound t. In particular, for b
bounded by a constant this is fixed-parameter tractable in p,t.
For t=1 and p=d we reduce each list to at most binom(2p,2)
edges in 2^O(p) times polynomial work, preserving completion
against every fixed choice from the other lists. This size
bound is sharp for such preservation.

The t=1 case includes every Birkhoff–von Neumann graph, where
every fractional perfect matching is a convex combination
of perfect matchings. Two cycles as above would contradict
this: put one half around each odd cycle and one on the
remaining matching. The positive support contains no perfect
matching. The condition also holds if H together with any
one list is bipartite, even with different bipartitions for
different lists. Neither condition on its own is required.

This addresses the paired endpoint choice that arises when
a surplus layer must be repaired internally. Compare the
separate endpoint tests for bipartite layers in
[fermionoid, Sections 4–6](https://github.com/fermionoid/deterministic-exact-matching/blob/5eb8ff222a4c24ac3f570036ad039948b7d8f7a8/research/span.md).
Our tests require actual residual matchings. They cannot be
assumed for a low-rank term of a determinant expansion.
Also, at p=d a **single** repeated list asks only for minimum
marked cost, already polynomial by ordinary matching. Multiple
lists, simultaneous preservation and the extension to b>0 are
important distinctions here.

## 1. The exposure matroid

First take p=d>0. The sets exposed by maximum matchings of H
are bases of a representable matroid of rank r=2p. Here is
the argument via the [Gallai–Edmonds theorem](https://www.kth.se/social/files/568a45dbf2765427a45255e2/GallaiEdmonds.pdf).
Write D for vertices that can be exposed, A for their outside
neighbors, C for the rest, and Q for the components of H[D].
Each component of Q is factor-critical, C has a perfect matching,
and maximum matchings pair A to distinct components of Q,
leaving one exposure in each remaining component. Conversely
any such assignment and any such choice of exposures work:
match the indicated A edges and complete each odd component
except at its designated vertex.

Thus on Q take the dual of the transversal matroid presented
by the A neighborhoods. Replace each component by parallel
copies for its vertices and make A and C loops. Representability
follows by taking the A by Q matrix of independent variables
at incidences, zeros elsewhere. A full row minor is nonzero
exactly for a transversal by distinct monomials. A nullspace
basis as rows represents the dual, by complementary bases.
No numerical representation is needed: X is independent
precisely when nu(H-X)=nu(H). This gives closure tests using
ordinary matching and handles loops.

Fix all but one slot in a successful solution. Their endpoint
set W is independent of size r-2. Contracting W leaves rank
two, with W itself treated as loops when considering new edges.
The remaining pair must be independent there. Equivalently,
in J=H-W of deficiency two it must be exposable by a maximum
matching. Indeed both H and J have the same matching number.
Let L be the closure of W in the original matroid. A failing
pair either touches L or has both endpoints in one nonloop
parallel class of the contraction. Call such a class bad if
it contains a failing pair of this list. Its union with L
is a flat of the original matroid.

## 2. Distinct bad classes give disjoint odd cycles

We show that at most t classes are bad. Use the decomposition
of Section 1 afresh in J, with component set Q and neighbors A.
For every nonempty S in A,

    |N(S)| >= |S|+1,

where neighbors are components. Indeed each component can
be left unused by some assignment of A. Two distinct components
cannot both be left unused exactly when both belong to N(S)
for some S attaining equality, by Hall after their deletion.
All components in any such neighborhood are therefore parallel
as exposures. Two equality neighborhoods that meet have an
equality neighborhood as their union. For intersecting sets
S this follows by submodularity and the displayed inequality.
For disjoint S it follows by saving at least one common neighbor.
Consequently each nonsingleton class of components is one such
neighborhood. Single components need no S.

Take the region of a class to consist of its components and
the corresponding S, empty for a singleton. Regions of distinct
classes are disjoint since a shared A vertex would have a
common neighboring component. In any maximum matching exposing
a specified vertex of that class, exactly |S| other components
are available there for S. They must all be used by S.
Thus the region minus any one specified component vertex
has an internal perfect matching. Also the exterior of two
regions is perfectly matchable: expose one vertex of each by
independence and restrict the matching to the exterior.

For a failing marked pair xy in the class, compare the two
internal matchings leaving x or y exposed. Their symmetric
difference gives an even x-to-y path. Closing it with xy
gives an odd cycle with just that mark, and the remainder
of the region has a perfect matching by restriction.
Choose one cycle per bad class. Deleting any two leaves their
regional remainders and the exterior perfectly matchable in J.
Restoring the p-1 fixed marked edges gives precisely the
pairwise property in G. This proves the bound.

In particular, for t=1 all failing nonloop pairs lie in a
single flat P consisting of L and one parallel class. If
there is none take P=L. Every pair independent modulo L has
at least one endpoint outside P.

## 3. Computing the sharp list bound when t=1

The familiar exterior-square bound for representative pairs
uses an explicit linear representation. See
[Fomin, Lokshtanov, Panolan and Saurabh](https://sites.cs.ucsb.edu/~daniello/papers/efficientRepSetJ.pdf).
Here only the closure oracle is used. The odd-cycle lemma is
what makes the following weaker separation test sufficient.

Scan a list, initially retaining nothing. For the next pair xy,
ask whether flats I contained in K (equality allowed) exist with

* x,y independent after contracting I, and at least one outside K,
* each previously retained pair touching I or contained in K.

Retain xy exactly on success. A pair that is the first successful
completion of a fixed genuine context is retained: use I=L and
K=P. Thus every context admitting any completion admits a
retained one. One may scan in order of increasing cost to keep
a cheapest completion as well.

To search, start with two empty spans. If the first condition
fails, stop that branch since the spans can only grow. If some
earlier pair uv violates the second, either add u or v to the
first span and also the second, or add both to the second.
Close after each change. One branch stays within any witnessing
flats that contained the old spans. Total rank strictly increases
and is at most 2r. This is a three-way search of depth at most
2r with polynomial work at each node.

For the size bound use the representation only in the proof.
On acceptance choose a functional f vanishing on K but nonzero
on at least one of x,y. Modulo I the two vectors are independent,
so choose g vanishing on I whose values on x,y are independent
of the pair of f values. The alternating form

    (u,v) -> f(u)g(v) - f(v)g(u)

vanishes on every earlier retained pair and is nonzero on xy.
Each accepted wedge therefore increases rank, proving the
binomial bound. For sharpness let H be empty on 2p vertices
and allow all pairs in each list. There is no odd cycle with
just one marked edge. Any designated pair can be forced as
the last choice by pairing all other vertices.

## 4. More than one bad class

Consider ordered pairs. For each bad class choose one endpoint
of a successful pair outside the associated flat. Require that
side to avoid that flat. If either side received no test, require
it to avoid L. All tests pass on the successful pair. Any pair
passing them avoids loops and cannot be a failing pair of this
list. There are at most t+1 tests, with at least one per side.
Repeat tests to reach t+1 and reverse the ordering if necessary.

For each split a+b'=t+1 with 1 <= a <= b', scan both orientations.
Keep a pair if some a flats on the first side and b' flats on
the second are all avoided by its respective endpoints, yet hit
every earlier retained ordered pair on some tested side.
Search as above, adding the corresponding endpoint of an unhit
earlier pair to one of the t+1 spans. Depth is at most r(t+1).
For each span take a functional vanishing on it but nonzero
on the new corresponding endpoint. Their product separates
the new tensor

    x^(tensor a) tensor y^(tensor b')

from the previous tensors. This gives at most r^(t+1) pairs
per split. Pool the retained unordered edges. If a successful
oriented pair was skipped, an earlier retained pair passed
its tests. Thus this reduction also preserves completion.

Reduce lists independently and take the Cartesian product.
One may replace choices in a solution one list at a time:
each new context is again genuine. Test distinctness and
completion by matching. This costs the stated parameter
factor times a polynomial at equality. For p=0 use ordinary
matching directly.

**Why the extra classes matter.** Take H with centers 6,7
and leaf sets {0,2,4}, {1,3,5} respectively. The second list
forces 01. In the first list, in this order, put

    01, 05, 14, 24, 35, 45.

Only 45 completes. The one-class algorithm retains exactly
the first five. For example the exposure representation is
the direct sum of two rank-two uniform triples. The first
five pass the separation test (also checked by the code).
To pass 45, neither endpoint could belong to I. Since 24
and 35 must be hit, if both were contained in K then K would
contain 45. Suppose 4 is outside K. Then 24 forces 2 into I
and 14 forces 1 into I. Edge 05 must now touch I or lie in K.
Putting 0 into I spans 4, putting 5 there is forbidden, and
putting 0 in K also spans 4. The case of 5 outside K is
symmetric, interchanging the two leaf sets. The two triangles
on 2,4,6 and 3,5,7 witness the violation of t=1. This example
rules out dropping the promise from this particular search.

## 5. Above the deficiency bound

Use the original decomposition of H. Fix a target solution.
Let h count vertices of A not matched by an unmarked edge
to D. Let a,c count marked endpoints in A,C respectively.
For each component i of Q let l_i count its marked endpoints
plus its unmarked edges to A in the solution. These numbers
are odd and positive. From |Q|-|A|=2d and endpoint counting,

    2b = h + a + c + sum_i (l_i-1).

Call i exceptional when l_i >= 3. Pin the following solution
edges, taking their union:

* the partners of the h exceptional A vertices,
* marked edges touching C,
* all edges counted at exceptional components.

There are at most h+c+sum_exceptional l_i <= 3b such edges
since l_i <= 3(l_i-1)/2 on these components. Guess them with
their slot indices for marked edges, rejecting repetitions of
vertices or slots. This includes guessing the empty set.

Remove their endpoints. Close C and every touched D component
by internal unmarked matching on the remaining vertices there,
then remove these parts as well. For the true guess this works:
in a touched ordinary component the single incidence was pinned,
and in an exceptional one all incidences were pinned. No other
edges need leave C. The remaining A vertices must be paired to
distinct remaining components by unmarked edges. Every remaining
marked endpoint uses a different remaining component, with
one incidence in each component overall. Therefore, for p'
slots left,

    |Q_remaining| - |A_remaining| = 2p'.

The residual base graph has deficiency at least this difference
by parity of the odd components and the absence of edges
between them. The true solution gives the reverse inequality.
For every guess test actual deficiency, keeping equality only,
then use the equality algorithm. Its cycle promise persists:
the pinned and closed parts have a fixed perfect matching with
exactly p-p' marked edges. Restore it after deleting two cycles
to obtain the original pairwise condition. This proves the time
bound and recovery.

## Verification and scope

Run `python repairpairs.py` with NetworkX. It tests all absent,
plain and marked choices on four vertices at all targets, seeded
instances with overlapping lists, the two-class obstruction and
the sharp example. It checks decisions against an independent
vertex recursion, validates the returned edges, and exercises
compression from 36 to four pairs on a bipartite example.

The algorithm needs the promised t, not its witnessing families.
It does not bound t or b on general graphs. It uses the support
of actual matchings throughout. No coefficient of a specialized
Tutte matrix is inferred from support. There is no formal
proof-assistant verification.
