# Branching on two edges of an odd component

Consider a simple undirected graph with integer costs, an additive
abelian group label on each edge, a forbidden sum b and a budget B.
Group operations and equality on the sums below should have polynomial
bit cost. We seek a cheapest perfect matching of sum different from b
and cost at most B. Call all perfect matchings of cost at most B
affordable, regardless of label.

**Theorem.** For the conflict graph and projection rank rho defined
below, deterministic optimization and witness recovery take

    O(4^rho) poly(input).

No cover or rank is needed as input. This gives an alternative to the
odd-part width and hitting rank in [oddhit.md](oddhit.md). The rank
here is different. The point is that an obstruction of arbitrary
length gives just **two** possible branching coordinates.

## Fix the reference once

Take a minimum-cost perfect matching M, of cost a. Reject if none
exists within budget. Return M if its sum works. Otherwise fix M
throughout the search, even at nodes where M violates decisions.
Write m(v) for the mate of v. For each nonmatching edge uv use both
directions of traversal. Traversing u to v gives a directed arc
from u to m(v), adding uv and subtracting the matching edge at v.
Use these differences for both cost and label.

A node restricts the affordable family by requiring and excluding
some nonmatching edges. Test nonemptiness and additional inclusion
requirements by ordinary minimum-cost perfect matching after checking
consistency, removing forced endpoints and charging forced costs.

Consider directed closed walks with a distinguished first arc. Use
the following tests, with repeated requirements treated as a set.

* Length is between one and half the vertex count. Total difference
  cost is at most B-a.
* The first added edge is feasible in the restricted family.
  At every subsequent step the first, preceding and current added
  edges must occur together in some member of that family. The
  witness may vary with the step.

At the root define H on nonmatching edges. Two distinct edges
incident at v are adjacent in H if on some such walk one is
traversed **into** v and the other **out of** v, using the original
edge directions before the mate step. Ignore labels for H. Every
walk at a descendant passes the root tests.

For a vertex cover X of H, project the indicator vectors of all
affordable matchings onto X. Let rho be the minimum, over covers,
of the rational affine dimension of this projection. In particular
rho is at most the ordinary vertex cover number of H. On bipartite
graphs H is empty since a walk's states all lie on the same side.

## What a node certifies

A completed node either certifies that its restricted family has
no avoiding member or returns a **globally** affordable avoiding
matching costing at most every avoiding member of the restricted
family. A returned matching may violate the decisions at that node.
At the root this guarantee gives exactly the requested optimum.

Find a minimum-cost tested walk of nonzero difference label. For
each first arc, length, current state and last added edge retain a
cheapest prefix and a cheapest prefix of another sum if present.
Extending by a fixed arc translates any forbidden sum back to a
single forbidden sum, so these two entries preserve every needed
minimum under extension and union. Check the budget at closure,
never on partial cost. This is polynomial even with negative cycles.
H itself can be computed by the same search ignoring labels and
tracking two visit bits for each queried pair of directed traversals.

For any restricted avoiding matching Y, the symmetric difference
with M consists of alternating cycles. Each has nonnegative excess
by optimality of M, and one has nonzero difference label. Its
traversal passes all tests, since Y witnesses all the local
requirements. Thus if there is no qualifying walk, the node can
reject. Otherwise the optimum walk cost d satisfies

    a + d <= cost(Y)    for every such Y.

The alternating flip alone need not respect the decisions. This is
why the tests ask for extensions rather than forcing the walk to
contain all required edges.

## Extract the pair

Decompose the walk into simple directed cycles by cutting at repeated
states. Take a negative cycle C among the pieces if possible.
Otherwise take a nonzero-label piece C, of cost at most d. We do
not assume that C itself still passes the local tests.

Apply its update to two copies of M, obtaining a spanning degree-two
edge multiset F as in [double.md](double.md). Each state occurs at
most once on C, so a matching edge loses at most two copies.
At every vertex the added incidences balance the removals by
closure under the mate step. The cost is 2a plus the cost of C.

If all components are even, split F alternately into two perfect
matchings. Both cost at least a, ruling out the negative case.
Their sums add to twice b plus a nonzero difference. One avoids b
and costs at most a+d. Return it, regardless of node decisions.

Otherwise take an odd component. Its matching edges cannot cover
all vertices, so choose a vertex v on it with no remaining M edge.
The two incident added edges e,f are distinct since a doubled edge
forms a component of order two. Both states v and m(v) occurred
on C because both copies of their matching edge were removed.
Hence one of e,f was traversed into v and the other out of v.
Both traversals belong to the original tested walk. Thus ef is
an edge of H even when cutting the walk destroyed compatibility
at the new junctions.

Each of e,f occurs individually in the node's affordable family by
the walk tests. They cannot occur together. **Both bits vary**.

## Depth search

With no depth left at an obstruction, report unknown. Otherwise
try e as a pivot, exploring its present and absent children with
one less unit of depth. If both finish, return the cheaper of
their witnesses, ignoring rejections, or reject if both reject.
The two restricted families partition the parent family, proving
the one-sided guarantee. If the pivot fails to finish, try f in
the same way. If neither succeeds, return unknown.

Fix an optimal cover X for the analysis. At least one pivot lies
in X. Fixing that varying coordinate either way drops the affine
dimension on X by at least one in the restricted family. Induction
on this dimension proves that depth rho suffices at the root.
Trying depths from zero costs O(4^rho) nodes in total since each
node tries at most four children. No bound on the number of
edges or distinct bit classes on the odd component enters the base.

## Comparison and use for Exact Matching

Take the complete graph on 6t vertices with a designated perfect
matching of zero-cost edges, all other edges of cost one, and B=3.
Every tested walk has at most three arcs. All its added edges
therefore occur together in an affordable matching. H is empty.
In [oddhit.md](oddhit.md) the old rank r is at least t. Partition
the vertices into sextuples each containing three designated pairs.
On any one sextuple use two triangles, each containing one full
pair and one endpoint of the third pair. Double M elsewhere.
This costs four, at most 2B. A hitting set must contain an edge
of the triangles in each sextuple. Each selected bit can change
by a two-pair switch within that sextuple, leaving every other
sextuple fixed. These t differences are independent on the selected
coordinates. This separates the parameters, without a claim of
runtime separation or of removing width at the old rank.

For parity, avoiding one value prescribes the other. For the
affordable affine hull, use the normal-vector queries in
[oddhit.md](oddhit.md) with this optimizer. Keep the same reference
M and budget. Each integral normal gives one edge labeling and
one forbidden value, its sum on M. H and rho are independent of
these queries. Each successful query increases the span of known
differences. Failure for a basis of normals certifies the span.
The linear systems on indicator differences admit polynomial-bit
bases by minor bounds.

With red indicator costs, the layout and counting result of
[masksign.md](masksign.md) then gives time

    4^rho 2^O(k^2) poly(input)

for counts at all red totals through B, with k the branch-width
of the true affordable difference space, using the decomposition
result cited there. The walk search concerns actual matchings.
It makes no inference about a signed polynomial coefficient from
support alone. Neither parameter has a general small bound here,
and avoiding one sum by itself does not impose an exact red count.

## Checks

Run `python turnrank.py` beside double.py and oddhit.py with
NetworkX 3.x. It compares the optimizer with direct matching
enumeration for cyclic labels on 250 seeded graphs and nine
structured cases. Paired pentagons exercise negative cycles and
depths one through three. A separate square gives a check where
a returned witness violates a branch decision. The checks do not
implement layout search or constitute formal verification.

