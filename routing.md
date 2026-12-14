# Budgeted crossing sets and exact matching on a leaf tree

Let the vertices of a loopless undirected multigraph be the leaves
of a supplied rooted tree. An edge has a unique path in the tree.
Give edges integer costs and call a perfect matching affordable if
its total cost is at most B. Parallel edges have distinct identities.

**Binary tree theorem.** For red-edge counts one can find one perfect
matching for every attainable count through B in deterministic time
polynomial in the input and

    W = sum over tree edges of the number of distinct crossing
        edge sets realized there by affordable perfect matchings.

The sets are found by the algorithm. There is no bound on how many
edges a set may contain. The same statement for general costs has
an additional polynomial dependence on the sum of absolute costs.

**Arbitrary degree theorem.** At an internal tree node the components
on removing it give directions, with leaf sets called shores. Each
matching path through the node joins two directions. A direction is
heavy if at least two matching paths use it. The local profile H
consists of all through edges incident to at least one heavy direction,
retaining graph edge identities. Write R for the sum over internal
nodes of the numbers of distinct affordable profiles.

With additive abelian group labels, a cheapest affordable matching
avoiding any one label can be found in time polynomial in the input
and R, provided the remaining local graphs described below are BvN.
This includes prescribed parity with unrelated integer costs.
The BvN condition suffices if at each node the graph on directions
joined by input edges has no two vertex-disjoint odd cycles. In
particular binary trees always qualify. Group operations and equality
on the sums used must be efficient.

For context, [perfect matching width](https://doi.org/10.37236/10716)
uses maximum crossing counts over perfect matchings in a subcubic
layout. Here the budget selects which sets must be retained. In
the second theorem even a large family of singleton choices at
many directions is processed jointly. Both W and R can be exponential.

## Generating exactly the affordable profiles

Fix one node. A search may force and forbid specified edges and
declare some directions light (at most one crossing). Test feasibility
under budget with one ordinary minimum-weight perfect matching
computation. Check forced edges are disjoint and allowed, remove
their endpoints and charge them as fixed. For each declared light
shore add a penalty L per crossing, where

    L = 1 + 2 sum_e |cost(e)|.

For any perfect matching the crossing count of a shore has the
parity of the shore size. Thus the sum of crossing counts has a
known lower bound, the number of declared odd shores. Attaining
that bound is exactly lightness of every declared shore. The
penalty first minimizes the count sum and then original cost.
Include the forced edges in checking counts and total cost. This
works even with negative costs. A failure to find a perfect
matching or to meet either test prunes the branch.

Process directions in order. One branch declares the next direction
light. In the other branches guess the first two crossing edges in
a fixed order, force them, and forbid all other earlier crossings
through the second. Decide all remaining crossings of this direction
by binary inclusion or exclusion. Prune with the test at every
step. Every surviving heavy direction now has its full set fixed.
At the end the forced set is precisely H. Conversely H recovers
its heavy directions by counting incidences, so determines every
branch decision. The witnesses at a leaf may differ on light paths
but no two leaves output the same H. Each successful test has an
output descendant. Polynomial depth and branching give polynomial
delay, including initialization and termination.

## Joining subtrees

A message is indexed by the exact set of edges crossing the subtree
boundary. Charge only edges with both ends in the subtree, each
at the lowest common ancestor of its ends. A leaf accepts any one
incident edge with zero internal cost and label. At the root the
outside direction is empty. Assume at least two leaves.

For fixed H all touched directions have their complete incidence
sets specified, even those touched only once. An extra path there
would either touch an already heavy direction or make a new one
heavy, changing H. Untouched even shores use no path. Untouched
odd shores must be paired by single paths. If the parent direction
is among these, try each individual edge to an available child as
its sole crossing and remove both directions from the pairing.
Otherwise H specifies the parent boundary. All child boundaries
already determined are looked up directly. Impossible lookups
discard that choice. Charge the edges of H between children, and
leave those leading to the parent uncharged.

On remaining odd children form a graph with one vertex per child.
For each original edge joining two such children, consult both
messages with that same singleton edge ID. Make parallel options
carrying the two internal contributions plus that edge's own cost
and label. A perfect matching here completes all boundary choices.
Every combination expands to an actual partial matching since the
children are disjoint and both ends agree on the exact edge ID.

In avoidance mode keep the cheapest representative and the cheapest
with a different label in each message. This preserves the optimum
against any one forbidden label after a fixed outside contribution.
Apply the same rule to unions and independent sums. Use the
[two-entry BvN algorithm](double.md) on the local graph to obtain
its two representatives. BvN means the degree-one nonnegative
polytope is integral. With no two disjoint odd cycles every spanning
degree-two multiset splits into even cycles, which suffices for that
algorithm. The condition survives vertex deletion. BvN alone on
the untrimmed graph is not used as a hereditary promise. The code
propagates an obstruction from the local solver if encountered.

Profiles are filtered by global affordability, but their combinations
might exceed budget. Conceptually solve over all matchings satisfying
the local profile lists, without any further cost pruning. Every
affordable matching remains in this family and every root expansion
is genuine. Thus final filtering at B is exact, even for negative
costs. There are at most one plus the edge count parent choices per
profile. No step enumerates all combinations of light paths.

## Exact counts

On a binary tree there are at most three directions at a node,
so after resolving the parent there remain zero or two children
to pair. Try every single edge option directly, storing one witness
per internal cost instead of two labels. Independent sums use
ordinary set addition of costs and unions keep one witness per
value. This proves exact recovery by the same induction. Each
profile is determined by the three incident crossing sets, hence
R is at most the number of internal nodes times (1+W)^3. For
red counts the cost table has at most half the vertex count plus
one entries. No polynomial claim is made for arbitrary binary
costs in this exact mode.

## Separations and checks

* In a complete graph on 2r vertices color a fixed perfect matching
  blue and everything else red. At budget two every edge is usable,
  but every affordable matching changes at most two blue pairs.
  There are only O(r^2) affordable matchings. A balanced cut
  separating all blue pairs already has r simultaneous crossings.
* For arbitrary degree take 2t disjoint triangles, t per side.
  Internal edges cost zero and all edges between opposite sides
  exist and cost one. At budget t each triangle uses exactly one
  external edge. Put the triangles as binary subtrees below a common
  root. The root has only the empty profile, yet there are t!
  pairings of triangle directions. The residual graph is bipartite.
  Inside a triangle every profile has bounded size. At higher budgets
  the algorithm also permits repeated crossings when affordable.
* In the [Petersen ring](mixture.md) group copies by a binary tree
  of consecutive intervals with a binary tree inside each copy.
  Each tree cut crosses at most eight graph edges between copies
  for an interval, or a constant number for a subset of one copy.
  Thus exact mode is polynomial here at every budget. On six copies
  the cost-five false returns from averaging are rejected.

Run [routing.py](routing.py) beside [double.py](double.py) with
NetworkX 3.x. The function route uses cyclic labels by default.
With exact=True it returns one witness per affordable cost on a
binary tree. The finite audit checks profile enumeration against
brute force, both modes on signed costs and parallel edges, the
triangle example and the six-copy ring. The recursive reference
implementation is intended for small tests. The proofs are by
hand and the bounds depend on the supplied layout and budget.

