# A directed obstruction to constant pinning at P = 2

Use a simple bipartite assignment graph with N labels on each side.
All identities are red, all other allowed edges blue. View the blue
edges as directed arcs on labels. Weight counts red edges. A decision
requires or forbids one edge. We ask how many decisions are needed
so that ordinary maximization subject to them gives the best weight
of parity opposite to the unrestricted maximum.

**Theorem.** For every k >= 1 there is such a graph with N = Theta(k^2)
and a specified minimum A at which every single alternating flip
gains at most two. The best opposite-parity matching Y is unique.
Any k decisions consistent with Y still allow a matching of weight
at least w(Y)+4k+5. The minimum decision count is Theta(sqrt(N)).

This disproves the constant-pin conjecture with only the one-sided
P = 2 promise, already on bipartite graphs. The [symmetric theorem](symmetric.md)
relies on both blue directions. The earlier [cylinder](cylinder.md)
did not keep P bounded. Here the blue digraph is strongly connected
and its underlying undirected graph is planar.

The lower bound concerns a single restricted ordinary maximum.
It does not rule out other uses of optimization or give a time
lower bound for Exact Matching. In particular bipartite bounded
correct parity matching has a [polynomial algorithm](https://arxiv.org/abs/2207.09797).

## 1. A planar directed layout

Put n = 20k+5. Use columns j = 0,...,n and rows h = 0,...,k+1,
numbered downwards. Write x_j for (j,0). Arc lengths below are
numbers of blue steps after expansion.

* On top use forward steps x_j to x_(j+1) of length two.
* In each lower row use only leftward horizontal steps of length six.
* Join vertical neighbors in both directions with length two.
* Add e from x_n to x_0 and f_i from x_i to x_(n-i) for
  i = 1,...,2k+1. These special arcs have length one.

Draw all special arcs as nested semicircles above the top row.
A vertical ray from the midpoint of the top row upwards meets
them all, each once, with e outermost. On any simple directed cycle
the directions of transverse crossings in ray order alternate by
the Jordan curve theorem. All f_i cross the same way and e in the
opposite way. Since e cannot lie between two f_i on the ray, a
simple cycle uses at most one f_i, hence at most two special arcs.
Opposite vertical arcs may be drawn side by side.

## 2. Realizing the local promise

Call grid vertices centers. Split every length-six step into three
length-two steps using two additional private centers. Subdivide
every length-two step once with a private new label called a
singleton. Each center also has its own new leaf joined to it in
both directions. All arcs just described, including the special
arcs, are blue. Add the red identity at every label. There are
Theta(k^2) labels. The grid is strongly connected by the top and
lower rows, and the additions preserve strong connectivity.

A exchanges each center with its leaf and fixes all singletons.
Since no blue arc joins two noncenters, a permutation can move at
most twice the number of centers. Thus A is minimum.

To see the single-flip bound, follow each replacement edge and
then the inverse A edge, recording the current row. An alternating
flip is a simple cycle on these rows. Using a center identity
forces the leaf identity next and closes a gain-two cycle.
Otherwise a blue arrival at a center leads by inverse A to its
leaf row. Its only replacement is the leaf identity, which returns
to that center row and contributes one. Passing through a singleton
removes its identity and costs one. Thus every other flip projects
to a simple directed cycle of centers with gain

    number of centers visited minus number of singletons visited
      = number of special arcs used.

The private centers on a long step force traversal of that entire
step. Section 1 bounds this gain by two. In particular the leaf
and singleton roles cannot be interchanged in the construction.

## 3. The unique best opposite parity

Loss from the all-red maximum N is the number of blue arcs. Odd
loss requires an odd permutation cycle. A leaf only participates
in a blue two-cycle. Every other odd cycle uses exactly one special
arc, by the crossing bound and the even ordinary lengths.

With e alone the return from x_0 to x_n costs at least 2n, with
equality only along the whole top row. With f_i alone the return
needs at least n-2i leftward steps, so the cycle costs at least

    1 + 6(n-2i) > 2n+1.

Consequently the unique optimum Y goes along the entire top row
and back by e, fixing everything else. Its loss is 2n+1 = 40k+11.
Pinning those 2n+1 blue arcs suffices.

## 4. Evading k decisions

Replace a forbidden edge by requiring the Y edge of the same row.
This stronger requirement is consistent whenever the prohibition
was. It suffices to evade at most k required rows. Let step j denote
the whole two-arc top step starting at x_j.

* For a required blue arc on a top step mark that step. We always
  use e. Leaf identities will also always be respected.
* For any other required identity record a blocked label. Attribute
  a grid label or vertical singleton to its column, and every private
  label on a lower horizontal step to the right (source) column.
  Mark both top steps incident to that column, when present.

There are at most 2k marked steps. Choose an i in 1,...,2k+1 such
that steps i and n-i-1 are both unmarked. The candidate pairs are
disjoint. Use the cycle composed of the top prefix up to x_i,
shortcut f_i, the top suffix from x_(n-i), and e. It costs
4i+2 <= 8k+6.

Inside the skipped interval, split the remaining marked steps into
maximal consecutive runs. A run from column a through column b
uses steps a,...,b-1. Its closed column interval is disjoint from
every other run and from the prefix and suffix. Columns a and b
are clean because each has an adjacent unmarked step, so no blocked label
was attributed there.

Follow the run on top, descend at b to a positive depth d, go left
to column a, then ascend. Choose the first depth avoiding all blocked
grid labels and horizontal-step labels attributed to columns in
[a,b] on that row. Vertical segments are safe by endpoint cleanliness.
If there are s blocked labels in those columns, d <= s+1 <= k+1.
These cycles are disjoint. Fix every unused label. This permutation
respects every requirement.

The sum of run lengths b-a is at most 2k. There are at most 2k
runs, and their depths sum to at most 3k by disjointness of column
intervals. The total loss is at most

    8k+6 + 8(2k) + 4(3k) = 36k+6 < 40k+11.

Thus no set of at most k decisions can force the desired weight.
The upper bound in Section 3 proves the claimed order.

## Consequence for loss accounting

For the [one-sided algorithm](bypass.md), P = 2 gives L = 2 and
H = 1 in that note. The target above always takes its upper-end
branch. A congruent matching at least as heavy as Y must have
exactly its weight, by optimality. The forcing proof there would
therefore give at most Q pins. It follows that **every** admissible
charge assignment has Q > k on this family. Optimizing the order of
the greedy charging procedure cannot give a constant Q here.

## Checks

Run [directed.py](directed.py) with NetworkX 3.x. It enumerates
actual alternating flips on miniature layouts, tests odd losses
in a parity double cover and constructs competing permutations.
For k=1 it checks all rows, and for k=2 all pairs of row tags
(including repetitions) used by the construction. Larger cases
are sampled. The miniature layouts test only the local bound.
This is a human proof with finite checks, without Lean formalization
or a priority claim.

