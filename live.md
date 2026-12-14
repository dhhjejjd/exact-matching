# Full support in the marked cubic reduction

Use the [marked cubic model](short.md). Each vertex of a simple
cubic graph H marks one neighbor. A packing is a union of disjoint
cycles using the mark at each visited vertex. Its weight is its
number of visited vertices. Expanding each vertex to a red three-
vertex path with the marked port in the middle and all graph edges
blue gives a bijection to perfect matchings of that red count.
A packing edge means the corresponding blue edge is **not** selected.

**Theorem.** Given a simple red-blue graph G on even n >= 4 vertices,
one can construct a marked simple cubic H of order O(n^2) and an
integer D with the following properties.

* H is 3-vertex-connected. Its marks have exactly n/2 mutual pairs
  and no longer directed cycles.
* Every edge lies on a legal single cycle. Every subset of mutual
  pairs is the exact active set of some packing.
* The positive links in the compressed graph on the n roots have
  complete underlying simple support. Each individual positive link
  extends to a packing activating **all** mutual pairs.
* For every k from zero to n/2 the packings of weight D+k are in
  bijection with perfect matchings of G having k red edges. This
  remains true if one requires all mutual pairs active, or deletes
  every zero option in the compressed problem.

Thus support pruning alone, even with full activation imposed, does
not remove the general problem. Support here ignores the target
weight. Indeed the construction deliberately puts auxiliary links
below the target interval. This is a structural reduction, not a
complexity lower bound or a polynomial algorithm for general
Exact Matching.

## Trees and links

Index the input vertices cyclically modulo n. Each gets a tree.
Root i and root i+n/2 mark each other. Every nonroot marks its
parent. Each vertex has two remaining ports for child edges or
links between trees. Call a vertex with no children a terminal.
Depth counts vertices from the root, including both ends.

In an active tree the packing descends from its root to exactly
one link. Conversely one link at each active root tree, with the
roots active in pairs, uniquely gives a packing by inserting these
paths and the mutual edges. This follows by tracing marks upward
and using degree two at each visited vertex. A link contributes
the sum of the two endpoint depths. Inactive pairs can equivalently
be covered by zero options.

### Bottom of tree i

Use a full binary tree with h = ceil(log2(n-1)) levels of vertices.
It has 2^h bottom ports. Assign one to each incident input edge.
For a red edge insert one extra child on the smaller indexed side
and use one port of that child instead. Join the two assigned
ports for each original edge by a real link. Every other unused
port here is a spare, including the second port of each extra child.

Assign each spare a receiving tree different from its own. At each
terminal choose the targets of its two links to be distinct. This
is possible because G is simple, at least three other trees exist,
and each extra child has only one prescribed link. Write b_i for
the number of spares directed to tree i.

### Stem above the binary tree

Prepend a chain of n-1 + b_i + 2M vertices where M = n/2+2.
The first vertex is the root. Each stem vertex has one child
and one port for an auxiliary link. Use the ports in order.

1. The first n-1 slots realize a complete graph between trees.
   Slot s of i links to slot n-s of i+s for 1 <= s <= n-1,
   using each undirected link just once.
2. The next b_i slots receive the assigned spares bijectively.
3. Match the first M of the remaining slots of i in order to
   the last M slots of its cyclic successor, for every i.

Each vertex now has degree three. All auxiliary links touch a
stem port distinct from those of other auxiliary links at that
tree, and the top links never join two roots. Real links cannot
be parallel by simplicity of G. The total number of spares and
the total graph order are O(n^2).

## The weight interval

Set d_i = n-1 + b_i + 2M + h and D = sum_i d_i. A real link ij
weighs d_i + d_j plus the original red indicator. No link has
more than one endpoint on an extra child. In any packing the
total extra depth bonus is at most n/2. An auxiliary link uses
at least one port at depth at most d_i - M - h in its own tree:
this holds even for a last-block link by looking at its earlier
end. An inactive tree forfeits its whole baseline d_i.

Thus either defect makes the weight strictly less than D. With
neither defect the real links form a perfect matching of G, and
all paths are uniquely determined. This proves the simultaneous
bijections, including multiplicities.

## Connectivity and support

Delete at most two vertices. Untouched trees remain connected
to one another by the complete top links. If both deletions are
in one tree, a surviving tree component on q vertices has q+2
edges leaving it by cubic degree. At most two run to the deleted
vertices since a deleted vertex cannot have two neighbors in
that component of a tree. Some edge therefore reaches an intact
tree. With one deletion per affected tree, each downward component
contains a terminal, whose two links lead to distinct other trees.
A surviving root component has its mutual edge and its first top
link leading to distinct trees. In both cases at least one other
tree is intact. This proves the connectivity claim.

Any subset of pairs can be activated independently by taking the
top link between the partners of each chosen pair. To use any
specified link between nonpartners, take also the top link between
their partners. This gives one legal cycle on four root trees.
A link between partners itself gives one cycle on two trees.
Remaining pairs can be activated independently. Every parent edge
lies above some terminal link, so the single-cycle assertion also
covers tree edges. Mutual edges are covered directly.

In the expanded graph every blue edge belongs to the all-blue
matching. Every red edge is also usable because each unmarked
port belongs either to a link or to a child edge. A packing using
that port selects the corresponding red edge. The 3-connectivity
claim concerns H, not its expansion.

## Checks

Run [live.py](live.py) beside [marked.py](marked.py) and
[short.py](short.py) with Python 3.10+ and NetworkX 3.x.
The checker reconstructs weighted links from marks and compares
matching multiplicities above the threshold with direct input
enumeration. It compares the entire support with the mutual-pair
solver and decodes its upper-interval witnesses. Among 32 test
graphs it checks vertex connectivity separately on eight empty
or complete inputs. These are finite checks of the hand proof.

