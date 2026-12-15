# Half-size marked packings on cubic expanders with every edge usable

In a marked cubic graph each vertex points to one neighbor. A legal
packing is a collection of vertex-disjoint cycles using the pointed
edge at every visited vertex. Its size is the number of vertices
visited. A mutual pair consists of two vertices pointing to each other.

**Theorem.** Given a simple red-blue graph on even n >= 4 vertices
and a target 0 <= k <= n/2, one can construct in polynomial time a
marked simple cubic graph H on N = O(n²) vertices with all the
following properties.

* H is 3-vertex-connected, has constant positive edge expansion
  uniformly over the construction, and N is divisible by four.
* Every edge lies on a legal single cycle. Each edge can even be
  included in a packing activating all mutual pairs.
* There are n/2 mutual pairs and no other directed cycles of marks.
  Every subset of the mutual pairs can be the exact active set.
* For each j from zero to n/2, perfect matchings with j red edges
  correspond bijectively to legal packings of size N/2 + j - k.

This combines [full support](live.md) with the [expander and
half-size reduction](ringshift.md). The latter used cross links
that could never be traversed. Here even the expander links are
usable. The qualifiers matter: usability is over all sizes, and
the auxiliary links will be excluded from the encoded interval by
their weights. No claim is made about pruning that uses the target.

By [the three-port rule](short.md), replace each vertex by a red
three-vertex path with its marked port in the middle and use blue
edges between ports. An omitted blue edge represents a packing edge;
each visit uses exactly one red edge and the completion is unique.
Every blue edge occurs in the all-blue perfect matching. Each red
edge is usable by taking a legal cycle through its unmarked port.
Thus the expanded graph is matching-covered, and no edge is forced
in all perfect matchings. Connectivity and expansion in the theorem
refer to H. Without the marks, [the cubic interval theorem](cubicband.md)
already gives a half-size packing for all sufficiently large H here.

## 1. Ports and depths

Put r=n/2 and number the input vertices cyclically from 0 to n-1.
Use one rooted tree per input vertex. Opposite roots i and i+r point
to each other. Every nonroot points to its parent. The other two
ports at each vertex lead to children or to links between trees.
Depth counts vertices starting at one.

As in live.md, an active tree contributes exactly one path from
the root to a link. The used links match the active trees, which
come in mutual pairs. Conversely those choices give a unique
packing. A used link contributes the sum of its endpoint depths.
There is no constraint on the colors or degrees in the input
beyond simplicity. Write m for the number of edges and R for the
number of red edges.

## 2. Bottoms and guards

Set h = 1 + ceil(log2(n-1)) and g = r+50. The bottom of each tree
is a full binary tree of h levels. Give each incident input edge a
different last-level vertex. For a red edge add one extra child at
the smaller indexed end and use that child instead. Join assigned
ports by real links. If R+k is odd add one extra child at an
unassigned last-level vertex of tree zero. Such a vertex exists
because n-1 is odd and at least three. Denote this correction by e.

The bottoms contain W=n(2^h-1)+R+e vertices and S=W+n-2m spare
ports by counting child and real links. Prepend a guard chain of g
vertices to each bottom. Each guard vertex has one spare port.
Route every spare from tree i to a separate receiving slot on the
backbone of either i+1 or i+2. At a terminal (vertex with no child)
make sure the two links go to distinct trees. With one real link,
at most one receiver choice conflicts. With two spares use both
choices. All indices in these routing rules are cyclic.

## 3. Backbone and expansion links

Above the guard of tree i place a chain of backbone vertices,
starting with the root. Each has one child on the chain or guard
and one remaining slot. First list the auxiliary slots in order:

1. n-1 top slots. Slot j of i links to slot n-j of i+j, for
   1 <= j < n, taking each undirected edge once.
2. All receiver slots assigned to i.
3. n padding slots for chains described below.

Deal this list round-robin into 2n consecutive intervals, keeping
order within each interval. Append five grid slots to each interval.
Thus the root is the first top slot, whose link goes to tree i+1.
No top link joins two roots.

In the first r trees number the intervals in tree order by
(x,y) in the n by n grid, lexicographically. Do likewise in the
last r trees. The five slots in a first-half interval connect to
the corresponding positions in second-half intervals indexed by

    (x,y), (x+2y,y), (x+2y+1,y), (x,y+2x), (x,y+2x+1) mod n.

Each map is a permutation. Positions remain distinct even when
images coincide. There are no links inside a tree in these rules.
The number of backbone vertices is

    B = n(n-1) + S + ng + n² + 10n² = 12n² + W - 2m + ng.

## 4. Padding with usable links

Number padding slots from 1 to n in each original list. Pair
corresponding slots of opposite trees. Distribute

    Q = (11n² - 2m + 2ng + 2nh + 2k)/2

integer units as evenly as possible among the n²/2 slot pairs.
For a pair receiving u units grow a chain of length 1+u from
each slot, with the first new vertex pointing to the slot.
Join corresponding nonterminal chain vertices by links across
the pair. At each fixed slot number link the n chain terminals
in a cycle in tree-index order. This cycle consists of unmarked
links; a legal packing cannot simply traverse the entire cycle.
Its two neighbors at each terminal lie in distinct trees.

All ports are now filled. The chains have length at most 42 since
g <= 13n and h <= n. All links are simple: the only potential
duplication with the mutual edges would require a top link joining
two roots. At a bottom terminal at most one link is real and
receiver slots are distinct. Terminal cycles have length n >= 4.

## 5. Centering and decoding

If tree i has B_i backbone slots, its baseline depth is
d_i=B_i+g+h. Put D=sum d_i=B+ng+nh. With n²+2Q padding vertices,

    N = B+ng+W+n²+2Q = 2(D+k).

Since D+k has parity R+e+k, N is divisible by four.

Each real link has its two baseline depths plus the red bit.
No endpoint exceeds its baseline by more than one. Each auxiliary
link has an endpoint at depth at most B_i+42 in its own tree:
this includes the padding links and the receiving end of each
spare. Hence it loses at least g+h-42 > r there. Only bottom
extra children can give bonuses, and each link has at most one
such end. Total bonuses are at most r. An inactive tree also
forgoes more than r. Consequently every packing of size at least
D uses all trees and only real links. Its links give an input
perfect matching, and the unique paths have total size D+j.
This proves the simultaneous bijections, including the no cases.

## 6. Support and connectivity

Every two trees share a top link. To use a specified link between
nonpartners, add the top link between their partners. This yields
one legal cycle through four trees. A link between partners gives
one cycle through two trees. Fill remaining pairs independently
with their partner top links if desired. Every parent edge lies
on a path to a terminal link. This proves all support assertions.

Delete at most two vertices. Intact trees remain connected by
their top links. If both deletions are in one tree, any surviving
tree component on q vertices has q+2 outgoing edges. Each deleted
vertex meets it at most once by acyclicity, so an edge reaches
an intact tree. With one deletion in each affected tree, a downward
component contains a terminal whose two links go to distinct trees.
A surviving root component has the mutual edge and first top link
to distinct trees. Thus every surviving component reaches an
intact tree. This also covers just one deletion.

## 7. Uniform expansion

Group equally indexed intervals from opposite halves into cells,
including their padding chains. Each cell is connected by the
identity link. Each tree emits at most g+2^h+1 <= 18n spares
including guard spares, so a tree receives at most 36n. Each
interval has at most 19 auxiliary slots by the round-robin rule,
including at most one padding slot. Thus a cell has at most
2(19+5+42)=132 vertices.

After contracting cells the four other grid families supply the
[Margulis–Gabber–Galil multigraph, Theorem 8.2 of Hoory, Linial
and Wigderson](https://webusers.imj-prg.fr/~julien.marche/Ref_GL_GT/LinialHooryWigderson_expander_survey.pdf#page=65).
Its degree is eight, counting the forward and inverse incidences.
Write c>0 for its uniform edge expansion.

A cut of b edges splits at most b cells. Of the two sets of whole
cells the smaller has at most 9b/c members: its grid boundary has
at most b edges to whole cells opposite and at most 8b incident
to split cells. Choose the side with fewer vertices in cells.
Its number X of such vertices is at most 132(1+9/c)b.

On that side let J count guard and bottom vertices with a spare
attachment and T the rest outside cells. Distinct receiver slots
give J <= X+b. The T vertices induce a forest, since guard and
bottom tree edges are acyclic and each real link has a spare-bearing
endpoint at the larger index. Hence at least T edges leave those
vertices, so T <= 3J+3X+b. The side has O(b) vertices as required.

[livex.py](livex.py) builds the graph and reconstructs link depths
from the marks. It verifies coverage using explicit legal cycles
and compares upper-interval multiplicities with direct input
matching counts by two subset recursions. It also tests vertex
connectivity on a small example. These are finite checks, not a
formalization. No general polynomial algorithm follows from this
reduction.

