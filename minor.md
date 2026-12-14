# An odd clique obstruction from triangle and pentagon averages

Use the symmetric red-identity assignment instance of [turns.md](turns.md).
At a minimum A assume every single alternating flip gains at most
two. Contract its swaps in the underlying undirected graph H, keeping
fixed labels as singletons. In the resulting multigraph K give the
ports of each pair opposite bits and singletons bit zero. Remove swap
edges and sign each remaining edge by one plus its endpoint bits
modulo two. As proved in [necklace.md](necklace.md), on every simple
cycle, including digons, the integer

    g = number of same-port turns at pairs minus number of singletons

lies in [0,2] and has the parity of the sign sum.

Subdivide each edge of sign zero into a path of length two and each
edge of sign one into a path of length three, with private interiors.
Call the resulting simple graph G. Its cycles project to simple
cycles of K, and their lengths have parity g modulo two.

**Theorem.** G has no odd K5 expansion. This conclusion needs no
connectivity or density assumption.

**Consequence.** If K is 40-vertex-connected and has an ordinary
K66 minor, deleting at most 76 labels makes H bipartite. Hence at
most 152 pins force an optimum of opposite parity to the all-red
maximum whenever that parity occurs. This is a separate regime
from the stronger 16-pin bound under the density hypothesis in
[necklace.md](necklace.md).

## The local average

A clique expansion consists of disjoint branch trees with a chosen
link edge between each pair. In an odd expansion the trees can be
properly two-colored so every link has like-colored ends. A cycle
of the abstract clique lifts to a simple cycle by joining successive
links along unique tree paths. In an odd expansion each lift has
the parity of its abstract length.

Assign a contribution to each vertex of a lifted cycle. Use zero
on subdivision vertices, minus one on singletons and the same-port
indicator on pairs. The total is g. The contribution summed inside
the branch tree at j is a function f(i,j,k) of just the predecessor
i and successor k in the abstract cycle, including when the two link
ends in that tree coincide. The links are edges without interiors.

Suppose there were an odd K5 expansion. For length m equal to 3 or
5 take a uniform ordered list of m different branch indices and
read it cyclically. At each position the triple is uniform on the
same 60 ordered triples. If the mean of f on these is mu, the mean
gain equals m times mu. Yet every lifted cycle in both experiments
is odd, hence has gain exactly one. The equations 3 mu = 5 mu = 1
are impossible. This proves the theorem. The argument works for any
local transition sum constant and nonzero on odd cycles.

## From an ordinary minor to a bipartite block

An ordinary K66 minor in K gives a K66 expansion in G by extending
the trees through subdivisions and leaving one edge per link.
Properly two-color each branch tree. Give each abstract edge bit
one if its link joins like colors, zero otherwise. The parity of
every lift is the sum of the bits along the abstract cycle.

There cannot be three vertex-disjoint triangles of odd bit sum.
Otherwise join the triangles in a ring using three links, choosing
different terminals on each triangle. This subgraph of the clique
has maximum degree three. It lifts to a subdivision: at a degree-three
tree use the median of its three attachment points, with paths to
them disjoint except at the median. Repeated attachment points
allow zero-length portions. At a degree-two tree use its unique
path. Thus the three odd triangles lift to disjoint odd cycles
linked in a ring. This configuration survives suppression of the
subdivision vertices of G because each of its six terminals has
degree three and so is an original vertex of K. It contradicts
the independent-choice argument of [necklace.md](necklace.md).

Greedily remove disjoint odd triangles, deleting at most six indices.
The remaining clique is balanced: switching each index by the bit
on its edge to one fixed root makes every link bit zero by the
triangle equations. Hence G has a bipartite K60 expansion.

Apply [Geelen et al., Theorem 8](https://www.math.uwaterloo.ca/~jfgeelen/Publications/oddminor.pdf#page=3)
with parameter five. The odd K5 alternative has been excluded.
There is a set X of at most 38 vertices of G such that the unique
block of G-X meeting three branch trees disjoint from X is bipartite.

Project X to a set Z of at most 38 vertices of K. Keep original
vertices and replace a subdivision vertex by an endpoint of its
original edge. If the subdivision vertex lies in a branch tree,
choose an endpoint in that tree. This is possible since each branch
tree contains an original vertex (it supports 59 links), and the
path toward it must first reach such an endpoint. In particular
every branch tree hit by X is hit by Z.

The subdivision of K-Z survives in G-X and is 2-connected. At least
22 branch trees avoid Z and hence X, each retaining an original
vertex in that subdivision. The block containing the subdivision
is therefore the bipartite block above. All signs on K-Z sum to
zero around cycles. As in [necklace.md](necklace.md), potential
bits plus port bits color H after removing the at most 76 labels
in Z. Fix both incidences of each removed label in an optimum to
preserve parity in every completion. This proves the consequence.

## Scope and checks

Take the layer family in [necklace.md](necklace.md) at width 66
and r >= 3. The same swap and gain verification applies. K remains
connected after fewer than 66 vertex deletions, and pairing the
first two layers gives 66 disjoint adjacent branch trees. Average
degree is less than 132. Both h = 66r and the parity gap 2r+1 grow
without bound. The example separates sufficient conditions, not
optimal constants.

Run [minor.py](minor.py) with NetworkX 3.x for exact triple counts,
all switched K6 sign patterns and two layer models. These checks
do not formalize the proofs or the cited block theorem. No priority
claim is made. The auxiliary exclusion alone gives no algorithm
here for graphs without the required large ordinary minor, for
arbitrary colorings, or for unrestricted Exact Matching.
