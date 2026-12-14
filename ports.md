# A forced odd matching with many ports on many cycles

The [two-terminal reduction](blocks.md) charges a broken alternating
cycle only once. Can we choose the two extreme matchings so that a
small number of expanded cycles suffices? Even for maximum degree
three the answer is negative.

For every odd m >= 3 and even k >= 4 there is a connected simple
red-blue graph on m(6k-4) vertices with the following properties.

* Every edge belongs to some perfect matching. The attainable red
  counts are exactly 0,2,...,2m together with m. There is a **unique**
  odd matching Y.
* For **every** minimum/maximum pair, the symmetric difference consists
  of m cycles of gain two. On each of them at least four vertices
  are incident in Y to edges outside the union of the pair.
* The closest extreme pair in symmetric difference is unique. For this
  pair all 2k vertices of every difference cycle have such incidences.

Thus even with free choice of extrema, a lift allowing at most two
such ports per unexpanded cycle must expand all m cycles to reach the
exact target m. For fixed k this is a linear number of expansions.
For the closest pair even an arbitrarily large constant port limit
fails by taking k large. These are restrictions on this representation,
not computational lower bounds for Exact Matching.

## Construction

Use m disjoint cycles with vertices 0 through 2k-1 locally in order.
Write A for the edges 01,23,... and B for the other side, including
the wrap edge. In each module add internally disjoint paths of five
edges with these endpoints:

* P_i from 2i-1 to 2i+2 for 1 <= i <= k-2,
* Q from 2k-3 to 2k-1.

Join vertex 2 in each module to vertex 0 in the next, cyclically.
The red edges in each module are the wrap, the edge between 1 and 2,
and the first edge of P_1. All other edges are blue. Extend A and B
over each added path by taking edges two and four. Call this state
off. The only other possible state takes edges one, three and five
and is called on. The graph is connected and its cycle vertices have
degree three, with all internal path vertices of degree two.

## Classifying perfect matchings

Each module has even size and exactly two joining edges. A perfect
matching uses both or neither, so the ring of joins is all or nothing.

With all joins present, vertices 0 and 2 are occupied. Vertex 1 forces
P_1 on, occupying 4. Successively each 2i-1 has both cycle neighbors
occupied and forces P_i on. Finally 2k-3 forces Q on. This covers
every vertex exactly once and gives Y of red count m.

Without joins, Q must be off. Indeed, an on path P_i consumes one
even and one odd cycle vertex, whereas Q would consume two odd ones.
Cycle edges also consume one of each. If 0 takes 1, vertex 2 must take
3 since no internal path ends at 2. Inductively each next even vertex
has its possible path from an already matched odd vertex, so the
module uses A. Otherwise the wrap is used and vertex 1 chooses the
edge to 2 or P_1, giving exactly two reds. Thus A is the unique
minimum and every maximum has the wrap in every module. Independent
choices of A and B realize all even counts. Together A, B and Y
cover all edges.

## Why changing the maximum cannot fix the quotient

In a wrap module, let S be the indices of the on paths. No two are
consecutive. If P_i and P_(i+1) were on, vertex 2i would have both
neighbors occupied and no available path endpoint: its only possible
incoming path P_(i-1) would have to be on. Repeating backwards reaches
vertex 2, which has no such path. Equivalently, take the first consecutive
pair and apply the same argument there.

For each i in S the intermediate cycle vertices 2i and 2i+1 must pair
together: their outside cycle neighbors are occupied and the adjacent
paths are off. At the right boundary Q is off as well. Consequently the
matching replaces the two B edges on the segment from 2i-1 to 2i+2
by this middle A edge and the on path. The remaining cycle portions
follow B uniquely, since the wrap fixes the start and these disjoint
four-vertex segments leave even gaps. Conversely all such nonconsecutive
sets work.

Relative to A the difference cycle now detours through each selected
path in place of the three-edge segment. It stays a single cycle and
grows by two edges per detour. This proves uniqueness of the nearest
maximum B. In counting Y ports, each detour removes two intermediate
vertices from the difference cycle and makes both path endpoints
use edges shared with the maximum in Y. The new internal path vertices
also use shared edges. All other original vertices on the cycle still
use edges outside the union. The number of incidences is therefore

    2k - 4|S| >= 2k - 4 floor((k-1)/2) = 4   (k even).

Every intact side change preserves parity. A two-terminal quotient
matching with odd reduced label would lift to Y by the lifting argument
in blocks.md, which needs no splitting assumption in this direction.
This is impossible if even one difference cycle stays collapsed. The
claim also applies to any two-port lift that simply omits same-side
loops. For the closest pair all added paths have internal vertices,
and joins run between different modules, so the quotient is loopless.

Expanding all cycles is only necessary here. In fact the original graph
itself fails the splitting promise. Take the odd cycle of joins and
segments 0-1-2 around the ring, and in each module the odd cycle of Q
and the two-edge segment between its ends. Cover the remaining vertices
3 through 2k-4 in consecutive pairs and the P_i interiors by their off
edges, doubling these pairs. This spanning degree-two multiset has odd
components.

## Verification and scope

[ports.py](ports.py) enumerates perfect matchings directly, checks every
maximum against the unique odd matching, and separately enumerates all
partial cycle contractions for the closest pair. It also tests odd k
with the weaker two-port bound for arbitrary maxima. Run with Python 3.
These are finite checks, not a formalization. The proof concerns actual
matching support and makes no inference from signed coefficient tests.
In particular it leaves open algorithms that transmit multiple ports
jointly or use a different decomposition.
