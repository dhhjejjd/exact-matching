# Optimizing parity labels in the doubled relaxation

Fix a minimum-cost perfect matching M of a loopless undirected
graph on n vertices with integer costs. Use the [transition graph](double.md)
with one state per vertex. A nonmatching edge uv gives the arc from
u to the mate of v recording the addition of uv and subtraction of
the matching edge at v, and likewise with u and v interchanged.
Write D(W) for the total signed update of a walk W and c(W) for
its cost. Its binary vector d(W) is D(W) reduced modulo two.

Given binary edge labels r, seek the least excess cost above M of
a perfect matching whose label sum differs from M's. Red counts
use the same indicators for cost and label. Keep the costs fixed.

**Theorem.** One can deterministically maximize in polynomial time
the following walk lower bound over all parity relabelings z that
preserve every perfect matching's parity relative to M:

    L(z) = min c(W) over closed walks of length 1 to n
           with z dot d(W) = 1 over GF(2).

An empty minimum is infinity. This is a bound on the excess, not
a matching algorithm. Negative directed cycles are allowed in this
bounded-length formulation. If all cycle costs are nonnegative,
the minimum is unchanged by restricting to simple cycles.

## Separation by two oracles

Any opposite-parity matching differs from M by alternating cycles,
each of nonnegative cost change by minimality. At least one gives
a directed cycle of odd z-label, proving the bound. The simple-cycle
claim follows by decomposing walks when no negative cycle exists.

For a trial threshold T impose the binary equations

    z dot (F xor M) = r dot (F xor M)    for all perfect matchings F,
    z dot d(W) = 0                     for c(W) < T, length 1 to n,
                                        W closed.

Start with no rows, solve the current system and seek a violated
row. For the first family run the deterministic correct parity
matching algorithm of [El Maalouly, Steiner and Wulf, Theorem 19](https://arxiv.org/pdf/2207.09797#page=14)
on labels z xor r, asking for parity opposite to that of M under
those labels. This query has no cost bound. For the second, use
ordinary exact-length dynamic programming from each start with one
parity bit, retaining predecessors to recover a violating walk.

Every added row excludes the current solution, hence increases rank
or makes the system inconsistent. At most |E|+1 additions suffice.
A feasible solution is exactly a valid relabeling with L(z) >= T.
Binary search works since every finite walk cost has absolute value
at most twice n times the largest absolute edge cost. Test one unit
above that bound for infinity.

Equivalently let V be the span of the first family's left vectors
and U the span of the second family's. Feasibility holds exactly
when r vanishes on their intersection. Indeed the prescriptions r
on V and zero on U then define a linear functional on V+U, which
extends to the full edge space. This explains why changing labels
can remove some spurious walks but cannot remove them all.

## A connected family where all edges have cheap completions

For any odd t >= 3 take the Petersen graph in the standard numbering
of NetworkX. Color 01,57,69 red. Here are all its perfect matchings,
obtained for example by branching on the partner of vertex zero.

    P0  01 23 49 57 68
    P1  01 27 34 58 69
    P2  04 12 38 57 69
    P3  04 16 23 58 79
    P4  05 12 34 68 79
    P5  05 16 27 38 49

The first three have cost two and the others zero. The parity
phenomenon is related to the Petersen exception in the study of
[matching lattices](https://www.sciencedirect.com/science/article/pii/0095895687900219).
Only the displayed enumeration is needed here.

For the other piece use rows and columns indexed by a t-cycle with
one leaf L attached at 0. Add blue identities and red arcs in both
directions along its edges. Delete 23 from the Petersen piece and
add a red connector from 2 to row 0 and a blue connector from 3
to column L. Retain the original red arc from 0 to L.

A matching uses both connectors or neither by parity of the cut.
Compressing both restores 23 and a parallel copy of the red 0-to-L
arc, preserving total weight. Thus the optimum is zero (P4 with
identities), and the minimum odd cost is t. Indeed the outside
permutation consists of transpositions and identities unless it
traverses the whole odd cycle. The latter is possible with P4.

Every edge belongs to a matching of cost at most two. For internal
Petersen edges use P1, P2, P4, P5 with outside identities. For
outside edges use P4 and at most one transposition. For the two
connectors use P3 and the swap of 0 and L via the parallel copy.
Consequently deleting edges whose cheapest completion costs more
than the trial budget removes nothing even at budget two.

There is also a maximum of value t+3 with single-flip losses at
most two. Take P1 and outside swaps covering every label, pairing
0 with L by the original arc and pairing the remaining path in
order. An internal flip loses at most two. Outside, a whole lap
loses one, and in a swap tiling the union with the reference swaps
has at most two exposed vertices per path component. Thus one
difference cycle loses at most two identities' worth of red arcs.
A single flip using the connectors must close its outside part
immediately on the selected row-0 to column-L edge, since these
vertices are mates. Its cost change is just the Petersen change.
Swapping colors puts this local bound at the minimum.

## The raw bound is one and the optimized bound is t

Take M of cost zero. Form a spanning degree-two multiset F from
the complement of P0 inside Petersen and doubled outside identities.
It avoids 23 and has cost one. To see that it gives a directed walk
certificate, color copies of F and 2M differently, cancel common
copies and pair the two colors at each vertex. The remaining edges
decompose into alternating closed trails. Orient each trail and read
its transitions. These closed walks decompose further into simple
directed cycles. Their costs are nonnegative since M is all blue,
and they sum to one. Thus an odd cycle costs one and L(r)=1.

Now erase just the three Petersen red labels, leaving their costs
unchanged. Compression shows that this preserves all matching
parities. For every simple directed cycle, the update added to 2M
gives a degree-two multiset as in [double.md](double.md). On the
outside, equal numbers of rows and columns force the multiplicities
of the two connectors to agree, by summing degrees on each side.
Compress them to copies of the same red arc. The outside is now
a bipartite degree-two multigraph and splits into two permutations.
If the cycle has odd new label, one of these permutations must move
at least t labels. Costs inside Petersen are nonnegative. Hence
L(z) >= t, proving equality with the true optimum.

## Why the optimized bound is still incomplete

On the [subdivided prism](double.md) the four perfect matchings have
binary xor equal to the two triangles. Each edge on a rung path is
used twice, and each triangle edge once. This vector belongs to V,
being the xor of four differences from M. It also equals the binary
update of the cost-one closed walk in that note. Its original parity
is odd, so no legal relabeling can increase the bound past one even
though the minimum odd cost is t. Unlike the connected example above,
a cheap-completion filter can discard edges in this prism.

## Simultaneous failure of edge filtering and parity relabeling

Here is a third family, still for odd t >= 3. Start with a t-cycle
and one leaf attached at vertex zero. For every base vertex i make
an all-blue K4 with two designated ports A_i and B_i. For every
base edge ij include all four port connections. The A-A connection
is blue, both mixed connections red, and the B-B connection is
a private three-edge path colored red, blue, red. The expanded
graph is simple, connected and has 6(t+1) vertices.

Compress each B-B path to an option costing two when used through
and zero when only its middle edge is used. Every cluster uses zero
or two ports externally by parity. Thus the number of external A
ends equals the number of external B ends, so the cost, which counts
external B ends, equals the number of connections. Projection gives
disjoint doubled base edges or a single full lap, with possible
isolated vertices. The minimum is zero and the only odd cost is t.
Every edge occurs at cost at most two: internal choices can be made
locally at zero cost, and every connection can be paired with its
complement on the same base edge.

The maximum t+1 is attained by doubling the edges of a perfect
matching of the base. A single flip from such a maximum loses at
most two. A lap loses one. Otherwise compare the two underlying
base matchings. Distinct components of their union have disjoint
cluster sets, and unused path middles outside the union are common.
A single flip can therefore affect just one component, which loses
at most one doubled edge by alternation. Thus swapping colors puts
the local bound two at the minimum here as well.

Fix any zero-cost M. It matches internally in every cluster and
uses the middle of each B-B path. In the transition graph restricted
to the cluster vertices, zero-cost arcs form a strongly connected
graph: inside a K4 they give a bidirected K2,2 between matched pairs,
and A-A connections link these pieces in both directions.

Suppose a legal relabeling had L(z) > 1. All simple directed cycles
of cost zero or one would have zero label. Hence zero-cost core
arcs have labels given by binary potential differences, by comparing
walks with a common return. Each mixed connection arc also satisfies
this potential rule by closing it with a simple zero-cost return
path. But a perfect matching going around the base cycle using
only mixed connections differs from M by alternating cycles entirely
in this core. They would all have zero label, contradicting the
original odd difference. Thus the optimized bound is still one,
for every minimum reference, even after edge filtering at budget two.

**Fixed costs matter.** On this last family give every connection
cost one, charging the B-B path only on its first edge, and use
the new costs modulo two as labels. All matching costs are preserved
by the counting identity above. In a directed return the private
path must be traversed through whenever entered, since its middle
edge belongs to M and both internal vertices have degree two.
Contracting cluster steps now gives a closed base walk with length
equal to the return cost. Odd cost requires at least t steps.
This joint change of costs and labels recovers the exact bound here.

Run [relabel.py](relabel.py) with NetworkX 3.x and [double.py](double.py).
The finite audit substitutes exhaustive matching enumeration for
the polynomial correct-parity oracle. It checks all three families,
including zero-cost core connectivity for every minimum in the last
family, and tests separation and the cost repair on a selected
minimum there. No Lean formalization or priority claim is made.
General Exact Matching remains unresolved.
