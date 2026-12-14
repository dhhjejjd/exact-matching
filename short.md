# Three-vertex red paths and mutual marked edges

Consider Exact Matching with a blue perfect matching and red
components that are all paths on three vertices. Contract the
paths. At each contracted vertex mark the blue edge incident to
the middle vertex of its path. We use simple cubic contracted
graphs H, with one mark chosen at each vertex.

**Results.**

1. General Exact Matching reduces to this case with a connected
   simple cubic H having exactly one bridge. For an input on n
   vertices and m edges the construction has O(m+n^2) vertices.
   A single shift of the red count works for all targets and
   preserves the number of witnesses at each shifted target.
2. If r edges of H are marked at both ends, the entire set of
   red counts with witnesses can be recovered in deterministic
   2^r times polynomial time. Thus logarithmically many such
   edges suffice for polynomial time. The reduction in part 1
   has r = n/2+1, so the parameter can grow linearly in the
   original order.

For comparison, if both colors are matchings the union consists
of paths and even cycles. The paths force their perfect matchings
when possible and each cycle offers two choices, so ordinary
subset-sum tables suffice. The step to three vertices already
permits the full problem.

## Local rule

Write 1 on a blue edge when it is **absent** from the matching.
Write 0 when selected. At a contracted vertex let c be the bit
on the marked edge and a,b the other two. The exact rule is

    a + b = c.

All zero uses no red edge. Otherwise the two missing blue edges
expose the ends of a unique red edge. Thus the 1-edges form a
vertex-disjoint union of cycles using the mark at every visited
vertex. Conversely each such packing gives exactly one matching.
The red count is the number of visited vertices.

## Encoding an arbitrary instance

Use n even and positive, without isolated vertices. The other
cases are immediate. Give each vertex v a full binary tree with

    h_v = max(1, ceil(log2 degree(v)))

levels of cubic vertices. The parent port at each vertex is
marked, and its two child ports are unmarked. The bottom level
has 2^h_v outgoing ports in total. Assign one to each original
incidence. Unassigned ports are spare. With spare bits fixed to
zero the root bit is the sum of the assigned bits. A root bit
one chooses one incidence and visits h_v vertices. The internal
bits are unique given the incidence bits.

A relay has a marked input, an unmarked output and one spare port.
It copies its input to its output and contributes one visit for a
one bit. Link the assigned ports of each original edge through
one relay for a blue edge and two for a red edge. The common bit
now denotes selection of the **original** edge. Pair the n roots
arbitrarily and connect each pair of parent ports by a chain of
L = n/2+1 relays. Paired roots therefore have equal bits.

### Fixing all spare bits with one bridge

List spare ports in order, first the unused tree outlets, then
the original-edge relay spares, then the root-chain relay spares.
Combine the last two ports by linking each to a different unmarked
port of a new vertex. Put its marked port back at the end and
repeat until one port remains. Join it by a bridge to the marked
port of a new vertex z subdividing one edge of a K4. Inside the
subdivided K4 mark at every vertex other than z the edge to its
parent in a spanning tree rooted at z.

The bridge bit is zero since no cycle uses a bridge. Propagating
zero down the combining tree forces every spare bit to zero.
The same reasoning down the spanning tree of the cap forces all
its bits to zero. This extension is unique.

The graph is cubic and simple. Each spare belongs to a different
vertex, and every original connection has a private relay. To
check the bridge claim, call the vertex trees and linking chains
the core. Each core component contains an original-edge relay and
a root-chain relay, hence connects to the combining tree. Every
core cycle uses a relay because the vertex trees are disjoint.
If a core edge is a bridge in the core alone, each resulting
side contains a cycle: every core degree was at least two, and
after deletion only one vertex on each side can have degree one.
Thus both sides link to the combining tree and the edge ceases
to be a bridge. No individual spare attachment is a bridge since
its component has other attachments. An internal combining-tree
edge separates a proper suffix of the spare list from its prefix.
Some core component meets both: a cut in the outlet or original
relay portion has a prefix component with a later root relay,
and a cut in the root portion has a suffix component with an
earlier original relay. All cap edges lie on cycles. This leaves
only the stated bridge.

### The target interval

Put

    D = (n/2)L + sum_v h_v + n/2.

When all roots have bit one, the chosen original edges are a
perfect matching and its red count k gives D+k visits. Conversely
every such matching fixes every bit. If q >= 1 root pairs are
inactive, the original choices form a matching of size n/2-q.
The visit count is at most

    (n/2-q)L + sum_v h_v + 2(n/2-q) < D.

So there are no extraneous witnesses anywhere in the target
interval. Expanding H into red paths gives the promised instance.

## Compressing a marked cubic graph

Follow the marked neighbor f(v) from each vertex. Every functional
component ends at a directed cycle. A visited vertex forces all
its successors to be visited. If the terminal cycle has length
at least three, it uses both available packing edges at each of
its vertices. No attached tree can enter. Such a component offers
exactly the empty choice and the whole terminal cycle.

A two-cycle is one mutual edge. Remove the mutual edge to view
its two endpoint trees separately, using only the directed
successor links and including the roots themselves. In an active
pair each root uses the mutual edge and exactly one further edge.
Tracing away from a root, an edge marked at the child continues
the descent. The first edge marked at neither end terminates that
descent and joins it to the descent from another root. A tree
cannot have two descents because its root and every visited child
have only one free continuation. This excludes links back into
the same endpoint tree.

Form a weighted multigraph on the 2r roots.

* Add a zero-weight option joining the two ends of each mutual
  edge, meaning inactive.
* For every doubly unmarked edge between different endpoint trees,
  join their roots with weight the sum of the vertex counts of the
  paths from the edge endpoints to their roots, inclusive. Keep
  the original link for expansion. The two roots may be partners.

Perfect matchings of this multigraph describe the remaining
packings exactly. The chosen paths are disjoint because each tree
is used at most once. Both ends of a pair are active together
unless they take their shared zero option. Insert the mutual edge
for each active pair. The weights count all visited vertices once.

### Subset search

Process subsets of mutual pairs. Store attainable weights of
closed packings and of packings with one open alternating path,
recording its two exposed roots. From a closed state skip a fresh
pair as inactive or start a path with its mutual edge. From an
open path extend at the last root by a positive link to a fresh
pair and traverse its mutual edge, or close by a positive link
back to the first root. Count the positive link weights only.
Run closures before moving on to larger subsets. Every packing can
be built one alternating cycle at a time, oriented to agree with
the starter pair. Intermediate weights are bounded by the order
of H. Finally add the independently available longer cycles by
subset sums.

There are 2^r subsets and polynomially many records per subset.
This direct support DP has exponential space. For related general
matching techniques see [Bjorklund's hafnian algorithm](https://doi.org/10.1137/1.9781611973099.73).
The result here identifies the smaller weighted instance from
the marks. It makes no improvement claim over the general
[subexponential Exact Matching bound](https://arxiv.org/abs/2612.04427).

## Reproduction

Run [marked.py](marked.py) with [short.py](short.py) in the same
directory, Python 3.10+ and NetworkX 3.x. The reduction audit
decodes individual shifted witnesses and checks their multiplicities
on 24 small inputs, including no instances. The packing audit
compares complete spectra with direct perfect matching enumeration
on 40 random cubic graphs and three reduced graphs. The arguments
are hand proofs with finite checks, without a priority claim.

