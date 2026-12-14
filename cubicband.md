# A universal interval of even packing sizes in cubic graphs

A packing is a union of vertex-disjoint simple cycles. Its size
counts edges, equivalently vertices. Individual cycles may be odd.
In a graph of maximum degree three the packings are exactly the
even subgraphs (all degrees even).

**Theorem.** There are absolute constants A,B such that every
simple cubic graph on n vertices has packings of every even size in

    [ A log³(n+2),  5n/6 - B sqrt(n log(n+2)) ].

For a 3-edge-connected graph replace 5n/6 by n. The packings can
be constructed in deterministic polynomial time. The coefficient
5/6 for general cubic graphs cannot be increased.

There is also an odd version. Given an odd cycle of length q <= n/100,
every odd size in

    [ q + A log³(n+2),  5n/6 - 2q/3 - B sqrt(n log(n+2)) ]

is attainable, by including that cycle. Constants can be enlarged
throughout to cover small orders by an empty interval.

For Exact Matching, replace each vertex of the cubic graph by a
red triangle and keep all old edges blue between their ports.
The blue edges are a perfect matching. The omitted blue edges
are exactly a packing in the cubic graph: each triangle pairs
zero or two ports internally. Thus a packing of size k means
exactly k red edges. Unlike [tricode.md](tricode.md), the cubic
core here need not itself have been built from triangles. This
is not a characterization of all weights or unrestricted inputs.

## 1. Two estimates with degree deficit

Write D = 3N - 2m for a simple subcubic graph of order N and
size m. We will use the following two facts:

* It has a packing of size at least 5(N-D)/6.
* If 5D < N, there is an edge e on two cycles meeting in exactly
  that edge (intersection of edge sets).

Work componentwise. Delete all bridges in a connected component.
Write a for the number of resulting isolated vertices and b for
the number of nontrivial blocks. In block i let h_i,t_i count
vertices now of degrees three and two respectively. There are
a+b-1 deleted bridges and

    D = a + sum_i t_i - 2b + 2.

Here D and N refer to the component. All nontrivial blocks are
bridgeless. A block with h=0 is a cycle. Otherwise suppress all
degree-two paths, obtaining a bridgeless cubic multigraph without
loops: a returning path would leave its third incident edge a
bridge. Parallel edges are allowed.

### Long packing

By [Edmonds' perfect matching polytope theorem, as applied to
bridgeless cubic graphs](https://www.labri.fr/perso/fkardos/Kardos_HabilitationThesis.pdf#page=87)
the constant 1/3 vector is a convex combination of perfect
matchings in the suppressed graph. Vertex equations hold and
each odd cut has size at least three. A perfect matching of
minimum total suppressed-vertex count therefore discards at
most floor(t/3) of the degree-two vertices. Expand its complement
to obtain at least

    h + t - floor(t/3)

vertices. This lower bound also holds for a cycle block.

For t >= 1 we have h + 6t - 6 floor(t/3) >= 10. Indeed t=1
requires h even and at least four by simplicity; for t>=2 the
last two terms alone suffice. The displayed packing size is
thus at least 5(h+2)/6. Sum over blocks and use
N-D = sum_i h_i + 2b - 2. A t=0 block is an entire bridgeless
cubic component, where a spanning packing exists directly.
A tree component gives a vacuous bound. The construction uses
ordinary weighted matching.

### An edge with two independent returns

Call an edge special if it has the two cycles in the second fact.
In a suppressed cubic multigraph repeatedly split a two-edge cut,
capping each side with a virtual edge between the two attachment
vertices. Both sides are connected and the attachments distinct:
a shared attachment would leave a bridge on its third edge.
Each capped side is again cubic and bridgeless, since any return
through the other side can be replaced by its cap, and the cap
has a return inside the side.

Each terminal piece is 3-edge-connected, possibly two vertices
with three parallel edges. Any surviving original edge therein
has two edge-disjoint returns by Menger's theorem after removing
that edge. The two cycles lift back through each split: at most
one uses the virtual edge at that split, and it can be completed
through the other side. In particular any surviving **unsubdivided**
original edge is special in the initial graph.

If there is no special edge, all terminal edges must therefore
be virtual or represent paths with at least one suppressed vertex.
There are at most h/2 terminal pieces, hence at most h-2 surviving
virtual edges (two created per split). Thus 3h/2 <= h-2+t,
or t >= h/2+2. This inequality holds for a cycle block too.
In particular t>=3, and t-2 >= (h+t)/5. The bridge identity
gives D >= N/5 if no block has a special edge. This proves
the second fact also for disconnected graphs by summation.

## 2. Short cycles that give a step of two

In a subcubic graph on at most n vertices one can delete at most
3 epsilon n edges so that each remaining component has a spanning
tree of depth O(log(n+2)/epsilon), for 0 < epsilon <= 1.
In the remaining graph grow a BFS ball until its next layer has
at most epsilon times the ball size. Earlier balls grew by a
factor greater than 1+epsilon. Cut the boundary edges, charging
at most three per next-layer vertex, and set that ball aside.
Summing over the disjoint balls gives the claim.

In a residual graph of order at least 9n/10 and deficit at most
n/20 take epsilon=1/100. Even after these cuts the deficit is at
most 11n/100, so a special edge e exists. Fundamental cycles of
the BFS forest have length at most R = O(log(n+2)). Take R to
be an integer upper bound from the ball construction. Use the
same bound in every such residual graph.

Choose a fundamental cycle C containing e. For each other edge
f of C choose a fundamental cycle containing exactly one of e,f.
Such a choice exists since the fundamental cycles span the binary
cycle space and the two returns show that e and f have distinct
incidence columns. In the union of these at most R cycles, e
still has two edge-disjoint returns. Indeed a one-edge separator
after removing e would have to be an f on C, and then every cycle
in the union would contain either both e,f or neither (use the
cut of size two). This contradicts the chosen distinguishing
cycle. A unit-capacity flow finds the returns.

We have obtained cycles X,Y of lengths x,y with just one common
edge and union size at most R². Their symmetric difference is
a packing of size x+y-2. In two disjoint copies with the same
ordered lengths there are two choices:

* Take X and Y from separate copies, for x+y.
* Take the symmetric difference in one and leave the other empty,
  for x+y-2.

No isomorphism of the copies is needed.

## 3. Building a short interval and extending it

Put L = ceil(sqrt(n log(n+2))). For the odd version first reserve
the given odd cycle and delete its vertices; otherwise let q=0.
Every deletion of v vertices raises the deficit by at most 3v.
All preliminary deletions below other than q total O(L+log^7(n+2)),
so the residual hypotheses in Section 2 hold for large n.
Use fresh BFS cuts for each search; discard those cuts afterwards
and delete only the chosen vertices.

Greedily take 2R times R^4 disjoint short gadgets from Section 2.
At most R^4 ordered length pairs occur, so 2R copies agree.
Use them as R independent pairs. Only those 2R copies need to
remain reserved, restoring all vertices of unused gadgets.
They realize every other integer over width 2R starting at
R(x+y-2) = O(log³(n+2)). If this starting value is odd, choose
R even from the outset. The resulting interval is even.

Use epsilon=L/n in the final BFS decomposition below. Fix in
advance an integer upper bound J=O(L) on its fundamental cycle
lengths, for example 2 ceil(log(n+2)/log(1+epsilon))+5.
Extend the reserved even interval to width at least 2J by
taking optional disjoint short cycles of length at most R from
the residual graph. Use an even cycle alone or two odd cycles
together, leaving at most one pending odd cycle. Each optional
increment is even and at most 2R, so it leaves no gap. Such
cycles exist by Section 2. Their total size when stopping is
at most 2J+3R. The final reserved vertex count, excluding q,
is O(L).

Let N be the remaining order. Apply the final BFS decomposition,
permanently losing O(L) edges. Its graph has

    N = n-q-O(L),      D <= q+O(L),

since the q-cycle has at most q outgoing edges. Section 1 gives
a packing F of size at least 5(n-2q)/6 - O(L).

When q=0 and the input was 3-edge-connected we instead get
n-O(L). Indeed the final graph results from removing O(L) edges
and vertices. If it has at least two blocks after bridge removal,
including isolated vertices, each block has at least three
outgoing edges in the original graph. For b' blocks at most
2(b'-1) incidences are supplied by surviving bridges. The rest
are O(L), so b'=O(L). With one block the same estimate holds.
After bridge deletion total deficit is still O(L). Thus only
O(L) isolated or degree-two vertices remain, and the block
construction covers all degree-three vertices.

Express F as a binary sum of fundamental cycles of length at
most J. Group odd generators in pairs, dropping one if necessary
at loss at most J. Starting at the empty packing, apply the even
generators and paired odd generators by symmetric difference.
Every intermediate graph is a packing by subcubicity, every size
is even and each change has magnitude at most 2J. Translating
the reserved interval by those sizes leaves no gaps, even if
the walk in sizes is not monotone. Finally add the q-cycle if
reserved. This proves the claimed intervals and gives witnesses
by recording choices in a subset-sum table.

## 4. Sharp leading constant and verification

Take a tree with b leaves and b-2 internal vertices of degree
three. At each leaf attach a fresh K4 by subdividing one of its
edges with the leaf itself. This is simple cubic of order 6b-2.
Tree edges are bridges, so no packing visits the b-2 internal
vertices. Each five-vertex cap has a spanning cycle, giving
maximum exactly 5b.

[cubicband.py](cubicband.py) checks both deficit lemmas on all
subcubic graphs in the NetworkX graph atlas, verifies small
sharpness examples, constructs two-return gadgets and exercises
the interpolation on disjoint copies. This is a finite checker,
not an implementation of the entire asymptotic construction or
a formalization. The error terms leave both ends unresolved.

