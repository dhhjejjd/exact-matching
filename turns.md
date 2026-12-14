# Twelve pins for a symmetric opposite-parity problem

Let H be a simple undirected graph on n labels. In a bipartite
assignment instance take a red identity at each label and blue
edges in both directions along each edge of H. Weight counts red
edges. Write B for the all-red maximum. Assume a specified minimum
A has the following property, called P <= 2 here. Flipping any one
A-alternating cycle increases weight by at most two.

**Theorem.** Suppose some perfect matching has parity opposite to n.
Let h be the weight of A. An optimum of the opposite parity can be
forced by at most **5h + 12** edges. In particular twelve suffice
if A is all blue. Forcing means that ordinary maximum weight among
completions containing the required edges equals the desired value.
For h=0 there are examples requiring two pins with an arbitrarily
large gap below the maximum.

The point is the size of the forcing certificate. In this model the
optimum value itself follows just by finding a shortest odd cycle.
For polynomial-time bounded correct parity matching on bipartite
graphs see [El Maalouly, Steiner and Wulf](https://arxiv.org/abs/2207.09797).
For the obstruction to constant pinning without P <= 2 see
[the cylinder](cylinder.md). Here the tree used for the pins is
derived from local exchanges, unlike an input partition as in
[the modular tree argument](pivots.md).

## 1. Contracting swaps

View a matching as a permutation. Each nontrivial cycle of A can be
changed to identities in a single flip. Hence A consists of disjoint
swaps F along edges of H and h fixed labels. Contract each swap to
a pair, retaining which of its two labels each incident edge uses.
Leave fixed labels as singletons. Remove the swap edges, keeping
parallel edges of the resulting graph.

On a simple cycle of this graph (a digon is allowed), call a pair
a turn if the two edges there use the same label. If t counts turns
and u counts singletons, then

    0 <= t - u <= 2.                                      (1)

Indeed orient the cycle, using a blue arc on each edge. Follow each
blue arc by the inverse A edge at its head. At a pair entered and
left at different labels this brings us directly to the exit.
At a turn it brings us to the unused mate. Use the red identity
there, then inverse A, to get back to the exit. At a singleton the
inverse A step removes a red identity. This visits distinct rows
until closure and is one alternating flip, with gain t-u. Both
directions of the blue edges are essential to this argument.

Take a shortest odd cycle C of H. A matching of parity opposite to n
has an odd nontrivial permutation cycle, so the permutation Y going
once around C and fixing everything else is optimal, of weight
y = n - |C|. A shortest odd cycle has no chord, since a chord splits
it into two shorter cycles of opposite parity. Therefore each pair
with both labels on C occurs consecutively. Contracting gives a
simple cycle T, possibly a digon. Its turns are exactly the pairs
with just one label on C. If u singletons lie on C, then t-u is
odd by counting labels on C. By (1) it is one, so t=u+1.

Set aside the set D of all h singletons and the u+1 turns of T.
Call the remaining nodes of T regular and denote their set by R.
We retain their cyclic order. If there are at most two regular
nodes one bag containing R and D will suffice.

## 2. Why the remaining connections cannot cross

Work outside D. Consider a path joining distinct regular nodes
whose internal nodes are outside T. A single edge is allowed.
If the edge is itself on T the following conclusion is immediate.
Otherwise close the path separately along each of the two arcs
of T. Both resulting cycles obey (1). At each regular endpoint
the two T edges use opposite labels, so exactly one closure turns
there. The rest of T contributes its original net gain one.
If the path has z internal turns, the sum of the gains is

    1 + 2 + 2z <= 4.

There are no internal singletons. Hence **z=0**.

Each connected component outside R and D thus attaches to at most
two distinct regular nodes. Otherwise join three different regular
neighbors by a tree with just those three as leaves, using only
the component internally. At the branch node two of its three
edges use the same label. The path through those two edges turns
internally, a contradiction.

Draw the regular nodes on a polygon. Join two whenever adjacent
or attached to the same exterior component. The resulting chords
do not cross. Indeed crossing connections give paths joining
the first to the third and the second to the fourth of four
cyclically ordered regular nodes. Their interiors are disjoint
by the preceding attachment bound. Combine the two paths with
alternate arcs between the four nodes on T, in the two possible
ways. Each combination is one simple cycle. Their gains sum to
**five** because the interior of the four arcs contributes one in total,
each of the four regular endpoints turns exactly once, and the
connecting paths have no internal turns. This contradicts (1).

## 3. Hitting every improvement

Triangulate the polygon respecting the chords, by adding diagonals
inside remaining faces. Use a node per triangle, linked across
shared diagonals. This is a tree since each splitting diagonal
joins two smaller triangulations by one link. Triangles containing
a given polygon vertex form a connected fan. Put D into every
triangle bag. Use the single bag described earlier for |R| <= 2.

Attach a leaf for each exterior component, containing the component,
D and its at most two regular neighbors. The attachment bag can
contain both neighbors since they form an edge of the triangulation.
Every contracted graph edge now has both ends in some bag and the
bags of each node form a connected subtree.

Consider all single alternating flips at Y of strictly positive gain.
Each gain is odd, by maximality of Y in its parity. Two such flips
cannot be vertex-disjoint in the assignment graph, since together
they would improve Y in its parity. Project both row and column
labels of each flip to the contracted graph. Its support is connected:
an identity or swap stays at a node, and any other edge follows a
contracted edge. Each support touches T, since away from C all Y
edges are already red.

The bags meeting each support form a connected subtree, and these
subtrees intersect pairwise. They have a common node. To see this, root the tree
and take the deepest of their top nodes. For every other subtree,
the path from its top to a shared node passes through that deepest
top. If the common node is an exterior leaf, its attachment bag
works too, since each support touches T and hence meets a
bag of the original triangulation (or the single original bag).
Thus we can take an original bag with D and at most three regular
nodes. If there are no positive flips, no pins are needed.

Require all Y edges incident on either side to labels of that bag.
Each singleton costs at most two pins. Each regular pair costs
three since one lap edge joins its two labels. Each turn costs
three since its unused mate is fixed. The total is at most

    2h + 3(u+1) + 9 <= 5h + 12.

Any heavier completion differs from Y on at least one positive
alternating cycle. That cycle meets the bag and therefore removes
a required Y edge. This proves the bound. One can test each original
bag by ordinary maximum matching after fixing its pins.

## 4. One pin can fail by an unbounded margin

Take two internally disjoint paths of length two and a third of
length 2r-1 between the same terminals, all internally disjoint,
r >= 3. The resulting H is 2-connected and has n=2r+2 labels.
Use swaps on opposite edges of the square formed by the short
paths, and pair the internal vertices of the long path consecutively.
This gives an all-blue A.

To check P <= 2 compare any permutation with A. A long directed
lap fixes just one remaining label. If the permutation uses the
square as a directed cycle, its vertices are closed under A and
all its edges are blue. Elsewhere, or throughout if no cycle
of length at least three occurs, the permutation consists of swaps
and fixed points. The union of the two swap matchings consists of
paths, cycles and shared edges. Each component has at most two
fixed points of the new permutation, so every difference cycle
gains at most two.

Here y=1. Every blue edge extends to a transposition with all other
labels fixed, of weight n-2. Every red edge extends to B. Thus one
pin cannot even get within a constant additive error. Requiring two
consecutive steps strictly inside the long path forces a long lap because
the permutation cycle using them is simple, has length at least
three and cannot use just the square. Two pins are sufficient.

## Scope and reproduction

Run [turns.py](turns.py) with NetworkX 3.x. The direct checks enumerate
permutations and measure gains on the actual difference cycles.
They cover every six-label H containing a fixed perfect pairing,
seeded larger instances including fixed labels in A, and explicit
long-path certificates. No Lean formalization or priority claim is
made. The proof uses the symmetric blue edges and red identities
and does not settle the P <= 2 question for arbitrary colors or the
general deterministic polynomial-time Exact Matching problem.

