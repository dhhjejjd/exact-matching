# Counting exact matchings with affordable free-vertex profiles

Let a simple graph have red indicators w, budget B and a rooted
binary tree whose leaves are its n vertices. We count perfect
matchings at **every** red count through B and return one witness
per positive count. The tree specifies an order for processing
edges. Order within a join can be chosen separately.

The parameter below counts only profiles that occur in a perfect
matching of cost at most B. No list of such matchings or profiles
is supplied. Even the number of distinct affordable crossing edge
sets from [the routing algorithm](routing.md) can be factorial
while the parameter here is polynomial.

## Types and stages

For the leaf set S of any subtree and v in S, let h_S(v) be the
minimum weight of an edge from v to the outside, or zero for an
empty row. Classify vertices in S by their outside neighbor set
and the row of weights on it **minus** h_S(v). In particular a
uniformly red and a uniformly blue row on the same support have
the same type.

At a join with children A and C first take the disjoint union of
the two processed subgraphs. Then insert the edges between them,
one nonempty pair of child types at a time. Such a block I by J
is complete bipartite, and for all its edges

    w(uv) = h_A(u) + h_C(v) + d(I,J).

Indeed after subtracting both offsets the result is invariant
under changing either endpoint within its type. Keep the two
child partitions separate throughout this join. At the end
reclassify by the parent cut. Include the initial disjoint union,
all block prefixes, the reclassification and the leaves as stages.

At a stage restrict an affordable perfect matching to the edges
processed in that subtree so far. Its profile lists the numbers
of vertices still free in each current type. Let P be the maximum
number of different such profiles at any stage, with P = 0 if
nothing is affordable.

**Theorem.** Counting and witness recovery take deterministic time
polynomial in the input size and P. If W counts affordable crossing
edge sets summed over the tree edges as in [routing.md](routing.md),
then P <= (1+W)^2. Independently, if each cut has at most k types
on the subtree side, P <= (n+1)^(2k).

The W bound follows since the two crossing edge sets at the child
cuts determine exactly which vertices are free after any block
prefix. An endpoint is initially free precisely when its matching
edge exits its child, and the prefix determines which of these
edges were just taken. At a finished subtree one cut suffices.
The type bound counts possible entries directly. This is related
to matching counts on bounded clique-width graphs, discussed by
[Curticapean and Marx](https://www.cs.bme.hu/~dmarx/papers/curticapean-marx-soda2016-permanent.pdf).
Here the budget and the chosen block order enter the bound.

**Row order.** There is also a smaller collection of stages that
suffices to bound P. Finish all blocks from one left type before
starting the next. Let K be the maximum affordable profile count
at the start and end of each such row and at all non-block stages.
Then P <= K^2. For a given matching take its start and end profiles
for the current row. Each right coordinate is either its final
value if already processed or its starting value otherwise. The
total decrease on the right determines the decrease of the single
active left coordinate. This determines every intermediate profile
from a pair. The implementation uses this order.

## Why a single representative works

The table key is the profile and the adjusted cost

    a = cost of chosen edges + sum of current offsets on free vertices.

Only vertices inside the current subtree contribute offsets.
At a block prefix, current offsets are those of the two children.
Keep the multiplicity and one actual partial matching per key.

Two partial matchings with the same key have a bijection between
their free sets preserving types. Leave all outside vertices fixed.
The bijection transports any completion using unprocessed edges
to one for the other representative. Remaining edges between
children are whole blocks and outside edges respect the child
types. There are no unused opportunities inside a finished child.
The change in completion cost is exactly the change in the sum
of free offsets, since each free vertex is covered once. The
adjusted cost equality therefore preserves the total. This works
for an arbitrary fixed outside completion and is reversible.

To test a key, delete the covered vertices of its representative
from the **whole graph** and discard all already processed edges.
Add the minimum cost of a perfect matching there to the actual
chosen cost. Discard the key if no such matching exists or the
sum exceeds B. This test uses ordinary minimum-weight matching.
In particular, an unchosen edge in a processed block cannot be
used later. The test is identical in outcome for all members of
a key.

## Transitions and exact counts

* A leaf starts with the empty matching of multiplicity one.
* At disjoint union multiply counts, add adjusted costs and
  concatenate profiles.
* In a block with free counts x and y try every q from zero to
  min(x,y). Subtract q from both counts, add q times d(I,J)
  to the adjusted cost, and multiply the multiplicity by

      binom(x,q) binom(y,q) q!

  Choose any q pairs on the representative for a witness.
* At a parent cut, child types can only merge within each child
  because the outside row is restricted. If a type still has
  neighbors outside the parent, the new offset minus the old one
  is constant on the type, by the normalized row formula. If it
  has none, no free vertex of this type survives the last block
  test. Thus the new key is determined. It may also be computed
  directly on the representative.

After each stage sum multiplicities of identical keys and apply
the completion test. Every partial matching has a unique
restriction to earlier edge sets. In particular the block factor
counts distinct selections and no selection has two histories.
Every partial matching that can be completed under budget has
completable restrictions, so filtering never loses a contribution.
At the root there are no free vertices, and the adjusted cost
is the actual red count. Counts are nonnegative integers throughout,
with no determinant signs or cancellation.

Offsets are zero or one. A retained table has O((n+1)P) keys.
Products of two such tables and at most n+1 choices per block
transition are polynomial in n and 1+P, including unsuccessful
tests. Each edge is introduced once. Even counts of all partial
matchings have polynomial bit length. This proves the theorem.

## A separation with every edge affordable

Take the complete bipartite graph on sides U,V versus X,Y, each
of the four parts of size r >= 3. Split the two sides at the root.
Set h = floor(r/2). All edges from the first h rows of U are red
and the remaining U rows are blue. Row V_i is red except for its
blue edge to Y_i. Take B = h+2.

Every edge is affordable. For an edge from U to Y_i move V_i to
X, and for V_i to Y_j with i different from j swap the two Y
assignments. The other cases are immediate. Even at cost h the
root split has r! different crossing sets. Both sides have at
least r distinct types. Yet P is polynomial for **every** order
of the root blocks.

Indeed at most two exceptional V rows depart from their prescribed
Y columns. Pick these rows and their actual images in O(r^4) ways.
This fixes all V edges. The remaining columns receive U in arbitrary
order. U is one normalized type and X is one type. At any prefix,
the status of every singleton Y column and the number of used X
columns are therefore fixed by the chosen exceptions and the
prefix, as is the free count of U. Below the root no edges are
processed. As an independent check the count at h+t for 0 <= t <= 2
is given by inclusion-exclusion:

    binom(r,t) sum_{j=0}^t (-1)^j binom(t,j) (r+t-j)!

## Why intermediate profiles matter

On a complete r by r bipartite graph with red diagonal, blue
elsewhere and B = r, use the same root split. All original subtree
cuts have just one free-count profile. Each row and column is a
singleton type at the root for r >= 2. Process the diagonal first.
Every subset of the diagonal extends using only off-diagonal
edges except when exactly one row remains. The prefix therefore
has 2^r - r profiles.

More generally, counting from only the original cut bound would
subsume the zero-one permanent. Put a bipartite matrix's edges in
blue, fill missing entries in red, use budget r and count at zero.
All proper subtrees still lie within independent sides. See
[Valiant's permanent theorem](https://doi.org/10.1016/0304-3975(79)90044-6).
This counting observation does not establish hardness of decision.

Run [gauge.py](gauge.py) with Python 3.10+ and NetworkX 3.x.
The code checks counts against direct enumeration on 90 small
instances and against the formula at r = 3, 4, 6. It verifies
the returned witnesses and uses no signed polynomial evaluation.
This is a hand proof with finite regression tests. The parameter
can be exponential and general deterministic polynomial-time
Exact Matching remains outside the result.

