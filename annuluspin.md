# A planar annulus requiring linearly many decisions in the flip bound

Write $D$ for the largest absolute red-count change on **any**
single alternating cycle flip of a perfect matching. A decision
requires or forbids an edge. We ask how many decisions make the
ordinary minimum red count on the restricted graph equal the
original minimum **odd** red count.

**Theorem.** For every $k\ge1$, put $n=72k+3$ and $w=k+1$.
There is a connected simple planar bipartite graph of maximum
degree three on $2n(3w+1)$ vertices with the following properties.

* Every edge lies in a perfect matching. The red edges themselves
  form a perfect matching.
* The unrestricted minimum is zero. The minimum odd count is $n$,
  attained uniquely by a matching $Y$.
* $D=4n-4$. Even the local maximum gain from the all-idle minimum
  is $D$.
* Every list of $t\le k$ decisions consistent with $Y$ admits a
  perfect matching of even count at most $72t<n$. Requiring $n$
  edges suffices to force the odd optimum.

Thus the required number of decisions is $\Theta(D)$ on this
family. In particular the odd-count indicator is a linear polynomial
in the edge indicators over $\mathbb F_2$, yet finding the first
weight where it is nonzero by forcing **one ordinary optimum** can
require linearly many decisions in $D$.

The [cylinder](cylinder.md) gives a sharp decision bound in a dense
layout. The [directed construction](directed.md) bounds gains at a
specified extremizer on the other side. Here the assignment graph
itself is planar and the parameter controls every flip. This is a
limitation of a forcing strategy. The graphs are amenable to planar
Pfaffian methods, and bipartite correct-parity matching already has
a [polynomial algorithm](https://arxiv.org/abs/2207.09797).

## 1. Assignment graph

Use labels $(i,h)$ with column $i$ modulo $n$ and depth
$0\le h\le w$. Give each label a row and column copy. An arc
$a\to b$ means an assignment edge from the row copy of $a$ to the
column copy of $b$. Provide a zero-cost idle edge at each label.
Use the following additional arcs.

* At depth zero take clockwise steps $i\to i+1$ of cost one.
* At every positive depth take counterclockwise steps $i\to i-1$
  of cost three.
* In columns $i\equiv0\pmod3$ join consecutive depths upwards,
  toward zero. In columns $i\equiv2\pmod3$ join them downwards.
  These steps cost zero.

Draw the depths on concentric circles, depth zero outermost, with
vertical steps along radii. At each label the incoming arcs are
consecutive around the point, as are the outgoing arcs. Indeed the
two horizontal arcs have opposite incidence types and the same holds
for the vertical pair when both are present. Split the point in a
small disk into the two copies joined by the idle edge, preserving
planarity. Keep the middle of each outer arc exposed to the exterior.
Each copy has degree at most three.

Mark cost-one edges red and cost-zero edges blue. Replace each
cost-three edge by a path of five edges with the three odd positions
red. Matchings lift uniquely, choosing those three positions for a
selected edge and the two even positions otherwise. This yields the
claimed vertex count, and the red edges cover each vertex exactly
once. Every horizontal arc is used by a full circuit in its row.
Each vertical arc occurs in a rectangle going clockwise along the top
from an up column to a down column, descending, going back at positive
depth and ascending. The all-idle choice supports all idle edges and
all even path positions. Each flip projects to a single flip because
a cycle meeting a path internally must traverse all of it.

## 2. Windings and the precise gain bound

A perfect assignment is a permutation. If it takes $f$ forward steps
and $b$ backward steps, its cost is $f+3b$, congruent to $f-b$ modulo
two. The displacement $f-b$ is a multiple of $n$. Odd cost therefore
requires cost at least $n$, with equality only if $b=0$ and $f=n$.
With the entire top circuit used there can be no further nonidle
cycles consisting solely of vertical steps. This gives $Y$, and
requiring its $n$ top edges ensures cost at least $n$.

Now traverse an alternating cycle clockwise around its bounded face
in the drawing of the cycle alone. Count an edge positively from row
copy to column copy and negatively in reverse. The resulting signed
cost sum is the flip gain up to sign. Give a top step displacement
$+1$, a lower step $-1$, and other edges zero, with the same traversal
signs. Their sum is $n$ times the clockwise winding $z$ around the
center, as one sees by shrinking the split disks back to points.
By simplicity and planarity $z\in\{0,1\}$.

Every top step used by this traversal goes clockwise along the outer
circle. Its outward side can reach infinity directly, hence it has
the bounded region on its inward side. Writing $s$ for the number
of top steps used, the signed cost is therefore

$$
4s-3nz.
$$

If $s=n$, both horizontal arcs at every top label are on the cycle.
At least one of its two copies has degree two, since at depth zero
there is at most one vertical incidence. The idle edge is forced onto
the cycle at every top label, so the cycle is just the top circuit
and $z=1$. When $z=1$ the absolute cost is at most $3n$. For $z=0$
it is at most $4(n-1)$. Both bounds occur at the all-idle assignment:
take one full lower circuit, or take the rectangle from column 0 to
column $n-1$ on top and back at depth one. This proves the formula
$D=\max(3n,4n-4)$, including the small layouts used in the checks.

## 3. Evading decisions

Each decision on an expanded path records just the state of its
original edge. Replace a forbidden assignment edge by requiring
the edge of $Y$ in the same row. This only strengthens a consistent
restriction. Thus each decision now requires a forward top step or
an idle edge at positive depth.

Partition the columns cyclically into tiles $(3j,3j+1,3j+2)$.
For a required top step mark both endpoint tiles. For a required
idle edge mark its tile and block its depth. There are at most
$2t$ marked tiles and $t$ blocked depths. Choose a common unblocked
positive depth. If there are no marks use the all-idle assignment.

There are $24k+1$ tiles, so two consecutive unmarked tiles exist.
Cut between two such tiles and merge runs of marked tiles separated
by just one clean tile. Extend each resulting run by one clean tile
at both ends. These intervals are disjoint, even when two clean tiles
originally separated two runs. A group with $a$ marked tiles uses at
most $a-1$ interior clean tiles and two end tiles, at most $3a$ tiles
in all. Thus at most $6t$ tiles are covered.

On each interval follow the top from its first to its last column.
Descend there, go back on the chosen depth, and ascend at the first
column. These vertical directions exist by the tile boundaries.
The endpoint tiles are clean, so the vertical segments avoid every
required idle label. The lower horizontal segments avoid them by
the depth choice. Every required top step is included. Fix all
other labels. Each rectangle costs four times its forward length,
so the total is even and at most $4\cdot3\cdot6t=72t$.

## Verification

Run [annuluspin.py](annuluspin.py) with Python 3.10 or later and
NetworkX 3.x. It enumerates perfect matchings of four small expanded
graphs directly and computes the maximum gain over all pairs differing
on a single cycle. It tests the evasion algorithm on every list of
up to $k$ required-row tags with repetitions for $k=1,2$, and on
seeded samples at $k=7,23$. The checks are finite, with no
proof-assistant formalization.
