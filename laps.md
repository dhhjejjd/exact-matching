# Local optimum samples can miss an interior exact count

The [sample gap](samplegap.md) concerns a particular cut and pairwise
cycle closure. Here we start instead with **all** cheapest answers to
bounded local queries and allow repeated recombination of many
matchings. The obstruction is a missing direction in the affine span,
even when every edge is present and the graph is bipartite.

## Statement

Fix integers k,g >= 1 and m >= 2k+3. There is a connected simple
bipartite red-blue graph of order O(gmk) with budget B=2k+2.
An affordable perfect matching has at most B red edges.

Start with all minimum-red perfect matchings under every consistent
specification of inclusion or exclusion on at most k edges, keeping
all ties. A step takes at most h current matchings and adds any
affordable perfect matching contained in their edge union. Repetition
is unrestricted. Put

    H = ceil(m/(k+1)).

* Every graph edge occurs in the initial sample. The sample already
  attains every even count from 0 through 2k.
* The interior target 2k+1 exists. For h < H no step can reach it.
  Even the rational affine span of the closure has codimension g
  in the affine hull of affordable matchings.
* For h = H the target and the whole affine span can be recovered.

Thus even allowing both parameters to grow need not suffice. For
example m=(k+1)^2+1 makes H=k+2 and gives order O(g k^3).
The threshold concerns this precise union operation, including
its budget restriction on intermediate matchings. Arbitrary
matching algorithms can solve these instances easily.

## Construction and the flow equation

Take g oriented rings of m sites sharing just one common site.
Each site has t=4k+2 rows and t columns indexed by the same labels.
Put all blue edges between rows and columns of the same site.
Across each oriented boundary u to v add all same-index edges from
rows of u to columns of v (forward) and from rows of v to columns
of u (reverse).

Use integer costs first. On 2k+1 boundaries per ring set both costs
to one. On the others use zero forward and two reverse. Replace
each cost-two edge by a private three-edge path colored red, blue,
red. Its outer edges occur together or its middle edge occurs
alone. This is an affine bijection on matching indicators and
preserves costs as red counts. Specifying any path edge fixes
one original status, with the middle status complemented.

In a perfect matching the net flow across a boundary is the number
of forward edges minus the number of reverse edges. Internal edges
use equal numbers of rows and columns. Conservation at nonshared
sites forces one common integer flow z_j around each ring j.
Write p for the sum over boundaries of the smaller directional
count. Total cost is exactly

    2p + (2k+1) sum_j max(z_j,0)
       + (2m-2k-1) sum_j max(-z_j,0).

Under budget there are just two possibilities. Neutral matchings
have all flows zero and p <= k+1. Otherwise exactly one flow is
one, the rest zero, and p=0. Such a lap has the target cost.
A lap exists by sending label zero forward once everywhere on
that ring and matching the remaining equal indices internally.
Any p up to k+1 is realizable by p distinct boundaries with
label zero forward and label one reverse at each, completing the
remaining rows and columns internally.

## What local queries return

Translate the specified statuses to original edges. Start with the
forced edges, which are disjoint by feasibility. For each forced
crossing add an opposite crossing at the same boundary using a
fresh index. Avoid all indices of endpoints mentioned in the
specification and all earlier fresh indices. At most 2k+k indices
are excluded. Each site is now balanced, with at least t-2k rows
and columns left. Among the edge-disjoint cyclic perfect matchings
on these remaining complete bipartite graphs, at most k can be
spoiled by forbidden internal edges. This completes a neutral
matching of cost at most 2k, so every optimum is neutral.

All internal perfect matchings are initial samples. Every single
opposing pair with any internal completion is an optimum when
one crossing is forced, since a crossing requires cost at least
two. This covers every original edge, and all middle path edges
occur in the all-internal case. More generally forcing one forward
crossing on each of p distinct boundaries for p <= k gives minimum
2p: neutral solutions need at least p opposite pairs and a lap
costs more. This proves the initial count assertion.

## Sharp recombination threshold

Each neutral matching touches at most k+1 boundaries. Fewer than
H neutral matchings cannot cover all m boundaries of even one
ring. On a subdivided crossing an outer edge can only come from
a matching using the original edge. Hence the union contains no
lap. This invariant holds at every step.

For sharpness partition any one ring into H consecutive batches
of at most k+1 boundaries. On each batch use label zero forward
and label one reverse. At a site touching two selected boundaries
both labels are fully used. At a site touching one boundary,
connect the remaining row and column of those two labels. Elsewhere
match equal indices, including all labels above one. This is an
affordable matching.

Each batch is built by binary unions starting from its one-boundary
solutions. When the next adjacent boundary is added, the common
endpoint no longer needs either of the two labels internally.
The new endpoint uses the one-boundary solution and all other
sites can keep their old choices. Every unused subdivided edge
has its middle edge available. Finally the union of all H batches
contains the lap: each site touches at most two batches and H>=3,
so all needed equal-index internal edges occur somewhere. Each
unused subdivided edge is also absent as an original crossing
in some batch. This proves the threshold on the expanded graph.

## Exact affine gap

Work before subdivision. The difference space of the initial
sample lies in the degree kernel with all flows zero. To see
equality, consider any linear functional constant on the sample.
Within each site all internal permutations occur. Two-by-two swaps
imply its internal entries are a row potential plus a column
potential. Subtract those potentials on **all** edges, which
subtracts a constant on perfect matchings.

The remaining internal entries vanish. A single opposing pair
can use arbitrary forward and reverse indices. Thus all forward
coefficients on a boundary agree and all reverse coefficients are
their negatives. On the degree kernel this functional is therefore
a linear combination of the g flows. This proves equality by
annihilators. The g individual laps supply the g independent
missing directions. Subdivision preserves affine codimensions.
In particular passing to all linear combinations of sample
differences cannot by itself supply a missing lap.

## Checks and limits

Run `python laps.py` with NetworkX. Four parameter choices check
the flow spectrum, actual batch unions on subdivided graphs, and
the ranks of explicit sample differences modulo 1000003 against
the bipartite degree bound. The two smaller cases also exercise
seeded forced and forbidden statuses by minimum-weight matching.
These checks are finite and there is no formal verification.

This does not imply hardness for the full affine-span problem.
For example the bipartite one-forbidden-sum oracle discussed in
[masksign.md](masksign.md) can seek an entire nonzero flow directly.
Nor does the result show that the layout algorithm fails: its
mask queries are allowed to specify many vertices simultaneously.
