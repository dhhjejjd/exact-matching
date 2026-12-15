# Exact Matching near a bipartite graph with nested red neighborhoods

A chain graph is bipartite with nested neighborhoods on one side,
or equivalently bipartite with no induced pair of disjoint edges.
Isolated vertices are allowed.

Consider an undirected loopless red-blue graph, allowing both color
choices on a pair. Let v be the fewest vertices whose deletion makes
the graph bipartite and the **red** graph a chain graph. The blue
cross edges can be arbitrary.

**Vertex theorem.** Exact Matching with witness recovery takes
deterministic time `2^O(v) poly(n)`. No deletion set or bipartition
is needed. At v=0 every integer between the two extremal red counts
is attained.

There is a version for dense exceptional pieces. Supply red
bicliques and blue complete multipartite graphs whose unions give
the respective colors. Call each such subgraph a label. The parts
within a label are disjoint and nonempty. There may be arbitrary
overlaps between labels. Single edges always suffice.

**Label theorem.** Let t be the minimum number of labels to discard
so that the unions of the remaining labels give a bipartite graph
with red a chain graph. Decision and recovery take deterministic
time `f(t) poly(input)`. If all label matching numbers are at most s,
there is also a bound `(s+1)^O(t) poly(input)` for s >= 1.
The algorithm discovers a sufficient decomposition without being
given t. It need not find a minimum label deletion set.

Either color may play the role of red after complementing the
target. The result for chain graphs of
[El Maalouly, Haslebacher and Wulf](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2024.33)
concerns the underlying graph. Here even the bipartite core may
have induced matchings of arbitrary size in its underlying graph,
for example on extra vertices incident only to blue edges.
For an OCT parameter used together with independence conditions
see [Exact Matching and odd cycle transversals](https://www.jstage.jst.go.jp/article/transinf/E108.D/3/E108.D_2024FCP0009/_article/-char/en).

## 1. Why one cross edge is enough

In the bipartite case let P,Q be perfect matchings on opposite
sides of the target. Change their alternating components one at
a time and take the first crossing. Unless the exact count has
been found, we now have a lower P and upper Q differing on one
cycle with gap at least two.

Orient this cycle so the Q edges go from left to right. Write
them as a_i b_i, and the P edges as b_i a_(i+1), with red bits
q_i and p_i. Starting at zero, take the first steps i,j at which
the sum of q_i-p_i reaches one and two. Both Q edges are red and

    sum_{i <= l < j} (q_l - p_l) = 1.

Since there is no induced red pair of independent edges, a_i b_j
or a_j b_i is red. In the first case replace Q edges i through j
by this chord and P edges i through j-1. This drops Q by one.
In the second case replace P edges i through j-1 by this chord
and Q edges i+1 through j-1. This raises P by one.
Repeat with the smaller bracket. Each move leaves at most one
difference cycle, so this takes polynomial time.

This is the oriented version of [the four-endpoint argument](chordclosure.md).
In a general graph the two red edges might be traversed with
opposite orientations relative to the shores of the red graph.
For example take two disjoint shores of size two, red all four
cross edges and blue the two internal edges. The red graph is a
chain graph and the counts are zero and two only.

## 2. Carry a whole block by one integer

Fix a cut of the vertices. Suppose the available edges are covered
by the following choices.

* Direct edges go across the cut and the direct red graph is a chain
  graph. All direct blue edges are free to use.
* Each additional monochromatic block is either a biclique with
  each shore entirely on one side of the cut, or a complete
  multipartite graph entirely on one side.

A biclique's two shores need not be on different sides. The cover
can overlap. Assign each matching edge to just one choice.
For each additional block prescribe the number y of edges assigned
to it. Remove the block option, keeping any other options on the
same pairs. Add only zero-cost edges as follows.

For a biclique add y slots for each shore adjacent to that shore.
Place each slot opposite its neighbors. Partners of the two slot
groups can be paired arbitrarily across the biclique.

For a one-sided complete multipartite graph with p >= 2 parts,
add y slots per part adjacent to that part, and (p-2)y filler
vertices adjacent to all its slots. Put the fillers on the side of
the originals. Exactly 2y original vertices are chosen and at most
y come from any one part. Conversely any such choice fills the
slots with the help of the fillers. List the 2y chosen vertices
consecutively by part. Pairing positions i and i+y for 1 <= i <= y
uses distinct parts in every pair. Thus even an unbounded number
of parts needs only **one** count variable. Distinctness across
blocks follows from the matching on the original vertices.

For fixed counts add the sum of red block counts to the direct red
cost. The graph with slots is still bipartite with direct reds a
chain. Hence minimum and maximum suffice by Section 1. Reconstruct
the original matching by the rules above.

### Searching the counts

With b additional blocks and matching numbers at most s this
already gives `(s+1)^b poly(input)` by enumeration.
For an FPT bound in b alone, replace each slot group and filler
group by a demand node of degree equal to its size. Original
vertices have degree one. Put real nonnegative amounts on the
edges, with the degree equations, integer variables y in the
indicated ranges and the single cost equality

    direct red amount + sum of red block counts = target.

For fixed integral counts this is a bipartite transportation
system before the cost row, integral by the signed incidence
matrix after negating the equations on one side. Integral
amounts lift by distributing the incidences at each node among
its copies. The cost equality merely puts the target between the
two integral extrema. The interpolation proof is what converts
that bracket into an exact integral answer.

This is an explicit polynomial-size mixed integer linear program
with b integer variables. Apply the mixed version of
[Lenstra's theorem](https://people.csail.mit.edu/rrw/presentations/Lenstra81.pdf)
or the projected integer search in
[budgetprofile.md, Section 1](budgetprofile.md) with an ordinary
explicit LP. No parity branching or odd-cut oracle is needed.
Recompute both matchings on the expanded graph for the returned
counts and interpolate there.

## 3. Finding a cut

We use restricted odd cycle transversal (OCT). Delete at most k
permitted vertices of an auxiliary graph so that it is bipartite.
Here is the iterative compression argument for completeness.
See also the [description and formalization of the OCT algorithm](https://www.cslib.io/cslib-frontier/CslibFrontier/Algorithms/Lean/IterativeCompression/OddCycleTransversal.html).

Start with the undeletable graph, which must be bipartite.
Add permitted vertices one at a time. The old deletion set plus
the new vertex is a deletion set W of size at most k+1.
Guess for each member of W whether to delete it or give it color
zero or one. Check its internal constraints. On the graph outside
W fix any proper coloring. After further deletions each surviving
component keeps or flips this coloring. Edges to colored members of
W prescribe flips at their neighbors. Separate the vertices required
to keep from those required to flip by a minimum vertex cut, allowing
deletion of the terminals themselves when permitted. Split vertices
with capacity one if deletable and k+1 otherwise. Use capacity k+1
for all adjacency and terminal arcs. This tests each guess exactly
in polynomial time and gives a `3^(k+1) poly(input)` algorithm.

A graph failing the red chain condition contains an induced pair
of disjoint edges, a triangle or a chordless five-cycle. Indeed
a shortest odd cycle is chordless and at length at least seven
already contains two induced disjoint edges. Once bipartite,
incomparable neighborhoods give such a pair directly.

### Vertex deletions

Try budgets in increasing order. While a red obstruction exists,
branch on deleting one of its at most five vertices. Once red is
a chain graph, run OCT on the entire remaining graph within the
remaining budget. Further vertex deletions preserve the red
condition. This finds a set X of size v.

Extend the resulting bipartition arbitrarily to X. Keep all edges
off X directly. Cover edges incident to X by a star per vertex
of X and color, splitting its leaves by side. This yields at most
4v additional bicliques with matching number one. Section 2 now
gives the vertex theorem.

### Label deletions

First discard each blue label with at least three parts, since it
contains a triangle by itself. While a red obstruction exists,
choose for each of its edges one remaining red label covering it.
Branch on discarding one of these at most five labels. If all
chosen labels survived, the obstruction would persist since labels
can only be removed.

Let R be the red chain graph reached by this branching. The next
step cannot simply discard arbitrary labels to make the graph
bipartite and assume the surviving red graph is still a chain:
removing edges can create an induced pair. We use an anchor.

Fix a bipartition of R with colors r(x). Introduce an undeletable
anchor and a deletable node for each remaining label, now a
biclique. Keep the original vertices undeletable. For each label
require its node to agree with the colors on the first shore
and disagree with those on the second. For a red label also
require its node to differ from the anchor by r(x) modulo two,
where x is any vertex of its first shore. Implement disagreement
by an edge and agreement by a two-edge path with a private
undeletable middle vertex. A deleted label leaves no constraint
between its neighbors. Run restricted OCT on this graph.

For completeness follow a successful deletion choice through the
branching. Its surviving red graph, if nonempty, has just one
component with edges, as two such components contradict the chain
condition. Its proper coloring agrees with that of R on the active
vertices up to one common flip. That flip supplies the anchor color.
Every surviving blue biclique also has constant and opposite colors
on its two shores. Thus this choice gives a feasible OCT solution.

Conversely take **any** returned coloring after OCT. Let U contain
the endpoints of surviving red labels. Use the entire induced
graph R[U] as the direct red graph. It is a chain graph and all
its edges go across the cut by the anchor constraints. The
restoration uses R from after the obstruction branching. Directly
allow every original blue edge crossing the cut.

Every discarded red biclique, from either stage, can be offered
in full by splitting each of its shores by side, making at most
four bicliques. A discarded blue label needs only its two one-sided
restrictions, still complete multipartite after ignoring empty
parts. All remaining edges are covered: surviving blue bicliques
cross the cut and surviving reds lie in R[U]. Duplicating a
restored edge in a block is harmless.

Try increasing budgets until a decomposition is obtained. This
succeeds by budget t, perhaps earlier because restoration is
allowed. The two searches together use `2^O(t) poly(input)`
work and give at most 4t additional blocks. Section 2 proves
the claimed bounds.

## 4. Allowing complete multipartite red labels

The FPT statement extends to red complete multipartite labels
under one additional parameter h >= 1. Assume each such label
has at most h parts larger than h. This permits red cliques,
bicliques and arbitrarily many small parts. The bound becomes
f(t,h) poly(input).

As for blue, labels with at least three parts must be discarded
in the cut search. The two same-side restrictions of a discarded
red label work as in Section 2. Its cross option consists of all
cross pairs from different parts. For q assigned cross edges,
select q endpoints on each side. If x_i,y_i are the numbers in
part i on the two sides, the exact condition for a pairing is

    x_i + y_i <= q for every i.

Indeed a nonempty left subset in one part sees all right names
outside that part, and a subset meeting two parts sees all right
names. This proves sufficiency by Hall's theorem.

For each such label branch on q >= h or q < h. In the first
case prescribe q and the two counts of every large part using
integer variables. Put demand nodes opposite those part pieces,
with precisely those demands. On each side use a single further
node for the small parts together, demanding the remaining
count there. Impose the displayed inequalities for large parts.
For all other parts the inequalities are automatic. Charge q
for this option. The resulting graph is bipartite and any
interpolated solution still satisfies the Hall test.

In the second case at most 2th distinct (label, part) identifiers
are used over all small cross options of a solution. Number the
identifiers in binary. Try every subset of at most 2th bit
positions, using the selected bits as colors. Some subset
separates the used identifiers: while two still coincide, adding
a bit on which they differ increases the number of classes.
Within each small option keep just the cross pairs of distinct
colors, grouped as complete bicliques by ordered color pair.
Constrain their count sum to be below h. This introduces no false
edge and some trial keeps all edges of a solution. For input length
N the number of trials is at most (1+log N)^O(th), bounded by
f(t,h) N. The number of integer variables per trial depends only
on t,h. Section 2 applies after these changes.

## 5. A separation at the half target

Take m divisible by four and at least 20. On each shore take m
old and m/2 new vertices. All cross pairs are present. For old
vertices x_i,y_j with indices 1 through m the edge is red if
i <= j and blue otherwise. All other cross edges are blue.
On each shore add a blue clique just on the new vertices, with
no further edges. Let k=3m/4, half the matching size.

Use a multipartite label with singleton parts for each new clique
and any single-edge cover across the shores. The label parameter
is exactly two, since both cliques contain triangles. The vertex
parameter grows linearly, and there are two linearly large old
sets on one shore with no edges between them. Every edge belongs
to a perfect matching: a clique edge can be balanced by one from
the other clique, and all remaining pairs can cross.

For comparison the parameter in [chordclosure.md](chordclosure.md)
is linear or larger **for every biclique cover, in both choices
of color**. Here are details. Keep new vertices paired across
throughout the following old-vertex permutations.

* For red consider e_i = x_i y_(i+1), 2 <= i <= m-2. Neighboring
  e_i,e_(i+1) coexist above k: use them in a three-cycle on
  consecutive indices and keep the other diagonals. All four
  old cross pairs on their endpoints are red and neither same-side
  pair is present. There is no mixed repair or second direction.
  Thus the edges losing all their labels must form a vertex
  cover of this path of conflicts.
* Each label containing e_i supplies its own unit difference on
  the strict high side. Use rows i,i+2 and columns i-1,i+1.
  One pairing is all blue, the other has just e_i red. Match rows
  i-1,i+1 to columns i,i+2 and use diagonals elsewhere. Both
  totals exceed k. Assign common red edges identically.
* For blue as the counted color use f_i = x_(i+2) y_i on the same
  index range. Neighboring f_i,f_(i+1) again give four cross
  pairs of that color with no same-side edge. Complete the
  specified edges by the reverse two pairs x_i y_(i+2) and
  x_(i+1) y_(i+3). On each remaining consecutive index interval
  send each row to its predecessor cyclically, using only one
  red per interval. This gives fewer than k reds, hence a strict
  high blue count. To vary only f_i among blue edges, compare
  the two pairings on indices i,i+2 and fill the remaining at
  most three intervals by the same predecessor rule. There
  are at most five reds, still below k.

A complete block cannot contain two displayed edges of the same
family at index distance at least two: one of the required cross
edges then has the wrong color and same-side old edges are absent.
The path thus forces at least floor((m-3)/2) fully removed edges
per family and at least half as many distinct removed labels.
Their unit directions give the dimension claim.

## 6. Checks and limits

Run `python chaincut.py` with [chordclosure.py](chordclosure.py),
NetworkX and SymPy. The checker implements both cut searches,
slot expansion, interpolation and recovery. It enumerates counts
rather than implementing Lenstra's algorithm. It checks the cut
subroutine against direct deletion, and the target decisions and
witnesses against independent matching enumeration on all four-
vertex three-state graphs and seeded overlapping labels. It also
tests multipartite fillers and a smaller member of Section 5.
For Section 4 it tests the cross-pair Hall condition separately.
It does not implement the combined bit-position search.

Neither parameter is bounded in general. For example, with
single-edge labels disjoint triangles require many deletions
under both measures. The theorem is a hand proof with finite
tests, without formal verification of these extensions. It
concerns actual matching witnesses. It makes no inference about
a signed polynomial coefficient from its support.
