# A deletable arc for generic directed transfers

**Transfer theorem.** Take a finite loopless digraph D with an
independent variable on each arc. With s inputs and t observations,
one can deterministically delete arcs, preserving **all polynomial
identities over the rationals of the measured transfer**, until
the underlying undirected graph has treewidth bounded in s+t.
The algorithm supplies a tree decomposition and runs in
f(s+t) poly(input size) time.

**Matching consequence.** Let T consist of all endpoints of red
edges in a red-blue graph G with a perfect matching. Put

    r = |T| - def(G-T),      def(H) = |V(H)| - 2 nu(H),

where nu is maximum matching size. All attainable numbers of red
edges in a perfect matching, with witnesses, can be computed
deterministically in g(r) poly(input size) time. No width, depth
or other structural restriction is needed. This removes the
second parameter in [cuttensor](cuttensor.md).

These are parameterized bounds. For example r can be the entire
order of the graph. The functions in the proof are very large.
This does not resolve unrestricted deterministic polynomial time
for Exact Matching. We make no priority claim.

## 1. Transfer and the algorithm

Use A[v,u] for the variable of arc u to v, with missing entries
zero. In the system

    x = A x + E u,            z = C x,           H = C (I-A)^(-1) E

E injects the s input scalars at specified distinct vertices
and C reads t distinct vertices. The sets may overlap. All
inverses here exist generically, as seen at zero arc weights.
An identity means a polynomial F with F(H) identically zero.
Coefficients cannot depend on the arc weights.

We use two graph results.

* [Campos, Lopes, Maia and Sau, Corollary 2.24](https://arxiv.org/pdf/2007.07738v2#page=16)
  give an FPT algorithm for a requested order h producing either
  an arboreal decomposition of width bounded in h, or a cylindrical
  grid of order h as a butterfly minor.
* We use the bound of 4^k on important directed vertex separators
  of size at most k, as in [Chitnis et al., Lemma 20](https://www.cs.bme.hu/~dmarx/papers/chitnis-subset-icalp2012.pdf#page=9).
  For fixed distinct source and sink, either undeletable, any
  separator is dominated by an important one of no greater size:
  take a maximal reachable set under the size bound, then a
  minimal separator with that property.

Request a grid of order depending only on p=s+t+2, specified
below. In the grid case delete **one arc** by Sections 2–4 and
start again. There are at most the original number of arcs many
such steps. On receiving a decomposition, finish by Section 5.
The graph algorithms need no evaluations of rational functions.

Write X=(I-A)^(-1) E and Y=C (I-A)^(-1). For any vertex set U
the rank of X[U,:] equals the maximum number of vertex-disjoint
paths from inputs to U, with free pairing, endpoints included
and zero length permitted. Indeed, cutting at a vertex separator
factors the labels through its vertices by the equations on the
remaining graph. Disjoint paths give the lower bound by setting
their arcs to one and every other arc to zero. Use Menger's
theorem, or ordinary integral flow with split vertices. The
analogous statement for Y[:,U] uses reversed paths from outputs.

## 2. Many rectangular sectors

We use a cylindrical wall with h disjoint directed rows (cycles)
and 2h vertical tracks, alternately down and up through the rows.
The rows encounter the tracks in the same cyclic order. A crossing
can have the two incoming arcs merge, then a directed segment,
then the two outgoing arcs split. The segment may have length
zero. At the extremes omit the missing vertical incidence.
All connecting arcs may be subdivided.

For clarity, one can extract this form directly from the butterfly
model of the order h grid of Definition 2.6 in the first reference.
Start with the grid and undo contractions in reverse, retaining
only the needed arcs. When a contracted arc a to b had unique
outgoing incidence at a, all external outgoing arcs of the
contracted vertex lift at b. If both incoming arcs lift at a,
extend the outgoing side of the merge along ab. If the incoming
arcs separate, use b as merge and ab on the incoming branch from
a. If both lift at b, omit a. The one-incoming case just extends
the incoming path if necessary. In particular at a simultaneous
merge and split with both inputs at a use a as merge and b as
split. The unique-incoming-at-b case is dual. This preserves
the stated form, with distinct branch paths internally disjoint.
Other arcs of D are still present in all connectivity tests.

Use disjoint blocks of consecutive tracks. Each has a **core** J
of W tracks and padding of two more tracks at either end, where

    W = 10 binom(p,2) + 6.

Include all vertical segments of the core tracks, their crossings
and all row segments between consecutive core tracks. Include
the analogous connecting paths out to the padding in the padded
block. The left ports L are the h row vertices immediately
preceding J, one per row and outside J. Right ports R are defined
just after J. Both are in the padding. Leave space between blocks
if necessary. Each row meets J in one interval.

Here is the elementary property of the padding. If the whole
padded block avoids a deleted set S, any core vertex can get
to any specified row within the block. First continue to a row,
then move forward and take a track of the appropriate orientation
as far as necessary. Both orientations are available beyond
the last core track. The reversed graph has the same property
using the other padding.

### Finding a core with full exterior access

Let k be the minimum, over rows, of the linkage rank from the
inputs to that row in D. Fix a minimum separator Z of size k
for a minimizing row, allowing deletion of endpoints. Use h>p.
For any block avoiding Z, the inputs cannot reach its core in
D-Z, by the padding property. In particular the input rank at
the core is at most k. Call a block deficient if in **D-J**
the linkage rank from inputs to L is less than k.

There are at most

    b(k) = (2k-1) k 4^k     for k positive,     b(0)=0

deficient blocks. To prove it, for each such j take a separator
S_j of size less than k in D-J_j blocking access to L_j.
In D-S_j some input reaches a row disjoint from S_j: choose
any untouched row and use the definition of k. Following it
to L_j shows that some input reaches J_j in D-S_j, since
otherwise there would be access to L_j even outside J_j.

On the other hand, in D-S_j-J_j no input reaches the core
of another block whose padding and core avoid S_j. From such
a core one could reach an untouched row in that block and
follow the row to L_j without meeting J_j.

On deficient blocks draw an arrow from j to every other block
hit by S_j, counting padding too. Outdegree is at most k-1.
Every induced subgraph has average undirected degree at most
2(k-1), so greedy coloring in reverse minimum-degree elimination
order gives an independent subfamily B of size at least the
number of deficient blocks divided by 2k-1.

In one auxiliary graph make the cores in B absorbing:
replace each by a dummy vertex with its incoming arcs from
outside the family and only an arc to a common sink. Add a
common source feeding the inputs, redirecting inputs in these
cores to their dummies. For j in B, after removing S_j the
only reachable dummy is j, and it is reached. Indeed the first
hit of the family on a path to J_j must be there. No S_j meets
any replaced core in B. Thus S_j together with dummy j is
a separator of size at most k. Every dominating separator
must contain dummy j, since a predecessor stays reachable
and the dummy feeds the sink directly. The important separator
bound gives |B| at most k 4^k, proving the claim.

Do the same from the outputs in reverse, getting l and Z'
and using the right ports. Use, for example,

    N = 2 b(p) + 3p + 1,        h = (W+6) N.

There is space for N blocks. Exclude those deficient in either
direction and those hit by Z, Z' or any terminal. At least one
remains. All choices can be made by flows, without enumerating
important separators. For such a J the two ranks at J are
exactly k and l: exterior linkages to ports extend by distinct
row edges into J, and the separators give the upper bounds.

## 3. The differential inside the core

For an arc a to b, differentiation gives

    partial H / partial A[b,a] = Y[:,b] X[a,:].

Consequently the Jacobian columns for **all arcs internal to J**
span a space of dimension at most kl. This is over the full
function field, even with arbitrary exterior feedback.

Choose e to be one arc of a vertical connection **between rows**
on the last core track. We show that even at e=0, the columns
of the other internal arcs have rank kl. When either rank is
zero there is nothing to show. Otherwise select k left ports and
l right ports witnessing the exterior ranks. Specialize to zero
all arcs touching J except the internal wall and the chosen
row entries and exits. Set the chosen entry and exit weights to
one. Keep the exterior generic.

Let a be the k incoming values and b the l outgoing values.
Opening the rectangle gives

    a = P u + Q b,       z = R u + S b,       b = M a.

Here P has full row rank and S has full column rank by the two
exterior linkages. For S the incoming b values are injections
at the chosen right ports. These ranks hold simultaneously:
the two nonzero minors need not be witnessed by disjoint
families relative to each other. Only their individual
nonvanishing as rational functions is needed.

### A rectangular transfer with full differential

Take the d distinct rows used at either end, d at most k+l.
Propagate these rows horizontally with unit weights. Set
horizontal connections between tracks on unused rows to zero.
Set merge-to-split paths to unit weights. At one track we may
realize the elementary shear

    I + c E[i+1,i]

on consecutive selected rows in their vertical order, or its
transpose at a track of opposite orientation. Use only the
vertical chain between them, setting one arc to c and the
others to one. All unused vertical connections have weight
zero. Intermediate unselected rows do not carry signals to
the next track. Subdivided connections work by taking products.
Reserve the first and last tracks for straight propagation
and use a separate initial horizontal weight on each selected
row as a free diagonal parameter.

Reverse the d labels by adjacent swaps, passing each unordered
pair once. At each swap first insert two free shears on the pair,
one in each direction, with base values zero. Then perform a
signed swap by three shears, down by 1, up by -1, down by 1.
At most ten alternating tracks suffice per swap by skipping
unneeded directions. At the base point the initial diagonal
is identity and the final matrix is a signed permutation.
Multiplying the differential on the left by its inverse turns
each free shear derivative into a signed matrix unit on the
original pair of labels, by conjugation by the signed prefix.
The initial weights give the diagonal units. This spans every
d by d matrix. Projecting to the specified output rows and
input columns proves full rank kl for dM. The chosen arc e
is unused throughout.

On closing the exterior we have

    dH = S (I-MQ)^(-1) dM (I-QM)^(-1) P.

This map on rectangular differentials is injective. Feedback
pivots exist generically since the rectangle can transmit zero,
so the nonzero differential minor and the pivot conditions hold
on a common open set. This proves the rank lower bound at e=0
also in the original network with its other arcs generic.

## 4. Deleting the arc

Write w for the weight of e and regard all other variables as
generators of a rational function field K. Work at w=0 over K.
By Section 3, kl other internal derivatives have an invertible
minor there. Since the full internal rank is at most kl, the
w derivative is a linear combination of these other derivatives
with coefficients **regular at zero**, by solving on that minor.
For kl=0 the w derivative vanishes.

If a polynomial identity holds after deleting e, let F(H) be
its value before deletion. It is regular at zero. If nonzero,
its order m there is positive. Its w derivative has order m-1
in characteristic zero. But the chain rule writes this derivative
as the same regular combination of derivatives with respect to
the other arc variables, all of order at least m. This is
impossible. Conversely any identity survives specialization.
This proves the deletion rule without assuming independence
of any individual collection of matching monomials.

## 5. From directed width to ordinary treewidth

Suppose the arboreal decomposition has width w. Its tree nodes
carry bags partitioning the vertices. Each tree edge has a guard
set such that in its absence no directed walk leaves the child
subtree's vertex set and returns. A node bag together with all
incident guards has size at most w+1. Call a set U normal off B
if disjoint from B and no walk in D-B leaves U and returns.

We first build a binary tree with vertices as leaves, each
proper descendant set either small or normal off a small guard.
Here are details to avoid assuming arbitrary siblings can be
combined.

For any B weight tree nodes by the number of B vertices in their
bags. At a weighted centroid take its bag and incident guards.
After deleting these, each strong component meets at most half
of B. Indeed it cannot straddle any incident tree edge by the
guard property, so lies in one centroid branch.

Start with the strong components of D, in topological order.
Recurse on U a strong component of D-B with |B| at most 2(w+2),
initially B empty. Take the above centroid deletion set for B
and add one vertex of U for progress, forming X of size at most
w+2. Split off U intersect X as one small group. Order the
strong components of D[U-X] topologically as children. Every
consecutive interval of children is normal off B union X:
a walk cannot leave U and return in D-B, and inside U-X use
the topological order. For each child V let C be the strong
component containing it in D-X. Recurse with

    B' = X union (B intersect C).

Indeed V is a component of D-(B union X). Restoring B outside
C cannot enlarge it, since any mutual reachability must stay
inside C. Also |B'| is at most w+2+|B|/2. Thus we can binarize
each ordered child list by intervals, split the small group
separately into leaves, and join the two trees. Omit empty
groups and suppress unary nodes. Use intervals also at the
initial component list. This proves the tree assertion with
guards of size at most 3(w+2).

For each normal descendant set U with guard B, partition D-B
as P,U,Q where P consists of exterior vertices reaching U.
There are no backward arcs in this order. Apply the
[cut thinning lemma, Sections 2–4](cuttensor.md) twice, with
left sides

    B union P,             B union P union U.

All backward heads lie in B. Each application retains only
a bounded number of forward arcs, in terms of s,t,w, preserving
all identities of H. Every arc crossing U crosses at least one
of these cuts. Thus the number of distinct heads across U in
both directions together is bounded. For a small descendant
set simply take that set as left side, bounding the backward
heads by its size. Process all the tree cuts. Subsequent
deletions cannot spoil a bound or create a forbidden walk.

Place each vertex at its leaf and extend each head along all
tree paths to its tails. This is a tree decomposition of the
underlying graph: each arc is covered at its tail leaf, each
vertex occurs on a connected subtree, and an internal node
needs only the heads crossing its at most three incident cuts.
This completes the transfer theorem.

## 6. Applying the theorem to Exact Matching

Here are the dependencies on the earlier matching arguments.
Reject absence of any perfect matching by ordinary matching.
Apply [bladecore, Sections 1–3](bladecore.md) to G-T. The
factor-critical D components are sites. The A part together
with T forms the supplies. There are m sites and m+r supplies.
Each site needs a distinct neighboring supply for its marker.
Choose a saturating assignment, which exists by feasibility.

In the generic marker matrix normalize each assigned entry to
one. For a marker assigned to v each other neighbor a gives
an independent arc a to v, with variable the negative normalized
entry. The r unassigned supplies are inputs of indegree zero.
The quotient labels of the supplies are exactly X. The normalized
variables are algebraically independent, by retaining the pivot
entries as extra independent scalars.

The [conditional rank algorithm, Sections 2–3](flowblade.md)
uses linear matroid intersection with a partition matroid to
select at most R=binom(r,2) sites forming a basis of the
projected bivectors. Use the [triangle-span theorem](trihom.md)
for the internal linear spaces. A nontrivial independence
query needs at most R columns. Each column involves two
fundamental relations on at most r+1 exits apiece. Cramer
coefficients and the wedges use just the corresponding labels,
with coordinate units allowed. After clearing denominators,
each rank minor is a polynomial of degree bounded in r on at
most 2R(r+1) observed supplies. Its expansion size is bounded
in r apart from polynomial input and bit costs.

Apply the transfer theorem separately to each such test, using
these observations. On the surviving graph reconstruct one
marker per assigned supply, still incident to that supply and
to all surviving predecessors. Include each marker everywhere
its assigned supply occurs in the tree decomposition, at most
doubling bag sizes. Return to independent generic entries on
this support. Each observed coordinate is, up to a fixed sign,
a maximal marker minor divided by the assigned minor, by
Cramer's rule. The latter minor remains nonzero by the assignment.
Homogenize each polynomial to a common product length with that
denominator. Test the signed sum of products on this bounded
width graph by [flowblade, Section 6](flowblade.md#6-a-different-rank-oracle-using-separate-graph-widths).
In particular all products use the **same** edge variables.
Converting a bipartite determinant to a principal Pfaffian
uses the block order with markers first and a fixed sign.

Only the identity oracle uses the thinned network. Selecting
the resulting sites on the original instance preserves every
possible jointly occupied supply set when the other sites
are replaced by one-exit markers. Give supplies height +1,
these markers -1 and all remaining vertices zero. The sum of
heights is at most r+R. Apply [foldspan, Section 3](foldspan.md)
and the lifting in [bladecore](bladecore.md) for all totals
and original witnesses. This gives the claimed running time.
Neither a support matching for a mixed determinant nor generic
rank alone would test cancellations at a prescribed red count.

## 7. Reproducible checks and scope

Run `python wallgate.py` with NetworkX, SymPy and the files in
this repository. It checks the local deletion certificate on
explicit walls, signed shear derivatives, and guarded thinning.
The companion tests in [cuttensor.py](cuttensor.py) and
[pfspace.py](pfspace.py) check the signed product calculations.
These finite checks do not implement the FPT directed grid
finder or formalize the proof. The algorithm needs neither a
random representation nor a practical grid-size bound.

