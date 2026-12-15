# Deterministic two-layer rank with one balance relation

Use the compressed acyclic network of [strands.md](strands.md).
Each internal node has a positive gap and low and high copies.
Internal arcs join nodes of equal gap in like layers. An entry of
type (a,b) uses slot a in the low copy and b in the high copy,
where b-a is the gap of its destination. Each physical arc has
its own variable shared by its two copies. The matrix of interest
has path sums from slots to prescribed exit copies.

Use one column per distinct entry type in the balance matrix

    e_b - e_a + f_(b-a),

with separate coordinates for slots and gaps. Its nullity is over
the rationals.

**Theorem.** At nullity at most one there is a deterministic
polynomial algorithm for the rank and a basis of exits, also
with an arbitrary restriction of the slots. The number of types,
gaps and exits is not bounded. Nullity zero was already covered
by [densecut.md](densecut.md). At nullity one some linked
determinants vanish, including the four-slot example of
[timelift.md](timelift.md).

In the original DAG application this gives the missing prefix
independence oracle under the same promise. Expand singleton
prefix rows at their forced slots first, rejecting duplicates.
Restrict away those slots and use the theorem on the remaining
exits. Selecting identical exit copies twice is dependent.
Intersect with downstream linkability as in densecut.md.
This computes static rank in this class, without searching
through the linkages of a chosen minor.

## 1. Square matching formulation

We test independence of selected exits. Reject if there are more
exits than slots. Use one extra type node per distinct type, with
the same two layers as its destinations. The slots go to the type
copies, then to the original destinations. Give the two slot-to-type
arcs a common fresh variable. This multiplies the original entry
weights by an independent nonzero factor per type and preserves
all identities by invertible rescaling. Merge parallel physical
arcs first by summing their independent variables.

Use a row per slot and per nonexit node copy, a column per node
copy, and one cell per arc from its tail row to its head column.
Include a diagonal cell at every nonexit node copy. Complete to
a square matrix with as many dummy columns as slots minus exits,
adjacent to all slots with distinct fresh variables. Deleting
unused slot incidences implements a slot restriction.

Use independent physical weights for the diagonals, tied across
copies. This homogenization preserves singularity: divide each
nonexit row by its diagonal and absorb the resulting scalars
into its outgoing weights. With diagonal one and negated arc
weights, eliminating internal nodes gives the path matrix and
dummy columns. Negating arc variables is harmless. Equivalently
a perfect matching chooses disjoint paths and matches all unused
nodes diagonally, since there are no directed cycles. Dummy
assignments distinguish different sets of starting slots.
Consequently the square determinant is nonzero exactly for an
independent exit set. All dummy variables remain untied.

Call a determinant term a matching. If no matching exists, reject.
For any two matchings giving the same monomial the dummy choices
agree. The multiplicities of physical arcs, including entry
types, agree. The differences in high entry counts by type form
a ternary vector in the balance kernel: each slot is used once,
and the high exit count for each gap fixes the high input count
there. If the vector is zero, the determinant signs agree by
the toggle count of [densecut.md §4](densecut.md). In the split
network the slot choices then agree individually. Tied diagonal
factors cannot change that conclusion.

## 2. Two forced orientations

Suppose the determinant vanishes. Every matching must have
an opposite-sign partner with the same monomial. If there is
no nonzero ternary kernel vector this is impossible. Otherwise
nullity one makes this vector unique up to sign; normalize its
free coordinate to one.

Each type in its support is used exactly once by every matching:
two uses would already occupy both layers and forbid a change.
Thus the entire set of exceptional types is oriented in one of
two ways A,B. In A choose the low slot for every positive entry
of the kernel vector and the high slot for every negative one.
B reverses these choices. The occupied exceptional slot set X
is the same by balance. If starts within an orientation repeat
or are unavailable, cancellation is impossible.

These necessary conditions are polynomial tests. Check that
both orientations extend to matchings. At each exceptional slot
test that no other edge can occur, and check by forcing pairs
of edges that no matching mixes A and B. If any condition fails,
the determinant is nonzero. From here on its only terms are
the two orientation sums.

## 3. The algorithm

Temporarily **untie** all cells, giving every occurrence its
own variable. In each orientation separately, retain just
edges in some matching and split their bipartite graph into
connected components. This is the fine
[Dulmage–Mendelsohn decomposition](https://ris.utwente.nl/ws/files/6033071/thesis_M_Bomhoff.pdf#page=50)
on a graph with a perfect matching. One may simply test edge
inclusion by ordinary matching.

Treat cells in the ordinary slot rows (slots outside X) as
markers. Compare the two lists of supported components touching
any marker, including their full physical row and column labels
**with layers distinguished**.

* If the lists differ, return nonzero.
* Otherwise take any A matching and fix its ordinary slot choices
  in both orientations. Expand at all the fixed slot rows.
  Compare the remaining two signed products after restoring ties.
  Return zero precisely when the two products cancel.

Here are details of the comparisons. For a fully independent
matrix the component determinants are its irreducible factors.
Indeed edge monomials are distinct, and degree one at each
row and column forces that vertex's variables to belong to
one factor. Connectivity proves irreducibility. So equal lists
in the first test say exactly that the untied determinant ratio
is independent of the markers.

In the last test every remaining component is within one layer
of one gap. No variable is repeated inside that layer. Thus we
can again factor by supported components, now comparing the
multisets of physical cell sets after forgetting the layer.
Keep the row and column permutation signs of the slot expansion
and component grouping, using a common physical order inside
each block. Both orientations use the same exceptional type
variables once each, so those factors agree. The fixed ordinary
markers agree too. This is an exact comparison even if several
factors coincide after restoring ties.

The nontrivial point is why the first test is necessary for
cancellation **despite** having untied the cells. We prove this
next.

## 4. Segments forced by synchronous switching

Fix an A matching and contract its matched row-column pairs.
Direct every allowed cell from its row pair to its column pair.
An edge belongs to a perfect matching exactly when it lies on
a directed cycle, allowing loops, by alternating-cycle exchange.
Thus the union of matching edges splits into strongly connected
components. Ignore all other cells.

Every nontrivial simple directed cycle meeting an exceptional
slot visits all of X: switching that cycle changes one
exceptional choice and therefore all of them. A B matching
exists, so X is in one component and there is such a cycle.
Fix its cyclic order on X. Any directed walk from one exceptional
vertex to the next encountered exceptional vertex, with no
internal exceptional vertex, must go to the successor in this
order (exclude the matching self-loop). Otherwise shorten
ordinary repetitions and append the return portion of the fixed
cycle. This gives a closed walk meeting a proper nonempty subset
of X, hence a simple cycle through an exceptional vertex missing
another one.

Every ordinary vertex in this component lies between two
successive exceptional vertices by strong connectivity. Its
segment is unique: concatenate any approach from X with any
departure to X, both avoiding internal exceptional vertices.
The successor rule forces both labels. Arcs between ordinary
vertices stay in the same segment.

Consequently for each segment from i to its successor j, the
A matrix after slot expansion uses the ordinary matched pairs
of that segment. In B the exceptional row i replaces its
matching choice by the B edge, and the exceptional column at
j is available to this segment. Thus its matrix before expanding
that B edge adds row i and column j. After expanding, it differs
from the A segment by exchanging one column, or is unchanged
if the edge goes directly to j. Different segments have disjoint
ordinary rows and columns. Other components give unchanged
factors. Permuting into this form costs only a fixed sign per
orientation.

## 5. Why untying works

In the tied determinant, opposite-sign partners must agree on
all ordinary markers by Section 2. At fixed ordinary marker
choices within an orientation, expansion leaves a product of
single-layer determinants. Each feasible product is nonzero
because the variables are independent within each layer, even
if shared across products. Therefore cancellation implies that
the two orientations permit exactly the same ordinary marker
assignments, and that their signed products cancel at each such
assignment separately.

The assignments form a Cartesian product over the segments
and unchanged components. At fixed ordinary choices, the
exchanged columns of a segment must belong to the same
(gap,layer) block, by counting rows and columns in each block
after expansion. Thus the ratio of the two segment contributions
cancels down to a rational function of just that one block,
a numerical sign, and fixed exceptional marker factors. Ignore
the latter, whose total product agrees across orientations.
This statement includes the unchanged-segment case.

The product of the segment ratios is constant over all
assignments. Vary one segment while holding all others fixed.
Its own ratio must be independent of its ordinary assignment.
This step works even when segments share physical variables.
Because that ratio uses just one block, **the equality between
its values for different assignments survives untying**: all
remaining physical variables receive the same injective renaming
into that block, for every assignment of the segment. Signs are
unchanged. Summing over the ordinary markers now shows the
untied orientation ratio is independent of all ordinary markers.
This proves necessity of the component test.

Conversely, when that test passes, the common marker-containing
component factors can be canceled before tying. They stay
nonzero on tying: fixing ordinary marker choices leaves
single-layer factors, and ordinary choices can coincide as
monomials across layers only by a balance change. Within a
fixed orientation such a change is impossible. Equivalently,
cross multiply the untied ratio identity with the two fixed
ordinary-assignment coefficients and then restore ties. Those
coefficients are nonzero products of single-layer determinants.
The ratio is therefore determined by the one comparison in
Section 3. This proves sufficiency.

## 6. Verification and limitations

[onebalance.py](onebalance.py) uses ordinary matching, strongly
connected components, rational nullspace computation and signed
factor comparisons. It checks full exit independence against the
independent signed path expansion in [strands.py](strands.py),
including unused slots, a marker-sensitive example, the
four-slot cancellation and the six-slot surviving example.
These finite tests are not formal verification.

The algorithm computes ranks and greedily recovers an exit
basis. It does not require, or claim to output, an acyclic
linkage witness. Two independent balance relations can permit
several distinct switches, so the single-cycle segment argument
does not establish the general two-layer result. General
deterministic polynomial-time Exact Matching remains open here.
