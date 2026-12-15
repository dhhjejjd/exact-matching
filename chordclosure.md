# Finding exceptional red blocks by failed interpolation

Consider Exact Matching on an undirected loopless graph. Blue edges
are arbitrary. Supply a cover of the red edges by complete blocks.
A block i consists of two sets L_i,R_i, with every pair of distinct
vertices across them red. The shores may overlap or coincide, and
different blocks may overlap. A single edge always works. Both
colors may be available on a pair.

Assign each red edge of a perfect matching to one block containing
it. Write c_i for the number assigned there and w for the total.
Include all possible assignments. Call a matching high if w > k,
where k is the target.

For a set E of block labels, let T be the union of the red blocks
**outside E**. We ask the following of any two disjoint T edges
ab,cd occurring together in some high perfect matching.

* Either their four ends admit a perfect matching of one T edge
  and one blue edge, in any pairing,
* or at least one of ac,bd and at least one of ad,bc belong to T.

Call E admissible when this holds for every such pair. Define

    d = min over admissible E of affdim { c_E(M) : M high }.

Dimension is over the rationals and the empty family has dimension
zero. Taking all labels always works.

**Theorem.** Decision and recovery of an exact-k perfect matching
take deterministic time f(d) poly(input). Neither E nor d is needed.
For blocks with matching number at most s the running time can
also be bounded by

    [2(s+1)]^d poly(input).

In particular with one label per red edge the bound is
4^d poly(input), without a supplied decomposition. One can also
swap colors and replace k by n/2-k.

The point is to pay only for the variation of the exceptional
counts on the strict high side. Even the labels of those blocks
are discovered during the search. A low matching may use edges
whose high-side count is identically zero. Deleting all such
edges is unnecessary.

This uses the profile approach of
[NickGuAI](https://github.com/NickGuAI/deterministic-exact-matching/blob/8d959bfed8ed1531edefcb7fa4448e12737ad4f9/research/counts/theory.md)
and [fermionoid](https://github.com/fermionoid/deterministic-exact-matching/blob/6ac6cfb542b8519f2dc78496cfd5d72799b742ae/research/profiles.md),
the sparse queries of [budgetprofile.md](budgetprofile.md) and the
lattice step of [crossprofile.md](crossprofile.md). Here the
untracked part can itself have many independent counts.
For algorithms based on the density and chords of the underlying
graph see [El Maalouly, Haslebacher and Wulf, STACS 2024](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2024.33).
The four-vertex test here concerns one color and allows repairs
by the other.

## 1. Interpolating, or finding a conflicting pair

Start with two perfect matchings of costs below and above a desired
integer. In this section cost counts red edges. Some extra vertices
may have been added, with only zero-cost edges. Take the alternating
components of the two matchings and change them one at a time.
Stop at the first crossing. Either the target is found or we have
P below and Q above differing on one alternating cycle. Treat
parallel choices as two-edge cycles.

Along this cycle write the Q edges as a_i b_i and the P edges as
b_i a_(i+1), with costs q_i,p_i respectively, in cyclic order.
The gap g is at least two. Start the running sum of q_i-p_i at
zero and take the steps i and j first reaching one and two.
Thus i < j, q_i = q_j = 1 and

    sum_{i <= t < j} (q_t - p_t) = 1.

Put a,b,c,d = a_i,b_i,a_j,b_j. The four vertices are original.

1. A mixed pairing on these vertices replaces the two Q edges
   and drops Q by one.
2. A red ad replaces Q edges i through j by that edge and P
   edges i through j-1. This also drops Q by one.
3. A red bc replaces P edges i through j-1 by that edge and Q
   edges i+1 through j-1. This raises P by one.

These formulas include adjacent steps. All other vertices stay
matched. If no move works, return the two Q edges as a conflict.
Otherwise the new matching lies strictly between P and Q. Keep
the side bracketing the target and repeat the crossing operation.
The next crossing cycle is contained in the old vertex set.
If its size is unchanged it is the entire difference there and
the gap has decreased. Thus cycle size followed by gap decreases
lexicographically, giving polynomial work.

For example, if red is a threshold graph this proves full interval
interpolation for arbitrary blue edges. In the vertex-weight
description of a threshold graph, the sum of the four weights
is at least twice the threshold. Each cross pairing must have
a red edge. The mixed alternative also allows red induced paths
on four vertices when the other two ends can be paired in blue.

## 2. A one-sided closure

Handle odd order, absent perfect matchings and targets outside
the minimum and maximum first. Return endpoint witnesses directly.
A search node has a set B of pivot labels, initially empty.
The pivot counts are affinely independent as functions modulo
constants on the high assignments. Let D contain every label
whose count is an affine function of these counts on that family,
including B itself. Write these equations as

    c_i = f_i(c_B)   for i in D.

We explain their computation below. Test each equation individually
for a violation by an assignment with w >= k. Any violation gives
an exact witness since all high assignments satisfy the equation.
Henceforth every exact assignment satisfies all of them.

For proposed counts y on D satisfying the equations reserve y_i
pairs of slots for each i in D. One slot of each pair has as
neighbors L_i, the other R_i. Slots are independent new vertices
and all their edges have cost zero. Retain the blue graph and
all original red edges **with labels outside B**. In particular
labels in D minus B remain available directly. Recover an original
matching by joining the two original partners of each slot pair
with label i. Count the reserved pairs once, adding the constant

    h = sum_{i in D} y_i

to the direct red cost. Any original exact assignment lifts for
its own y by sending its edges labeled in D to the reserved slots.

**Key observation.** Any expanded matching of total cost at least
k has no direct red edge labeled in D. In fact after reconstruction
its pivot counts equal y_B exactly. The equations hold for this
matching, so the reconstructed count at each i in D is precisely
y_i. The reserved slots already account for all of it.

This is why we can impose just lower bounds at dependent labels.
A cheaper matching can use additional edges of those labels.
In particular none of the direct repair edges of a still unknown
exceptional set containing B need be removed outside that set.

## 3. Searching without the exceptional set

Test whether there is an integral y as above for which expanded
perfect matchings bracket k, including equality. If there is none,
the original instance is negative, by the lift. Otherwise compute
both extrema for one such y and apply Section 1 with target k-h.
Return any witness after reconstruction.

On a conflict, take the labels u,v of the two direct red Q edges.
Both are outside D by the key observation. Branch by adding u
or v to B, ignoring a duplicate child. Each choice raises the
high-side affine dimension by one.

To prove the bound, fix any optimal admissible E. Suppose B
is contained in E. If both labels were outside E, their two
edges would be T edges occurring together in a high original
matching, by reconstructing Q. Any mixed pairing or red chord
promised by admissibility is still available directly, since
all labels outside E are outside B. This contradicts the
conflict. Hence at least one child still has its pivots in E.
Such a path cannot go deeper than d. Breadth-first search
therefore visits at most 2^(d+1)-1 nodes before getting an
answer. An infeasible bracketing test even at an off-path node
rejects globally, since the lift works at every node.

Alternatively, before testing bracketing one may scan disjoint
red pairs with labels outside D. Test co-occurrence above k
by removing the four endpoints and maximizing the remaining
red count. If a high pair lacks the mixed option and one of
the two cross pairings has no direct red edge outside B, branch
on it immediately. The same proof applies. Once this scan passes,
interpolation cannot fail.

## 4. Implementing the queries

For a small set I of prescribed block counts, reserve slot pairs
as above for I and remove direct labels in I. This realizes exact
counts. To learn D, for each j outside B find the affine hull
of the projection onto B plus j on assignments with w >= k+1.
Start with one sample. Compute equations for the current sample
hull. For each equation ask for a violation in either direction,
clearing denominators to use integer inequalities. A witness
enlarges the hull. Once none exists the hull is exact. A dependent
coordinate gives the required affine function, and its boundary
test changes only the budget to w >= k. At most |B|+1 coordinates
are prescribed at once.

For the bracketing query use all D equations together. Take the
integer points in this affine space as y = a + Uz with z integral
of dimension |B|, using one actual high point a and a basis of
the saturated direction lattice. One can clear denominators in
the equations and use a Smith decomposition as in
[crossprofile.md, Section 2](crossprofile.md). All equations come
from polynomial-bit integer samples. Impose 0 <= y_i <= n/2.
In the sparse queries just use the prescribed coordinates as
the integer variables.

Here are the optimization details. Use one node of degree y_i
per shore instead of y_i copies, with separate nodes even for
identical shores. The original vertices have degree one. The
cost in an expansion is the sum of direct red amounts plus
the reserved count h. Split the integer variables by parity,
fixing the set of odd-degree nodes. Use nonnegative real edge
amounts, the prescribed degrees and cut capacity at least one
on every shore containing an odd number of odd-degree nodes.
For fixed integer degrees this is the perfect b-matching
polytope, or equivalently the projection of the ordinary
expanded matching polytope. For the lifting proof, odd-cut
separation and fixed-dimensional integer search with this
implicit LP see [budgetprofile.md, Section 1](budgetprofile.md).

For a sparse query impose the required linear conditions on
the counts and a lower bound on cost. At an integer prescription
maximize cost again to recover an integral witness. For bracketing
use two copies sharing y, with total costs at most and at least
k respectively. At integer y recompute the two integral extrema.
A fractional point at cost k alone gives no exact matching.
Section 1 either constructs one from the extrema or identifies
a new branch. All calls have at most |B|+1 integer variables
and polynomial separation per parity case. This proves the FPT
bound.

When block matching numbers are at most s, simply enumerate
0 through s on each prescribed coordinate, and on just the
pivots for bracketing. Compute all other required values from
the equations, discarding nonintegral or out-of-range values.
Each trial uses ordinary weighted matching on a polynomial-sized
graph. The extra factor s+1 in a sparse query is polynomial since
s can be capped at n/2. This proves the explicit time bound.

## 5. A separation with large empty rectangles

Let m be a multiple of four, m >= 12, and use vertices A_i,B_i
for i=1,...,m. The red graph consists of the A clique, every
diagonal A_i B_i and the extra edge B_1 B_2. Blue edges are all
remaining B pairs and A_i B_(i+1), A_i B_(i+2) cyclically.
Take k=m/4. The underlying graph has arbitrarily large empty
rectangles between separated index intervals on opposite shores.

Use the clique block, the star with edges A_1 B_1 and B_1 B_2,
and single blocks for the other diagonals. Taking just the star
as E works. Two remaining diagonals admit the red A edge and
blue B edge. Whenever one of the two edges is inside A, each
cross pairing has an A edge. The full red graph fails the test
on the first two diagonals in the all-diagonal matching.

Any set of diagonals with no cyclically consecutive indices can
be used with exactly those red edges. On the remaining indices
match each A to the next remaining B cyclically, a blue jump of
one or two. For each index i, take all indices of its parity
except i, and compare with the whole parity class. Both matchings
are high. The only red change is the addition of diagonal i.
In particular d=1 for the displayed cover, whereas tracking all
block counts gives dimension at least m-1.

Even allowing a new cover, leaving a threshold red graph would
require removing all but at most one diagonal of indices 3
through m. Two such diagonals have a cross pairing with no red
edge. No complete block can contain both, since such a block
would supply both edges of one cross pairing. For each removed
diagonal the comparison above, with identical assignments on
common red edges, gives a separate unit direction among removed
block counts. Thus the threshold-only variant needs dimension
at least m-3.

## 6. Checks and limits

Run [chordclosure.py](chordclosure.py) with Python, NetworkX and
SymPy. It learns high-side dependencies from directly enumerated
profiles and uses a pivot grid in place of the implicit integer
search. It then builds actual slot graphs, runs weighted matching,
executes both chord moves and mixed replacements, and branches on
failures. It checks decisions and lifted witnesses against vertex
recursion for all three-color states (absent, red, blue) on four
vertices, seeded overlapping block covers, two independent switches,
a low matching using a dependent label directly and a small member
of the separation family. These are finite checks, without formal
verification of the proof or an implementation of the FPT LP.

The parameter is unbounded. For example, use m disjoint four-cycles
each with two opposite red singleton edges and the other two blue.
At k=1 and m >= 2 the two red edges of each component can occur
together above k and have no repair, so one label per component
must be exceptional. The all-red choice and the choices turning
off just one component show dimension at least m. Component
decomposition solves that example separately. No general
polynomial bound follows here. All tests use actual matchings,
without inferring a signed coefficient from its support.
