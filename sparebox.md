# Shared spare supplies in Exact Matching

Let U be the maximum fractional red count when the blue and red
vectors must each lie in the matching polytope of their own
color, and their degrees must add to one at every vertex.
We give an explicit deterministic bound for listing every
attainable red count with a perfect matching witness:

    2^(2^O(U+1)) poly(input size).

This is a second proof of the [two-color theorem](colorpoly.md).
It eliminates the directed grid algorithm and the entire signed
rank calculation from that application. The bound is still
parameterized. Even when one is the maximum attainable red
count, U can be unbounded, as shown in [Section 6](colorpoly.md#6-separation-and-limitations)
of that note.

The starting point is fermionoid's new
[cut-covers draft, Sections 5–6, commit a132240](https://github.com/fermionoid/deterministic-exact-matching/blob/a132240afc67a787dbfc060a083f95cf2a95f1c7/research/cut-covers.md).
Its grouped Hall lemma permits a change of one proposed port per
active odd block. We use that result with extra positions that
**must be present with the same names in every test**. This
preserves the full relation to an arbitrary remaining matching
problem. Without that qualification there is a ten-vertex
counterexample, even with a matching of size two as the entire
exterior edge set.

## 1. Short lists of cuts

We quantify the single-terminal construction of
[foldspan, Section 1](foldspan.md) and the cited draft.
The branching below is related to the important separator
bound of [Chitnis, Hajiaghayi and Marx, Lemma 4.1](https://www.cs.bme.hu/~dmarx/papers/chitnis-directedmway-soda2012.pdf#page=6).
We give the joint guarantee needed here directly.

Fix sources S in a digraph D. Linkage means vertex-disjoint
paths from S, free pairing, endpoints included, zero length
allowed. For each terminal v and positive k construct a list
of at most 4^k separators of size less than k blocking paths
to v. Lists may be empty. For any tuple of length at most k,
linkage fails precisely when for some nonempty subtuple we
can pick one listed separator per position whose union has
size less than the subtuple length.

Reverse the graph, split each vertex into an input and output
with a unit arc between them, and give all other arcs infinite
capacity, implemented by a number greater than |V(D)|+k.
Connect the outputs of S to a common sink. A demand for v
forces its input onto the source side. The cut value for a
set of demands is its linkage rank by ordinary maximum flow.
A cut means a source shore containing all forced vertices and
excluding the sink. Its boundary is recorded by the names of
the unit arcs leaving it.

For one forced input start with budget k-1. Compute the
**largest** minimum shore W for the current forced set, of
cut value l. Such a shore exists by submodularity and equals
the complement of the vertices reaching the sink in a
maximum-flow residual network. If l exceeds the budget, stop.
If l=0 emit the accumulated names. Otherwise take a unit
arc a to b leaving W.

* Delete this arc, add its name to the accumulated set and
  reduce the budget by one.
* In a separate branch keep the arc and force b as well.

In the first branch l drops by at most one. In the second
it rises by at least one by the choice of W. Twice the
remaining budget minus l drops at every step, giving the
list bound and construction time 4^k times a polynomial.
Every output blocks the original single demand.

For completeness, take a failed tuple with rank below its
length and let F be its largest minimum shore. For each
position run the single-demand branching, tracking the full
tuple as a comparison problem. The current W is contained
in F by cut submodularity: intersection is feasible for the
single search and union for the full one. Here the extra
forced vertices of the search will always be in F. If the
chosen arc leaves F, take the deletion branch. The full
optimum drops by one and F stays its largest minimizer,
since every new minimum shore was an old minimum shore.
Otherwise b lies in F, so take the forcing branch. F stays
a valid comparison throughout. The remaining budget is at
least the full optimum, so the search succeeds and records
only names from the original boundary of F. The union over
the positions therefore has size at most the failed rank.
The reverse implication follows by cutting the paths.
This works for repeated terminals as well.

### Profiles

Replace each name in each cut by its projection to a common
subset of binary identifier bits. A terminal's profile is
the resulting family of sets. If the union test passes after
projection then it passed before, since collisions only
decrease union sizes. To preserve every test on subtuples
of length at most k among at most 2k specified terminals,
separate all names in their lists simultaneously. There
are at most

    m = 2 k² 4^k

such names. At most m-1 bit positions suffice: split any
nonsingleton class until all are distinguished. Try all
subsets of that many bits, or all bits if fewer exist.

On an input of size N this uses at most
(1+log N)^(2^O(k)) projections. For one projection each
profile is encodable by 2^O(k) bits: at most 4^k cuts,
each containing fewer than k names of at most m bits.
Enumerating tuples of O(k) profiles thus costs at most
2^(2^O(k)) apart from input and projection costs. Test
hashed unions by direct enumeration. For k at least two
a passing pair has distinct profiles: each terminal has
a listed cut of size at most one by applying the list
guarantee to two copies of that terminal.

## 2. Covering the entire spare set

Let Q be supplies, and take disjoint factor-critical sites
with arbitrary exit edges to Q. There are no other edges in
this interface. Factor-critical means that deleting any one
site vertex leaves an internal perfect matching. Let r be
|Q| minus the number of sites. A spare set consists of
exactly the supplies unused by a matching covering all sites.

**Claim.** All spare sets are covered exactly by products
of disjoint domains, with at most r positions. We can also
require the first t positions to belong to a specified P
contained in Q. For each fixed size, use all permutations
within the leading and trailing positions for an ordered
cover. The cost and number of products are bounded by

    2^(2^O(r+1)) (1+log N)^(2^O(r+1))

with an additional polynomial input factor for time only.

First match one marker per site to distinct neighboring
supplies, rejecting if impossible. Fix such an assignment.
Take the r unused supplies as linkage sources. For a marker
assigned q put arcs from every other neighboring supply to q.
For each actual site port add a sink with arcs to it from
its neighboring supplies. Forcing a supply to be spare uses
the supply itself as a linkage terminal. Equivalently add
a private sink after that supply.

A list of port sinks and spare supplies is linkable exactly
when all markers can be assigned along with these additional
positions. Indeed flipping assignments along the paths gives
the new assignment. Conversely compare with the initial
assignment by alternating paths, just as in
[foldspan, Section 2](foldspan.md#2-what-a-tight-side-buys).
The spare positions act as singleton columns. If r=0
only the empty spare set is possible.

For a proposed spare tuple of size a, choose some distinct
active sites. At each such site propose an odd set T_i of
at least three ports whose simultaneous deletion leaves an
internal perfect matching. Require

    a + sum_i (|T_i|-1) = r.

For **every** simultaneous omission of one port per active
site, require linkage of the spare tuple together with all
remaining proposed ports. A genuine solution passes: use
one omitted attachment as that site's marker, retaining all
other attachments.

For sufficiency, remove the proposed spare supplies from Q.
The remaining supply set is now fixed, of exactly the size
needed to fill all actual exits. The simultaneous tests are
exactly the all-omissions condition of the cited draft on
that set. Inactive sites require one neighbor each. Within
each active site compare a matching exposing T_i to one
exposing just an alternative port v. Their alternating path
from v replaces some member of T_i by v. Assign v to that
location. The grouped Hall lemma gives an assignment using
at most one such replacement per site. Hence the required
spare set is realized. This step preserves counts, not the
identities of individual ports. The grouped Hall lemma is a
mathematical input from the draft. No unproved algorithmic
search oracle is needed.

### Constructing the products

Use Section 1 with k=r. There are at most r+floor(r/2)
positions before omissions. Any two can occur together in
a test, since every active set has size at least three.
Thus in a passing hashed pattern all profiles are distinct
when there is more than one position.

For every site and candidate group of distinct port profiles
of odd size at least three and at most r+1, check local
feasibility by adding one dummy per profile adjacent to the
corresponding ports and testing ordinary perfect matching.
Enumerate the spare profiles and groups satisfying the
displayed budget. Check that distinct sites can supply the
groups by bipartite matching. Require all hashed omission
tests to pass. Emit the supply classes of the spare profiles
as a product, intersecting the first t positions with P.
Discard empty domains. All choices in the product work by
sufficiency. Every genuine solution appears by simultaneous
separation of all its listed names. There is no need to
enumerate tuples of site indices. The parameter and mask
bounds above follow from Section 1.

## 3. Arbitrary remaining matching conditions

Use the projection problem of [colorpoly, Section 3](colorpoly.md#3-projecting-some-ports-and-keeping-all-suffixes).
For disjoint P,L in H expose t vertices X of P and an
unspecified subset Y of L. The promise bounds the size of
any feasible P exposure of the same parity by k. For t=0
leave the graph unchanged.

As there, add a large clique of order |V(H)|+2+(t mod 2)
complete to L. Call the result F. Take Gallai–Edmonds on
F-P. Its A part together with P gives Q. Use the D
components as sites, omitting the component containing
the clique if there is one. The clique is too large to
lie in the A part. Thus no site meets L or has a neighbor
in the clique. With o equal to the number of omitted
components, the surplus r is |P|-def(F-P)+o, at most
k+1 on any feasible branch. The deficiency argument in
[colorpoly](colorpoly.md) permits rejecting larger values.

Use Section 2 with the first t positions in P. A full
product consists of leading domains for X and trailing
domains for supplies left to the exterior. For each
product delete **all** sites from H. Add a shadow adjacent
to each supply and a dummy per trailing domain adjacent
to the shadows in that domain. Call this graph J.

For any leading tuple in the product and any Y contained
in L with J-Y perfectly matchable, the dummies choose
trailing supplies. Every supply in Y must be among these.
Every other supply outside the trailing set uses its shadow.
Restore the sites on all supplies except the leading and
trailing tuples, using the product guarantee. This matches
H-X-Y. Conversely, a witness in H-X-Y leaves a spare set
consisting of X and the supplies outside the sites' use
other than X. Choose a covering product with X first.
Its shadow graph matches after deleting Y by giving the
trailing shadows to the dummies. This proves the exact
relation in (3) of colorpoly. Different products need
not give the same suffix graph.

Apply this projection at the positive-budget levels of
[colorpoly, Sections 1–4](colorpoly.md). The level bounds
sum to at most 2U. There are at most 2U such levels, and
each graph has at most a constant factor increase plus
O(U+1) vertices per step. The product of the branch counts
and the time per branch have combined bound

    2^(2^O(U+1)) (1+log N)^(2^O(U+1)) poly(N).

Absorb the logarithmic factor once using
(1+log N)^a at most (O(a))^a times N for a at least one.
This proves the result. Ordinary matching recovers any
needed witnesses on return from projection. The same
bound in the corresponding budget holds for the paired
exposure problem of [colorpoly, Section 5](colorpoly.md#5-a-more-general-paired-exposure-problem).

## 4. Why the exterior cannot simply vary

Take a pentagon on 0,1,2,3,4 in order. Give each vertex i a
private exit to supply i. On the five supplies allow edges
03,13,24. Consider T={0,1,2}. Its complement is an edge.
Omitting 0, 1 or 2 permits a wildcard to take respectively
4, 4 or 3. The unused supplies are matched by 03, 13 or
24 respectively. Yet three exits would require a common
edge of the pentagon and the supply graph as the complementary
pair. There is none. The true exit counts are 1 and 5.

Even two disjoint exterior edges suffice, with every edge
live. Drop 13 and add exits from 0 and 2 to supply 1,
keeping the private exits. When omitting 1, use exits from
0 and 2 to supplies 1 and 2, with wildcard 4. The other
tests still pass. Exterior completion with three exits
requires occupied supplies 124 or 013. Their possible
port sets are respectively 124 or 024, and 013 or 023.
None has an adjacent complementary pair. Each of the ports
0,1,2 can serve as the only exit to supply 1 with both
exterior edges used. Together these matchings cover the
pentagon edges, and five private exits give the remaining
edges. This example does not contradict the fixed-supply
lemma of the draft.

### A sufficient condition for varying supplies

There is a useful extension if the admissible occupied sets
are exactly the bases of a matroid M of rank n on Q, where
n is the total number of slots. Each omission may now use
a different basis. We prove the claim using the same
augmented-chain rules as
[Sections 6.2–6.3 of the draft](https://github.com/fermionoid/deterministic-exact-matching/blob/a132240afc67a787dbfc060a083f95cf2a95f1c7/research/cut-covers.md).

Use one group per site with slots and alternative port
locations as in Section 2 above. Make a vertex for each
allowed slot-supply pair, colored by the supply. Take the
complex K whose faces use distinct slots and at most one
additional option in each group. Color repetition is
allowed in a face. Write h for the vanishing threshold of
augmented homology over the two-element field, graded by
face size. In particular h at least j means every cycle of
size degree below j bounds. Restrict to colors in Y.

In group i let a_i count slots with an ordinary option in
Y and let e_i be one if any option meets Y, zero otherwise.
The draft's join and cone argument gives

    h(K[Y]) >= sum_i max(a_i,e_i).

Indeed ordinary slots give a join of nonempty discrete
sets, and an added option cones over the ordinary choices
outside its slot. The lower bound loses at most one in
that link. A group with only added options contributes one.

For each Y minimize the number of slots meeting Y over
the omission patterns, giving precisely the sum on the
right: an omitted ordinary neighbor can be restored by
the wildcard. Every feasible assignment to a basis needs
at least n-rank_M(Q-Y) colors in Y. Thus the sum is at
least that number.

Join K with a disjoint copy of the independence complex
of the dual matroid, using the same supply colors. Its
restriction to Y contributes at least

    rank_{M*}(Y) = |Y| - n + rank_M(Q-Y)

to h. For the rank bound, remove loops, use a cone at
a coloop, and otherwise delete a nonloop and attach its
cone over the contraction. Deletion keeps rank, the link
loses one, so the bound follows by induction and the same
cone rule. The joined complex now has h at least |Y| on
every restriction to Y. The colorful chain argument gives
a face with all colors. Since the two factors take at most
n and |Q|-n vertices respectively, the slots receive a
basis and use at most one additional option per group.
This is a sufficiency statement, with no matroid promise
required in Sections 1–3.

For instance, suppose the exterior is a graph J containing
Q and the number of slots equals its deficiency. Occupied
sets whose removal leaves a perfect matching are then
exposure sets of maximum matchings of J restricted to Q.
Provided one such set exists, these are matroid bases by
[Gallai–Edmonds](repairpairs.md#1-the-exposure-matroid).
In the two-edge example the exterior has deficiency one,
while the spurious test uses three slots.

## 5. Implementation and checks

Run `python sparebox.py` and `python colorpoly.py` with
the neighboring modules and their Python dependencies.
The two-color driver now uses this projection by default.
Its optional price search is still a numerical proposal
routine with exact integer budget evaluation. The proved
time bound uses polynomial-time LP separation for optimal
prices. The code enumerates actual profile classes and is
intended for small instances.

The checks compare short cut lists against direct linkage,
all spare sets against ordinary matching after each deletion,
and the projection against the full relation for small
prefix and suffix sets. They also check the two pentagon
examples, including liveness in the second. A separate
test enumerates the 813 rank-four matroids on six labeled
elements by basis exchange, using two groups of two slots,
four distinct fixed ordinary options and one extra option
per slot chosen from the last two labels. These are
finite tests, not a formal verification. All applications
here concern actual matching feasibility. No mixed Tutte
minor is tested by its support.

