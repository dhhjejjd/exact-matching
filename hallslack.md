# Routing exceptional pairs by sparse labels

This removes the red part-size parameter in [chaincut.md](chaincut.md).
In particular a complete multipartite graph of **either** color now
counts as one exceptional block, even with arbitrarily many large
parts. We use a stronger routing statement allowing prescribed
counts and a background of ordinary matching edges.

## 1. Statement

An option has two lists of vertices, called left and right. Each
entry carries a set of at most r symbols, r >= 1. The option supplies
a pair of distinct original vertices if in some orientation the left
and right entries have disjoint symbol sets. An original vertex can
occur on both sides, with different sets. Lists are sets of names
on each side. Equivalently the forbidden relation is covered by
rectangles with each name in at most r rectangles on its side.
The symbol representation is supplied. The option has a single
color. A complete multipartite graph uses both lists equal to its
vertex set and one symbol per part on both sides.

**Routing theorem.** There are t options and a direct graph on
the same vertices. A matching assigns each of its edges to one
available role, direct or in an option. Impose arbitrary rational
linear constraints on the t option counts. In either setting below
one can decide and recover a perfect matching with exactly k red
edges in deterministic time f(t,r) poly(input).

* The direct graph is bipartite, with nested direct red neighborhoods
  on one side. Each list of each option lies entirely on one side
  of the given cut. The two lists can be on the same side.
* The direct graph has arbitrary blue edges. Its red graph is a
  threshold graph, or more generally passes the four-endpoint
  repair test below for all disjoint direct red pairs. The lists
  are unrestricted.

The second case includes a purely blue base. Different options may
overlap, and the direct graph can overlap them. In the unconstrained
single-color option problem compare the semi-ladder method of
[switchslot.md](switchslot.md) and the sparse-hole method of
[holes.md](holes.md). The extra issues here are simultaneous
multiplicities and an interpolated direct cost. A symbol can
exclude an arbitrarily large rectangle.

**Automatic version.** Cover both colors by options as above.
If deleting b entire options leaves a bipartite union with red
a chain graph, ordinary Exact Matching takes f(b,r) poly(input).
No cut or deletion set is needed. Section 7 gives the reduction.

## 2. Why a margin is useful

For a complete multipartite cross option used q times, the Hall
test on the chosen endpoints says that each part occurs at most
q times across both sides. Imposing only those inequalities on
fractional endpoint choices fails. Take blue identities between
two rows and two columns and red off-diagonals. For q=1 one can
reserve either identity's two endpoints in the relaxation. Their
equal mixture puts total mass one in each part. But the only
perfect matchings have zero or two reds.

Instead we first try to keep each symbol load small. Failure will
reveal a bounded list of possible heavy symbols. For a heavy
symbol we route pairs using it separately. This may create many
subproblems, but every such descent shortens the symbol lists.
Small subproblems are treated exactly.

### The direct interpolation property

Add independent slots, each demanding one distinct original
neighbor, by zero-cost edges. In the first setting put the slots
opposite their lists. Direct red edges cost one. The attainable
costs form an interval by [chaincut.md, Section 1](chaincut.md).
In the second setting require the following of any two disjoint
direct red edges ab,cd: either their four ends have a direct
pairing with one edge of each color, or both cross pairings
contain a direct red edge. A threshold graph passes since the sum
of its four vertex weights is at least twice the threshold.
Use [chordclosure.md, Section 1](chordclosure.md) for interpolation.
The two red edges in that argument are always direct. Thus the
test is unchanged by adding slots, restricting their neighborhoods
or reserving some of their assignments. This gives a polynomial
witness algorithm between the minimum and maximum in both cases.

## 3. A bounded tree of choices

Assume t >= 1. Use the following deliberately generous bounds.

    H = 16 r²
    N = t (2H+2)^(2r+1)
    D = 1 + 2HN
    C_0 = 1
    C_m = 128 r D N (C_(m-1)+1)    for 1 <= m <= 2r.

A tree node is a relation with left and right symbol budgets a,b
and size variable q counting assigned edges. Its level is m=a+b.
At a root use a=b=r. Levels strictly decrease down the tree.
Every terminal allotment of q pairs uses q original endpoints on
each side, selected by independent slot groups. The cost of all
pairs is charged **only at the root**.

At level zero all pairs of distinct names are allowed. Otherwise
branch on a small node q < C_m or a large node q >= C_m.

**Small.** Guess q and realize its pairs by individual slots.
For each pair guess a complete rectangle of allowed pairs, ignoring
equal names, and take one slot on each shore of that rectangle.
Here is a short list of rectangles covering the relation. Encode
symbols by binary identifiers. Choose up to 2r bit positions and
a subset of the resulting bit strings. On the left allow entries
whose symbols all have selected strings in the subset, on the
right entries whose symbols all have strings outside it. A disjoint
pair is covered: at most 2r positions distinguish its at most 2r
symbols, by repeatedly separating two coincident strings.
For input length S this takes f(r)(1+log S)^O(r) rectangles.
Guessing a bounded number independently is FPT since
(1+log S)^u <= f(u) S. Genuine assignments lift to some guess,
and every pairing of a slot pair is allowed.

**Large.** Maintain an ordered list of discovered heavy symbols,
initially empty. At each discovery process only the residual
entries avoiding all earlier heavy symbols. For a new symbol h
create two children:

* left contains h, right avoids h,
* left avoids h, right contains h.

Erase h on the containing side in each child, lowering that
side's budget by one. Skip empty children. Entries avoiding h on
both sides continue as the residual lists. An allowed edge cannot
contain h on both sides, so the split is exhaustive. Earlier
children do not change. Each child has its own count. The number
assigned to the final residual lists is q minus the sum of the
child counts, required nonnegative. For that many pairs just use
one aggregate slot group on each side. Disjointness there is
temporarily ignored.

For a large node u and a symbol h write l(u,h) for the total
number of selected endpoints bearing h on the two sides of u.
Measure it over **all** descendant slot assignments, including
the residual groups of u, using the symbol sets at u before any
of its splits. This is a linear sum of original-to-slot amounts.
For discovered symbols require

    8r l(u,h) >= q + 1.                                  (1)

As tentative caps on every other symbol require

    8r l(u,h) <= q.                                      (2)

The sum of loads at u is at most 2rq, even fractionally. Hence
there are at most H discovered symbols, or the branch is
impossible. No node needs more than 2H children, so at most N
nodes ever arise along a branch. At a discovery after H symbols
discard that child branch immediately. The thresholds above only
depend on t,r.

## 4. Testing caps and extracting a small failure certificate

There is at most one integer count per node. Bound them by half
the original order and impose the size, consistency and input
constraints. Use one demand vertex per slot group, with demand
equal to its slot count. Original vertices have demand one.
Include nonnegative real edge amounts with these degrees.
Impose the exact cost row, namely direct red amount plus the
red root counts equals k. Include (1) and the tentative caps (2).

For the nonbipartite case split the integer counts by parity.
All demands are affine integral expressions, so this fixes the
odd-demand vertices. Require cut amount at least one whenever
a shore has odd demand sum. The cut list remains fixed even at
fractional count vectors in this parity branch. At integer counts
the underlying polytope before the cost and load rows is the
integral perfect b-matching polytope. In the bipartite case
transportation integrality suffices, without odd cuts. See
[budgetprofile.md, Section 1](budgetprofile.md) for the lifting
argument, polynomial odd-cut separation and bounded-dimensional
integer search on the projected LP. Thus all these feasibility
tests take f(t,r) poly(S). The cost and load rows need not
preserve integrality.

If the test fails, first check it without any tentative caps.
Failure even there rejects this branch. Otherwise extract an
inclusion-minimal infeasible set of tentative caps by trying to
remove each one and retaining the removal if infeasibility persists.
These tests keep all other constraints. In particular they
quantify over all allowed integer counts.

**Claim.** There are at most 4^N HN caps in the extracted set.

Fix one parity class and any subfamily of the caps. In the real
coordinates z obtained by writing the counts as twice z plus
the parity bits, project the continuous system to z. Its
projection is the intersection of the projections using at
most HN of these caps at a time, including the empty choice.
Indeed fix a real z with feasible uncapped system but infeasible
capped system. Minimize the largest value of 8r l(u,h) - q over
the caps in this subfamily. The optimum is strictly positive by
compactness. At most H caps per node attain that maximum by the
load bound. Those attaining it already rule out z. Otherwise
moving a little toward a point satisfying them would strictly
decrease the maximum, as all other caps had strict slack relative
to that maximum.

By [Doignon's integer Helly theorem](https://klein.mit.edu/research/highschool/primes/materials/2023/Arun.pdf#page=2),
when the intersection of those convex projections contains no
integer z, at most 2^N projections already suffice. Take their
caps and unite over at most 2^N parity classes. The resulting
subfamily is infeasible, proving the claim by minimality.
This is a size proof. The algorithm never enumerates subfamilies
of size HN.

Branch on one cap from the certificate being violated and discover
that symbol at its node, imposing (1). For an actual solution
consistent with the existing guesses there is an integral flow
in the uncapped system: use its assigned pairs to fill the slots.
Some certificate cap must fail there. Integrality gives (1),
and the residual pairs can be routed through the new children
without changing any ancestor's assigned endpoints. The capped
test is restarted after the new guesses. The tree only grows
and there are at most HN discoveries. This proves the search
bound and preserves at least one branch of every solution.

## 5. Rounding a feasible test without losing the target

Fix the integer counts returned by a successful test. Take an
extreme point x of its remaining LP, obtainable by successive
linear optimizations. Let F be the smallest face containing x in
the underlying integral degree polytope **before** imposing costs
and loads. At most H tight tentative rows occur per node, again
by summing the loads. Including every discovered row and the
cost row gives

    dim F <= 1 + 2HN = D.

Otherwise some nonzero direction in F at x would preserve every
active extra row, contradicting extremality. Rows involving
only fixed counts do not matter here.

**Slot lemma.** At most 4D fractional entries of x touch a given
slot group. To see this, take an integer vertex of F and span the
face directions by dim F independent incident edge directions.
Each such direction has at most four nonzero entries incident to
any one demand node. Indeed, color the positive and negative
units of the difference of adjacent integer vertices oppositely.
Balanced degrees give alternating closed walks. Take a shortest
nonempty alternating closed subwalk of even length. It visits
any vertex at most twice, since two occurrences of the same
parity would split off a shorter such walk. Its signed difference
is nonzero and sign-compatible. Adding it to one endpoint and
subtracting it from the other gives two feasible integer degree
points with the same midpoint as the original edge. By the face
property both lie on that edge. Thus the direction is proportional
to the subwalk difference, giving the four-entry bound.
Every fractional slot incidence varies on F by integrality, so
the union of those supports proves the lemma.

The factor four can occur. Take two triangles sharing just their
center of demand two, every other demand one. One solution uses
both center edges in the first triangle and the far edge of the
second. The only other solution reverses the roles.

Lock every original-to-slot amount equal to zero or one. These
locks define a face of the integral degree polytope since original
degrees are one. Its integral extrema bracket the direct cost at
x. Expand the groups into individual slots, preassigning fixed
ones and forbidding zero entries. Interpolate between the two
extrema by Section 2. No direct red edges are lost except at
preassigned vertices. Small slot pairs still use their prescribed
rectangles.

At a large node of level m the number of descendant slot groups
including its own is at most 2N(C_(m-1)+1): aggregate groups
come in pairs, and each strictly lower small node uses fewer
than C_(m-1) pairs. For each load only unlocked incidences can
change, each by at most one. The absolute change is at most

    8 D N (C_(m-1)+1) <= q/(8r).

Consequently each symbol not discovered at this node now has
load at most q/(4r). Recovered assignments need not still obey
the heavy lower bounds, which were search conditions only.

## 6. Repairing the residual pairs

Work from leaves to roots. At a large node combine the repaired
child matchings with an arbitrary pairing of the residual
endpoints. Child pairs are valid also at the parent, since a
symbol erased at a split is absent on the other side. Each bad
residual pair a,b avoids all the node's heavy symbols on both
ends. Among the q current pairs u,v at most q/4 have v sharing
a symbol with a, by the light loads and the r-symbol bound.
Likewise at most q/4 have u conflicting with b. Choose a pair
avoiding both problems and replace the two pairs by a,v and
u,b. The bad pair itself was excluded. The replacement is valid
and strictly decreases the number of bad pairs.

This operation may use a partner from an already repaired child.
Only the parent's two endpoint sets must be preserved from now
on. All ancestor loads depend just on these sets, not the pairing.
All selected original names are distinct. At the roots we recover
the exact prescribed cost and count conditions. This proves the
routing theorem.

## 7. Finding a bipartite core

For the automatic version first split each option into the
connected components of its undirected support that contain edges,
restricting both lists to each component. There are at most
binom(2r,r) such components per option. Indeed choose an oriented
allowed pair per component and take its two symbol sets A_i,B_i.
They are disjoint, while A_i meets B_j for i different from j,
since the original names are then distinct and no edge connects
the components. In a random ordering of the symbols, the events
that all of A_i precede all of B_i are pairwise incompatible
and each has probability at least 1/binom(2r,r). Thus a successful
deletion uses at most b binom(2r,r) component labels.

Use the cut search of [chaincut.md, Section 3](chaincut.md)
with the following details. Force deletion of each nonbipartite
component label. Branch on red induced disjoint edges, triangles
and five-cycles as there. Each remaining connected label has two
fixed shores from its proper coloring. The deletable node in the
restricted odd cycle transversal enforces one color on each shore
and opposite colors across them. Connectivity alone justifies
this, so completeness of the bipartite label is unnecessary.
Anchor red labels to the current chain bipartition as before.
A successful deletion has all its surviving red edges in one
component if any, giving the common anchor flip.

For the returned cut restore the current red chain induced on
endpoints of surviving red labels. Keep all crossing blue edges
directly. Each discarded component label gives at most four
options by restricting each of its two lists by side of the cut.
These roles may overlap what was restored. Section 1 now applies
with at most 4b binom(2r,r) options, using increasing search
budgets until a sufficient decomposition is obtained. In
particular **r=1 suffices for arbitrary complete multipartite
labels of both colors**, without bounding part sizes or counts.

## 8. Checks and limits

Run `python hallslack.py` with SymPy. It checks the splitting
rule against direct perfect matching recursion with overlapping
lists, tests repairs borrowing partners from children, computes
dimensions of small exposed faces exactly, and checks a scalar
finite model of cap deletion. The small checker fixes endpoint
sets and retests heavy symbols on residual sets. It does not
implement the parameterized integer search or certify its
running time. The proof is not formalized.

There is no general bound on both the number of exceptional
options and their symbol budgets. Take m disjoint squares with
opposite edges red and the rest blue. In either color each
option has at most binom(2r,r) edges by the same ordering argument.
To leave a red chain one must discard labels covering at least
2m-1 red edges. The squares themselves are easy by component
decomposition. The result uses actual matchings and
degree polytopes, without a signed-coefficient inference.
