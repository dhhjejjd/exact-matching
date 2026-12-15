# Exact Matching with separate matching polytopes for the colors

**Update.** [Shared spare supplies](sparebox.md) gives a second
proof of Section 3 and an explicit double exponential parameter
bound. The original proof below remains valid.

Let B and R be the blue and red edge sets of an undirected graph G.
Write M(F) for the convex hull of the incidence vectors of **all
matchings** in F, including the empty matching. After an ordinary
perfect matching test, put

    U = max sum_e y_e
        x in M(B),  y in M(R),
        x(delta(v)) + y(delta(v)) = 1    for every vertex v.

**Theorem.** All attainable red counts in perfect matchings, with
one witness for each, can be found deterministically in

    f(2U) poly(input size).

No prices, order or decompositions are needed as input. In fact 2U
is integral. This bound uses the upper endpoint alone.

For comparison, U is at most the maximum fractional red count
under just the degree constraints. It is also at most r/2 for the
parameter r of [wallgate](wallgate.md): every blue matching in
the mixture covers all vertices outside the red endpoints T.
It exposes at most r = |T| - def(G-T) vertices,
by counting the T vertices needed to cover G-T. The expected
number exposed is 2U. Section 6 gives a family separating U
from both bounds simultaneously.

The proof uses an exposure relation with a **variable suffix**.
Fixing just one representative tuple from a box would risk
changing which suffixes work. We retain a matching instance
for the suffix, and prove an equality of relations.

## 1. Two graphs and prices

For a graph H with designated ports I, call X contained in I
an exposure if H-X has a perfect matching. Equivalently a
matching covers every vertex except exactly X.

Use the blue graph on all n vertices with all vertices as ports.
Use a separate copy of the red graph with a private leaf attached
to each vertex and with just those leaves as ports. Exposing the
leaves indexed by X means matching exactly the originals in X
by red edges. A common exposure gives a perfect matching with
|X|/2 red edges, and conversely.

In the LP the distributions of the two exposures must have
equal vertex marginals. Indeed one distribution comes from
the convex combination of blue matchings, the other from
the combination of red matchings by adding the unused leaf
edges. The converse follows by projecting back. Giving the
blue ports prices b_v and the red ports 1-b_v, LP duality gives

    2U = min_b ( max_X b(X) + max_Y (1-b)(Y) ),              (1)

with independent exposures on the two sides. Here b(X) is
a sum. This also follows by pricing the equality of marginals
in the objective E|Y|.

For any port prices, maximizing the exposed sum takes ordinary
weighted matching. Minimize the sum of prices of covered ports,
requiring all nonports covered by a dominating bonus per nonport
incidence. Thus (1) has polynomial-time separation in epigraph
form, with one inequality per exposure on each side. We use
the standard [LP separation theorem](https://coral.ise.lehigh.edu/~ted/files/ie418/lectures/Lecture12.pdf#page=22).
The bounded box justified below suffices. The constraints
have small integer coefficients.

### Simultaneous thresholds

For integer prices p and j positive give a port score +1 if
p is at least j, -1 if p is at most -j, zero otherwise.
There is a single exposure maximizing the sum of scores at
**every** threshold. More generally the support function of
exposures is linear on each closed chamber fixing signs and
weak order of absolute prices.

To see this, maximize first at strictly ordered nonzero prices
refining the chamber. Compare the matching with any other
admissible matching. Their symmetric difference splits into
alternating paths and cycles. Each path can be switched on
its own, and its endpoints are ports. The change in exposed
sum is a signed sum of two distinct endpoint prices. It cannot
be positive at the strict optimum, and its sign cannot reverse
on the closed chamber. Cycles have zero effect. This proves
both assertions since each threshold score vector lies in
the same closed chamber.

**Integral prices.** Take chambers for b and 1-b **separately**
through a rational optimum of (1), refining ties in each.
Their intersection is pointed by the first orthant constraint,
and the objective is linear there. It has an optimal vertex.
Tight equations at that vertex have forms

    b_i = 0 or 1,      b_i = b_j,       b_i + b_j = 0 or 2.

In each connected component express every price as a signed
root price plus an even integer along a spanning tree.
Either a pin or a sign-reversing cycle fixes the root, since
otherwise this is not a vertex. In the latter case twice the
root is even. All prices are integral and of absolute value
at most 2n+2 by propagation from a pin or around a simple
cycle and then along a path. Thus one can first solve (1)
with this box, then optimize on the chamber intersection in
the box and take a vertex by successive coordinate fixing.
The extra box pins are integral too. Supporting matchings from
the strict refinements give the linear objective there.

## 2. The level budgets

Use the disjoint union H of the two graphs. Pair the two ports
of each original vertex. The two integer prices add to one,
so one end has price h at least one and its mate has price
1-h. Call h the level of the pair. Let d_j be the maximum
threshold score in H at j, still allowing arbitrary unpaired
exposures. By Section 1,

    sum_{j>=1} d_j = 2U.                                    (2)

In a paired exposure each selected pair contributes exactly
one at its own threshold and zero at all others. Since a
perfect matching exists, all d_j are nonnegative. At most d_j
pairs of level j can be selected. In particular at most 2U
levels require branching. Thresholds with no pair at the
corresponding level may still have positive maxima on unpaired
exposures. Skipping them only lowers the sum used for branching.
The same analysis works with any
integer prices summing to one per pair, replacing 2U by
the computed sum in (2).

## 3. Projecting some ports and keeping all suffixes

Here H is an arbitrary graph with disjoint sets P and L.
Given t>0, we want to expose t distinct ports of P and an
unspecified set Y of L. Assume that for all feasible

    H-X-Y perfectly matchable,   X subset P,   Y subset L,
    |X| congruent to t modulo 2,

we have |X| at most k. This bound must include other sizes
of the same parity. We construct a list of pairs (A,J),
where A is a Cartesian product of t disjoint subsets of P
and J a graph retaining all L. For every ordered t-tuple x
of distinct members of P, with set X, and **every** subset Y of L, we have

    H-X-Y perfectly matchable
      iff for some (A,J), x belongs to A and J-Y is perfectly matchable.    (3)

The number of pairs is at most f(k)(1+log(N+1))^f(k), for
N the graph size. Construction takes f(k) poly(N) time and
each J has linear size up to an additive function of k.

**Free the suffix.** Add a clique K of |V(H)|+2+(t mod 2)
new vertices joined to all vertices of L and to no others.
Call the result F. For X of the given parity, F-X has a
perfect matching exactly when some Y works: match Y into K
and pair the remainder there. Conversely read off Y at the
clique. No other parity can work in F.

Compute d=|P|-def(F-P), where def is order minus twice the
matching number. If any such X works then d is the maximum
possible |X|. Indeed the deficiency gives the upper bound.
Starting with a matching covering all vertices outside P,
augment inside F-P to a maximum there, dropping edges to P
at the two ends of each augmenting path. Discard edges inside
P. This leaves exactly d exposed vertices of P. Reject if
d<t or d>k.

**Keep the clique outside the localization.** Take the
Gallai–Edmonds decomposition of F-P, with factor-critical
D components, their external neighbors A0 and the remaining
part C. Use Q=P union A0 as supplies. The clique vertices
are interchangeable and cannot all be in A0, since every
A0 vertex must match a distinct D component and the clique
is larger than H. Thus they are all in C or in one D component.
In the latter case omit that entire component from the site
list **before** selecting a basis. No remaining site meets L:
its vertices cannot be adjacent to the clique in C or in
another D component.

Write o=1 if a component was omitted and 0 otherwise.
The remaining sites have surplus |Q| minus their number equal
to d+o. Check that their neighbor markers can be saturated by
distinct supplies, a necessary condition since every site
has odd order. Apply [wallgate, Section 6](wallgate.md#6-applying-the-theorem-to-exact-matching)
to this site interface. This uses the arbitrary-site version
of [bladecore](bladecore.md) and [flowblade](flowblade.md),
with just the sites, supplies and incidence edges. It permits
us to retain at most binom(d+o,2) unrestricted sites and
require a single exit at every other site, preserving every
jointly occupied set of supplies. All exterior edges of a
witness, in particular the entire clique behavior, can be
held fixed. Adding the omitted component back only after
selecting a basis on the other sites is important here.

**Boxes with spare positions.** Let b be the number of
retained sites. The one-exit sites are represented by markers.
A matching saturating them leaves

    a = d+o+b

supplies free. Apply [foldspan, Sections 1–2](foldspan.md)
to this bipartite marker assignment. It gives a cover by
Cartesian products of all exposable ordered a-tuples with
first t domains P and remaining domains Q. Every tuple in
each emitted product is exposable. In particular the domains
of one nonempty product are pairwise disjoint. This step
uses the polylogarithmic bound on the number of products.

For a full product use its first t positions as A in (3).
Construct J from H, **without the clique**, by removing the
one-exit sites. Keep Q. Add one shadow q' adjacent to q per
supply q, and a dummy for each of the last a-t positions
adjacent precisely to the shadows of supplies in that domain.

In a matching of J-Y these dummies claim shadows of a tuple
of spare supplies S. Every supply outside S is paired to
its shadow. In particular every deleted supply in Y belongs
to S. Remove the shadow and dummy edges. For any x in A the
tuple (x,S) belongs to the full product, so the one-exit
sites can be restored to consume precisely Q minus X minus S.
All retained original matching edges are compatible, giving
a matching of H-X-Y.

Conversely extend a witness to the clique and localize as
above. The supplies unused by the one-exit sites consist of
X and a spare set S, including Y intersect Q. Take a product
covering (x,S) in any fixed order of S. Remove clique edges
and the one-exit sites. Match the spare shadows to their
dummies and all other shadows to their own supplies. This
gives the required J-Y and proves (3). The residual graph
encodes the tail of the **same** product, even if two products
overlap on their leading domains.

## 4. Processing both colors together

Process pair levels from largest to smallest. In a branch the
current graph G' has as its ports exactly the unprocessed pairs.
Maintain the following invariant: **every** exposure there,
even unpaired, lifts to an exposure in H adding only whole
pairs of higher levels, with the counts specified in the
branch. Initially use H.

Let P be all ports of price h at the current level h.
Put all other remaining ports in L, including mates of P.
The score at threshold h of any exposure is precisely the
number exposed in P: all remaining negative magnitudes are
strictly smaller than h. Previously lifted pairs contribute
zero at this threshold. Consequently the bound k=d_h in
Section 3 is valid for arbitrary suffixes and every size.

Try t between zero and min(d_h,|P|). For zero, simply remove
this level from the port list, leaving its vertices in the
graph. For positive t take each (A,J) of Section 3. For each
leading domain add to J one fresh dummy adjacent to the
**mates** of all ports in that domain. Remove this level
from the port list and recurse.

In any residual matching after deleting a future subset Z,
the new dummies choose the mates of a tuple x in A. Removing
the dummies and their chosen neighbors gives J-Y matched,
where Y consists of Z and the chosen mates. By (3) the
previous graph admits deletion of Z and the t whole pairs
just chosen. This proves the invariant. Conversely for any
feasible deletion of t whole pairs of this level and any
future subset, order their high ports and use (3) to choose
a branch. The mates can be assigned to the dummies. Thus the
recursion loses no solution.

At the end test ordinary perfect matching. Keep one witness
per attainable number of selected pairs. On return recover
the pairs via the dummy assignments, then recompute any
perfect matching after their deletion and the future
deletions in the parent. This is safe by (3). At the root
the selected pairs are the endpoints covered by red edges.
Divide their number by two and read the two matchings.

Only positive-budget levels require actual branching.
Each full product construction costs parameterized polynomial
time, and graphs along a path have size at most f(2U) times
the original size. The total number of branches is at most

    f(2U) (1+log(N+1))^f(2U).

Absorbing the logarithm power once into a parameter function
times N proves the theorem. This is why an arbitrary polynomial
number of products **per level** would be insufficient.

## 5. A more general paired exposure problem

The argument also allows one graph with arbitrary disjoint
pairs of ports and private nonports. Seek exposures that are
unions of pairs, given that one exists. Let V be the maximum
expected number of selected pairs in the relaxation requiring
only equal exposure marginals at the two ends of each pair.
This means maximizing half the expected exposure size.

The same dual assigns prices summing to one per pair, now
in **one** exposure support function. In the signed chamber
there can be comparisons between the two ends of a pair, so
the vertex equations in free prices take the form of signed
equalities with integer offsets, possibly odd. The spanning
tree argument gives half-integral prices of magnitude O(n).
Double them to integer prices summing to two. The total
threshold budget is now 2V.

A selected pair with larger price h contributes +1 at
threshold h and +1 at h-1 when h>1. For h=1 it contributes
+2 at threshold one. Break ties by choosing one high end per
pair. At level h=1 the other end may also score positively,
but the number exposed in P is still at most the score.
Earlier pairs always contribute nonnegatively. Thus (3)
and Section 4 apply with the new budgets. This gives all
attainable pair counts in deterministic f(2V) poly(N) time.
The code below specializes to the two-color theorem.

## 6. Separation and limitations

For even m at least six take m disjoint blue pentagons.
Join every pentagon vertex by blue edges to each member of
a set W of m+2 vertices. Put a red clique on W. Add m further
vertices forming a blue clique and put a parallel red star
on them. Join these further vertices to W by blue edges.
There are no other edges.

Every blue matching in the relaxation must cover the pentagons.
At least m vertices of W are consumed in doing so, leaving
at most two in expectation for red edges in W. The red star
gives at most one more. Both are attainable simultaneously,
so U=2. Yet T consists of W and the further clique, giving
r=m+2. Under just degree constraints use half on the pentagon
cycles and match W internally in red, giving at least
(m+2)/2. All these counts concern a connected graph.

In the other direction U need not be controlled by the true
maximum red count, even after removing dead edges. Recolor
the star construction in [oddspan](oddspan.md). Use m odd
at least five triangles on p_i,l_i,r_i, with only l_i r_i
red. Join a single hub to every p_i and join all peripherals
(l and r vertices) in different triangles, in blue.
A red edge forces the corresponding hub spoke. The maximum
is one, and zero is possible. For the latter, on the spoke
triangle send both peripherals out. On each other triangle
match p to one peripheral. The remaining peripherals can be
paired across triangles. With one red, use it at the spoke
and pair the remaining m-1 free peripherals. These choices
also witness liveness of every edge, since any prescribed
peripheral crossing can be used away from the spoke.

Use one spoke and its red pair at unit value and half of
each triangle edge elsewhere. The blue part is a mixture
choosing one of the two p edges independently at each other
triangle, and the red part is a mixture of subsets of disjoint
edges. This gives U at least (m+1)/2. The missing odd constraints
on **mixed** cycles matter. Neither parameterization gives
unrestricted deterministic polynomial time.

## 7. Reproduction

Run `python colorpoly.py` with NetworkX, SciPy, SymPy and the
neighboring modules. The reference code uses integer cutting
planes via SciPy MILP to suggest prices and verifies the
resulting upper budget by exact weighted matching. Correctness
does not require optimal proposals. Projection now defaults
to [sparebox.py](sparebox.py). Passing `projection=project_width`
uses the signed width-dependent basis in [flowblade.py](flowblade.py)
with cut thinning. The code does not implement the polynomial-time
ellipsoid search or the directed grid algorithm. For a
level with at most d_h+2 candidates the code also uses direct
subsets, forcing selected ports by leaves.

Tests compare the entire suffix relation to direct matching
on small graphs, exercise an unrestricted triangle and
compare spectra and witnesses against vertex recursion.
They also compare proposed prices with a numerical primal LP
using exhaustive lists of matchable vertex sets in each color.
These are finite checks. The proof relies on the earlier
site localization and signed identity results. No coefficient
is inferred from a support matching in a mixed Tutte minor.
There is no proof-assistant verification or priority claim.

