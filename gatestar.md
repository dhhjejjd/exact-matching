# Matching by the span after imposing the triangle inequalities

Let G be a loopless undirected multigraph with binary integer costs w.
Let P3 consist of nonnegative edge vectors of degree one at every
vertex, with

    x(E(T)) <= 1

on every triple T. Parallel copies count separately. Put

    D3 = max_{P3} w(x) - min_{P3} w(x).

First reject graphs with no perfect matching by ordinary matching.

**Theorem.** All attainable perfect matching totals and one witness
per total can be computed deterministically in f(2D3) poly(input size)
time. No dual, ordering of triangles or intersection restriction is
part of the input.

This replaces the fractional parameter of [foldspan](foldspan.md)
by a potentially much smaller one. In particular on the forced stars
of [oddspan, Section 6](oddspan.md#6-a-forced-star-even-on-bricks)
with m sites and k hubs, D3=k while the unconstrained fractional
span is (m+k)/2. The construction below uses **one** ordinary
fractional-span instance there, without listing the binom(m,k)
exception sets. It applies also to overlapping lower and upper
triangle systems where such a direct single replacement is unavailable.

The key step is to distinguish a triple whose internal matching
is empty from one using an internal edge. There can be few expensive
decisions, but there can be arbitrarily many free decisions. The
replacements must preserve all the free ones simultaneously. We
work with actual matching support and costs throughout. No
specialization of a signed determinant is used.

## 1. Getting integral charges

For each sign s=+1,-1 minimize s w over P3 by rational linear
programming. The size is polynomial. Triples with a missing
pair are redundant since their edges share a vertex. An optimal
dual consists of vertex prices u and nonnegative triple charges a:

    u_i + u_j <= s w_e + sum_{T containing i,j} a_T     (e=ij),
    objective = sum u - sum a.

We can make the positive triples pair-disjoint for this one sign.
For abc,abd with both charges positive, subtract the lesser charge
r from both and from u_a,u_b. Feasibility holds even on ab, and
the objective is unchanged. Repeat until done.

Reoptimize with charges only on the surviving triples, for example
in a sufficiently large integral box containing an optimum. Such
a box of polynomial bit size follows from the determinant bound
for rational linear systems, or use the preceding solution to
choose its radius. Take an optimal vertex. Each charge away from
the bounds occurs on some tight edge or it could move. Eliminate
it using that edge. Other tight equations in the same triple give
differences of vertex prices with integer right sides since any two
distinct pairs there meet. Other equations are sums of two prices
or integer pins, including for box-fixed charges. Thus in each
connected system every price is a signed root plus an integer.
Uniqueness forces a pin or an equation fixing twice the root.
Prices and charges are half-integral.

Double the costs to W=2w and double the charges, now called A_s.
The proof from here works with **any** supplied nonnegative integer
triple charges, even with arbitrary overlaps within one sign.
Use the assignment double cover of [foldspan, Section 5](foldspan.md#5-obtaining-the-certificate)
to find doubled vertex prices p_s for the adjusted costs

    c_s(e) = s W_e + sum_{T containing e} A_s(T),
    d_s(e) = 2 c_s(e) - p_s(i) - p_s(j) >= 0.

The sum of p_s is twice the minimum adjusted cost on the degree
relaxation alone. For the optimal charges this recovers the dual
value since the fixed-charge prices can only improve and the
triangle LP is an upper bound on the dual objective. Define

    b_s = sum_v p_s(v) - 2 sum_T A_s(T),       B = -b_+ - b_-.

Then b_s is four times the minimum of s w on P3, so B=4D3.
For arbitrary supplied charges we instead get a bound in B.
In every perfect matching M we have

    2 s W(M) - b_s
        = sum_{e in M} d_s(e)
          + 2 sum_T A_s(T) (1-|M intersect E(T)|).             (1)

The two nonnegative right sides add to B. Call a triple active
if either charge is positive. At most B active triples can be
unsatisfied, meaning that no internal edge is used.

## 2. Blocks and the replacement criterion

Join two distinct active triples when they share a pair of vertices,
even if that pair is absent in G. Call a connected component a
block. Give it all edges internal to any of its triples. Blocks
have disjoint edge sets, though their vertices may overlap.
Other edges remain unchanged.

For a local matching let U be the set of original vertices it
occupies and q its W cost. Its two local slacks are

    L_s(U,q) = 2 s q - sum_{v in U} p_s(v) + 2 sum_{T in block} A_s(T).

They are nonnegative by the local version of (1). A matching is
free if both vanish. It satisfies every active triple in its
block. All free matchings on the same U have the same cost.
The number of blocks using a nonfree matching is at most B.

A replacement uses private vertices and may occupy original
vertices, called terminals. It must lift every integral choice
covering its private vertices to a local matching with the same
occupied terminals and cost. For fractional choices covering
the private vertices and using at most unit mass at each terminal,
require L_s>=0 with the incidence vector in place of the indicator
of U. This holds in particular for a convex mixture of allowed
local matchings. It also holds for fractional projections with
nonnegative original edge masses, terminal degrees at most one
and every active triple mass at most one, by (1) locally.

When all replacements satisfy this test, adding the inequalities
and ordinary edge slacks gives 2 s W(x)>=b_s on the entire new
degree relaxation. Its fractional span is at most B/2. Thus the
algorithm of [foldspan](foldspan.md) can solve each resulting
graph. The integral lifts are compatible because terminal
occupancies are unchanged. We need the union of the branches
to cover each original matching up to its cost.

## 3. A selector and the small blocks

A selector implements alternatives (U,q) whose distinct terminal
masks differ pairwise in two positions, provided there are at
most three distinct masks. They have a common Hamming neighbor R.
For one mask flip any position, for two flip one of their differences,
and for three take the coordinatewise majority. For each v in R
put a private vertex p_v adjacent to v by a zero-cost edge. Add
a private selector z. Each alternative toggles one vertex v of R
(adding it if absent). Join z to p_v if v is in R, or directly to
v otherwise, at cost q. The choice at z determines the occupancy
and cost. Even fractionally the incident weights at z give exactly
a mixture of the alternatives. No alternatives means reject that
branch.

### One triple

An internal matching uses either one edge or none. One mode
requires a nonempty choice, implemented by the selector on all
internal edges, allowing parallel costs. This preserves every
free choice.

The other mode must also permit the empty matching. If no free
edge exists just allow the empty matching. Otherwise choose a
free pivot ab, write c for the third vertex and use R={a,b,c}.
Keep all choices on the other pairs and only copies of pivot cost
on ab. Add a **bypass** p_a p_b of cost minus the pivot cost.
Integrally the bypass forces z to use p_c, so the two costs cancel
and all three terminals are free. Without it the original edge is
used. The first mode is unnecessary if this mode covers everything.

For the fractional test write y for the distribution on the edges
at z and t for the bypass mass. Both the occupancy vector and cost
are those of the y mixture **minus t times the pivot's vector and
cost**. Thus the slack is

    sum_e y_e L_s(e) - t L_s(pivot) + 2 t A_s(T) >= 0.

The middle term vanishes. We do not assume the mass on the pivot
is at least t. This qualification matters because the construction
need not project to nonnegative original edge masses.

### Two triples abc,abd

The only free masks possible are ab and abcd. For an empty choice
retain the actual copies of ab and the two sides of one free
four-vertex realization if one exists. This is a bipartite
subgraph, so all fractional local choices are mixtures of
matchings. A different free realization on the same mask can
be replaced at equal cost.

For any nonempty choice use a selector containing all realizations
on masks ab and abcd, plus one of ac,ad,bc,bd. Try each of the
four possibilities, ignoring absent options. The three masks
differ pairwise in two positions. An edge cd, if present, is not
owned by this block.

### Three or four triples on four vertices

Here a free matching must cover all four vertices. Fix one free
pairing if available, otherwise any formal pairing of the four
vertices. Keep its pairs together with those of one more pairing,
trying all three for the latter. Keep all actual copies and no
missing edges. Any matching extends to a formal pairing, and the
union of two pairings is bipartite. This proves both tests.

In each small block every mode preserves all free decisions up
to cost, and any requested decision is available in some mode.

## 4. Many overlapping triples

First ignore parallel copies. A simultaneous tight pattern on a
connected family is a matching of pairs in its triples using
exactly one pair in every triple. Pair choices propagate. For
adjacent triples abc,abd, if ab is used then both are determined.
Otherwise use of ac forces bd and use of bc forces ad. Therefore
the first triangle has at most three choices and all others are
then forced. Traverse a spanning tree and check consistency,
including the case when a previously chosen pair already satisfies
the next triple.

Two distinct patterns differ in every triangle. Their symmetric
difference is a single alternating path or cycle. Indeed in each
triangle the two different chosen pairs meet, so they are in the
same component. At adjacent triangles these components meet
through the shared pair if one pattern uses it. If neither uses
it the four chosen edges form an alternating four-cycle. Connectivity
proves the claim. Thus their occupied masks are identical or
differ in two positions.

On at least five vertices there are at most **two** patterns.
Otherwise each triangle takes all three choices. Start with
abc,abd. Two patterns already pair all four vertices, using
ac,bd and ad,bc. To introduce a fifth vertex along a connected
traversal one must share a pair among the old four. At least
one of these two full patterns does not contain that pair and
has both ends occupied, impossible.

For every block on at least five vertices we now select a pair
to avoid in each triple. Replace the clique of triples containing
any fixed pair by a path in any order. Doing this for each pair
leaves a connected graph of maximum degree six. Around each
triple T grow a connected family starting with T until it uses
five vertices. At most five triples suffice since only four fit
on four vertices. Find a pair in T used by none of the at most
two local tight patterns. Call it the avoided pair for T.

In any matching that uses the avoided pair, some triple in that
local family must be unsatisfied. Each unsatisfied triple can
witness this for at most

    1 + 6 + 30 + 150 + 750 = 937

centers by the radius-four ball bound. Thus over the whole
instance at most 937B triples use their avoided pair.

Give each large-block triple a mark bit. For an intended matching
we only need to prescribe the following bits:

* Mark triples using their avoided pair.
* Leave all unsatisfied triples unmarked.

Delete the avoided pair, including all copies, at each unmarked
triple. For every connected component of the marked triples
using the **original** shared-pair adjacency, require a simultaneous
tight pattern. Assign the surviving edges of its triples to that
component. These assignments are disjoint between components.
Use one selector for its patterns and costs. The mask condition
was proved above. Missing pairs invalidate any pattern using them.

Parallel choices on a pattern need no exponential expansion.
Keep one lift per sum of d_+ up to B by ordinary addition along
the pattern. With mask and pattern fixed this sum determines the
cost. No desired matching is lost by (1). Retain all surviving
edges outside the marked components as ordinary edges.

For the intended matching all deletions are harmless and every
marked triple is satisfied. Conversely fractional selectors
project to mixtures on their components. Every marked triple
has mass one. Each unmarked triple has lost one entire pair and
its other pairs share a vertex, hence its mass is at most one,
even if some surviving edges are supplied by selectors. This
establishes the fractional test in Section 2.

## 5. Deterministic branching

There is one switch per small block needing a choice and one
per large-block triple. Each has at most five settings. At most
1000B prescribed settings suffice for any witness by Sections
3–4. Use the binary projection argument of
[foldspan, Section 1](foldspan.md#1-a-product-cover-for-a-strict-gammoid).
On n switch names try all projections to at most 1000B bits
and every map from projected names to five settings, reducing
modulo the local number of settings. For any 1000B names one
can separate them by adding a distinguishing bit until no collision
remains. The number of trials is bounded by a function of B times
(1+log(n+1))^O(B+1), absorbed into f(B) poly(n). With B=0 just
use any defaults.

The surviving graphs have size polynomial in the input times
a function of B. Every output lifts and every original cost is
represented somewhere. This proves the theorem. The forced
stars have the lower triangle charges and zero upper charges
by (1) of [oddspan, Section 6](oddspan.md#6-a-forced-star-even-on-bricks).
A nonspoke triangle can use either of its p-to-periphery edges
both in a minimum and in a maximum. Hence those edges are free
pivots by (1) here. No parallel cost conflicts occur, and the
bypass mode suffices simultaneously at all sites.

## 6. Scope and a five-cycle obstruction

On the general graph with only the degree equations relaxed,
replacing every edge by a path of length three preserves both
integer and fractional totals if the old weight is on the first
edge and the others cost zero. The three variables are x,1-x,x.
The result has no triangles. Applied to the forced stars this
shows that D3 can still be arbitrarily large at fixed integer
span. Suppressing simple subdivisions would undo this particular
example.

There is also a local obstruction to repeating the bypass idea
unchanged for five-cycles. Suppose an ordinary graph gadget has
five distinct terminals labeled cyclically 0 through 4. Deleting
terminals models choosing exits. Require all five singleton
deletions and the deletion 012 to leave perfect matchings, and
forbid every deletion triple whose complementary pair in the
five-cycle is a nonedge. Then the undeleted gadget necessarily
admits a fractional perfect matching.

Otherwise by Hall's theorem on the bipartite double cover there
is an independent set U with |U|>|N(U)|. Indeed from a deficient
set X take U=X minus N(X), whose neighbors lie in N(X) minus X.
The singleton matchings force every terminal into U and the
deficit to be one. Write Q=N(U). In a matching after deleting
012 the surviving U vertices use all but two vertices of Q.
Freeze the edges not meeting U, and put Q' equal to the used
neighbors. Sets of three vertices of U exposable by assignments
saturating Q' are bases of a rank-three dual transversal matroid.
Every such terminal basis gives a valid deletion with the frozen
edges. Each terminal is a nonloop by taking its singleton
matching and dropping the assignments to the two omitted neighbors.

Relative to basis 012, vertex 3 can replace only 0 and vertex
4 only 2 by the cycle condition. Thus 3 is parallel to 0 and 4
to 2, by their fundamental circuits. This forces basis 314,
leaving the nonedge 02. The contradiction concerns gadgets
excluding internal fractional matchings altogether. It leaves
open priced gadgets and representations that split the singleton
choices between branches.

## 7. Implementation

Run `python gatestar.py` next to [foldspan.py](foldspan.py) and
[oddspan.py](oddspan.py), with NetworkX, SciPy and SymPy.
`triangle_spectrum(n,E)` takes indexed triples (u,v,w) on vertices
0 through n-1. It returns one tuple of original edge indices per
total. `solve` also accepts arbitrary integer charge dictionaries
on the original cost scale. Without them that lower-level interface
tries the blossom adapter of oddspan and drops larger shores.

For the main routine floating-point LP output is only a proposal.
We check a doubled primal point for nonnegativity, degree two
and triangle masses at most two, and compare its objective exactly
to the integral assignment bound from the proposed charges.
Equality certifies optimality. Half-integral primal optima suffice:
at a vertex, two tight triples sharing ab have dependent equalities
on the positive support. Their two excesses sum to the mass of
edges from a,b to the exterior of the four vertices, which is
zero there. Drop one equality and repeat. The remaining tight
triples are pair-disjoint. Replace each by its mandatory selector
on its positive pairs, with original masses on the selector edges.
Private connector masses are then fixed. On the positive support
the degree equations together with these tight equalities have
a unique solution, so the lifted point is a vertex of the degree
relaxation. Such vertices are half-integral, by the usual unit
edge and odd half-cycle description.

An exact rational simplex fallback uses a known perfect matching
to start, removes dependent rows and uses Bland pivots. It can
also be requested directly with `exact=True`. This reference
LP backend does not claim polynomial worst-case time. The theorem
uses polynomial-time rational LP. Small final graphs can use
the complement-tested subset routine of oddspan.

The tests compare against direct enumeration on small graphs,
including signed and parallel edges, explicit intersecting charges,
a four-vertex component within a larger family, and large binary
costs. They also check three forced stars against their proved
intervals and test that only one branch is used there. These
are finite checks, without proof-assistant formalization. A
uniform deterministic polynomial algorithm for general Exact
Matching remains open here.

