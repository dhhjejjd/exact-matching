# A parameter bound from one layer of upper blossoms

**Theorem.** For Exact Matching, or any loopless undirected
multigraph with nonnegative integer costs, let K be the true
maximum cost of a perfect matching. Given a disjoint tight
upper certificate as in Section 1, the full spectrum and one
witness per cost can be obtained deterministically in

    f(K) poly(input size).

Check existence by ordinary matching first. The charges need
not be equal. There is no condition on how many charged sets
can be crossed several times while using positive internal
edges. The theorem needs no prescribed hubs or prespecified
port types.

[Mixedtree](mixedtree.md) incurred a branching cost for
selecting such sets by name. [Germparity](germparity.md)
handled flat stars with given hubs. Here we produce supplies
in descending order of price. The key additional tool is
a short product cover for the dual of a Rado matroid with
one slot per class and a bounded number of extra coordinates.
It permits a supply discarded at one level to serve as a hub
later without guessing the name of that supply.

The certificate is supplied. We do not claim that every
graph admits one. Positive charges on **nested** sets still
require additional arguments. Even a parameter bound in K
on all graphs would not imply polynomial time for unrestricted
Exact Matching.

## 1. Certificate and conventions

Take disjoint odd sets S of size at least three with integer
charges z_S>0. Complete the partition by singletons of charge
zero. Take integer vertex prices p. Put

    q_S = sum of p on S,       a_S = q_S − z_S,
    d(u) = p_u − z_S           for u in S.

The hypotheses are

* the sum of a over all parts is 2K,
* p_u+p_v ≥ 2w(uv) on internal edges,
* d(u)+d(v) ≥ 2w(uv) on edges between parts,
* in each nonsingleton the tight internal graph is factor-critical:
  deleting any one vertex leaves an internal perfect matching
  consisting of equality edges.

These are directly checkable. See [oddspan, Section 1](oddspan.md#1-odd-cut-certificates)
for the odd-set convention. For a perfect matching M put
e_S=(|M crossing S|−1)/2. Summing gives

    w(M) + sum z_S e_S ≤ K.                                     (1)

In an optimum every charged set is crossed once and all used
inequalities are tight. For a nonsingleton the maximum internal
cost after deleting u is

    m(u) = (q_S−p_u)/2,         d(u) = a_S−2m(u).                 (2)

Indeed the upper bound holds even fractionally and equality
holds integrally. Thus p_u≤q_S. Also q_S≥0 by summing m, and
p_u≥−q_S since every vertex has an internal neighbor. In
particular a negative part with z_S=1 has q_S=0 and no positive
internal edge.

For K=0 use ordinary matching. In what follows discard
edges of cost above K for the actual solution search. Use
the original certificate graph for structural arguments.

## 2. Repricing

Contract every nonsingleton with z_S>K, necessarily crossed
once by (1). On each crossing option add the cost of a
one-exit internal completion at each contracted end. Skip
the option if the complement cannot be covered with that
crossing. Otherwise m(u)≤K by extending a tight completion,
so [foldspan](foldspan.md) applies by the fractional upper
bound (2) and nonnegativity. Keep all cost alternatives
with back pointers. Discard totals above K.

For every remaining nonsingleton with a_S≤0 and some m(u)=0,
retain the set as a **target**. All other remaining vertices
and the contracted markers are ordinary. Define a scalar
price P on ordinary vertices and a level j≥0 on each target.

* Singletons and contracted markers get a_S+K sign(a_S),
  with sign(0)=0.
* In an uncontracted positive part (a_S>0) put
  P_u=p_u+(K−z_S) sign(p_u).
* In uncontracted nonpositive parts lacking a zero m, put
  P_u=p_u.
* For a target put j=−a_S−K sign(a_S). Give each of its
  external ports u effective price −j−2m(u).

Each edge apart from target interiors satisfies the price
sum inequality with right side twice its current cost.
Inside an open positive part, nonnegative sums cannot
decrease. For edges between parts compare with d, deducting
twice any surcharge at the corresponding marker for this
comparison. Each formerly strictly positive end gains at
least K, each zero end stays nonnegative, and each negative
end loses at most K, using (2). In a positive part a positive
p gains exactly K over d. This proves the inequalities.
In particular targets can meet each other only at zero
effective prices and cost zero.

Put

    B = sum of ordinary P − sum of target levels j.

Then B≤2K+6K². Indeed in an original optimum the parts
pair off with nonnegative integer a sums by (2), so the
sum of signs of a is at most 2K. The baseline change
K sign(a) per part thus adds at most 2K². In an open
positive part with optimum internal cost c, the sum of
signs of p is at most 1+2c by the tight matching there.
Its actual increase over a is at most

    z_S + (K−z_S)(1+2c) ≤ K+2Kc.

Summing the extra term costs at most 2K². At most K parts
lack a zero m among the uncontracted nonpositive parts,
since each then costs at least one internally in the
optimum. Each adds at most z_S+K≤2K above baseline.
This proves the estimate.

## 3. Levels and supplies

At every positive integer level i count the surplus

    D_i = # ordinary P≥i − # ordinary P≤−i − # targets with j≥i.

These integers are nonnegative. To see this, in a solution
replace each negative target by a single demand of price
−j, charging any extra contacts separately. Each demand
of magnitude at least i must be met by a distinct ordinary
supply of price at least i. Thus D_i counts exactly the
supplies above this threshold left over after covering
ordinary negatives of magnitude at least i and one contact
for each target at or above i. Moreover sum D_i=B. Equivalently
the total of price sums on external and ordinary edges,
using **−j** at each target contact, plus the sum of
j times (number of contacts minus one) per target, equals B.
All terms are nonnegative. In particular:

* At most B edges have strictly positive sum at these prices.
  Every nonzero cost on these edges and every target hit
  with m>0 requires such an edge.
* At most B extra contacts in total occur beyond one per
  positive-level target.
* The possible magnitudes on strict edges belong to a
  bounded list. For a positive end of magnitude i on a
  strict edge, D_i>0. For a negative end of magnitude j
  there, D_(j+1)>0. These statements follow by counting
  the same surplus one threshold at a time. Zero is included
  separately. Extra contacts at positive level j require
  D_j>0. Compute the lists by sorting breakpoints, without
  looping up to a binary price.

Here a strict edge means positive sum at the displayed
ordinary and −j prices, even if its cost is zero.

Process distinct positive magnitudes from high to low.
Guess the bounded list of strict edges by their **roles**
only: endpoint levels and signs, cost, ordinary or target
end and the type of target port described below. At the
higher positive end reserve an unused supply. An edge between
equal positive prices uses two such reservations at once.
An edge sent to a later level becomes a named supply with
a list of possible neighbors. In detail:

1. At level i use all vertices P=i as real supplies. Every
   ordinary vertex P=−i is a unit demand. The targets of
   level i will be treated in Sections 4–7. Non-strict
   options from real supplies to demands here have zero cost.
   A reservation received from a higher level for an ordinary
   negative vertex or a maximal-price target port is another
   supply with just its prescribed options. Higher reservations
   for other target ports are the separate T,L supplies below.
2. Reservations received for a **positive** end here require
   unused real supplies in their specified domains. Outgoing
   strict edges also need unused real supplies. Project the
   entire ordered tuple of unused supplies into products of
   disjoint domains as in Sections 6–7. Restrict them to real
   supplies and intersect the incoming requirements. For a
   same-level positive pair choose an actual edge between
   its domains at the prescribed cost. For each outgoing
   position pass down all neighbors of its domain at the
   prescribed cost and role, storing a realizing edge for
   each. Any later choices are simultaneously valid by the
   product property. Retain all branches.
3. At zero use ordinary zero-price vertices and the exterior
   graph on zero-level targets. Include the incoming supplies
   with their lists. The non-strict edges have cost zero.
   Solve the whole remainder by Section 5. All strict costs
   were recorded once, so only internal target costs remain.

When neither strict incidences nor extra target contacts
are possible at a positive level, just use bipartite matching
on supplies and one demand per ordinary negative vertex or
target. In the latter case only m=0 ports can be used and
any such singleton completion costs zero. Thus only boundedly
many levels need branching. Infeasible guesses are rejected.
The remaining sections justify the local operations, including
the required projections.

## 4. Target plans at a fixed level

When q_S=0, all p and all internal costs vanish. The target
is factor-critical and must have positive level j=z_S+K.
Defer it to Section 7. For every other target put
q=q_S=z_S+a_S, so 0<q≤K. Partition its vertices into

    U with p=q,        V with p=−q,        W with −q<p<q.

Exactly U has m=0. Call these maximal-price ports.
Inside, V sees only U and at cost zero. A tight matching
exposing a given u in U
costs zero. It pairs all other U with V and matches W
internally in opposite-price pairs. Consequently |U|=|V|+1,
the U–V graph can leave any prescribed U free, and W has a
fixed zero-cost perfect matching F. Its prices sum to zero.
Every internal perfect matching of W costs zero.

For reservations to these targets from higher levels the
role specifies U, V or W. Only the V and W contacts, necessarily strict,
enter the following plan calculation. Partition them into
nonempty groups, one per target receiving any such contacts,
distinguishing supplies T going to V and L going to W.
Separate these intended targets by binary projections of
their names and guess their distinct labels. Thus the candidate
pools may be made disjoint. No target without a T or L hit
needs an internal plan: W is matched at zero, V uses all
but one U, and parity precludes using the last U against W.
The same default behavior is allowed at nonpaying candidates.

For a group write t=|T|. Assignment of V to T and U leaves
exactly t+1 vertices of U for the following roles:

* x exterior exits at U, including any higher supplies to U,
* two ends per U–U edge within this target,
* one end per U–W edge.

Here ordinary exterior edges exclude internal U–U edges,
even of cost zero. Guess the counts. Make a short list of
plans covering all possible exterior exit sets at the desired
internal cost as follows.

Use the projected cut profiles of [germparity, Section 2](germparity.md#2-a-symbolic-representation)
for the t+1 free U positions with sources T and one exposed U.
Guess the profiles of all **nonexterior** roles. Require the
profiles to be distinct (automatic for a passing tuple when
t+1≥2). Try one U–U edge for each required pair of profiles
and cost. For the U–W roles add one dummy per role to W,
with options to W through edges from that U profile at their
actual costs. Keep the chosen U name on each option. Add L
with its options to W at cost zero.

Find a witness for each attainable cost in this auxiliary
graph by foldspan. Indeed, retain prices on W and assign q
to every dummy and supply in L. Every edge inequality holds,
so even the fractional maximum is at most q times the number
of added vertices divided by two. Reject infeasible graphs.
Only costs through K need be retained. Keep one witness per
cost and use its actual U names. Disjoint profiles guarantee
no collisions. Filter plans by ordinary assignment feasibility
for some x exits. For any original solution a mask preserves
the simultaneous projected cut tests on all t+1 names,
including the actual exterior exits. Replacements within
the same profiles preserve those tests, which imply true
linkability. Hence one witness per cost suffices here.
Use a common guessed list index per group, omitting candidates
without that entry, as in germparity.

### Split only after finding a witness

Compare this matching on W and the added vertices with F.
The components on W alone have cost zero, since each can
be used with the rest of F. The remaining components are
vertex-disjoint alternating paths pairing the added vertices.
Each path can be activated separately by replacing its F
edges. Translate a dummy back to its chosen U vertex. Include
the chosen direct U–U edges as additional paths. The result
is a collection of three kinds of duties:

* a pair of U vertices,
* a single U vertex and a specified supply of L,
* two specified supplies of L.

Retain the individual path costs. Refine the group type by
this **observed** pairing of role indices and by the costs,
with a fixed orientation for each pair of U vertices. There
are only parameter-boundedly many types. We never ask a
disjoint paths algorithm to realize a prescribed pairing.
Every subset of duties in one candidate is simultaneously
valid there, using F off its chosen paths. Thus splitting
duties between candidates keeps exactly the recorded total.

## 5. Parities at zero and transversals above zero

Write r for the number of U-pair duties and l for the single-U
duties. Thus

    2r + l + x = t+1.

Use the normalized generic V-by-U matrix A and V-by-T matrix D
of germparity. Choose any u0 in U, even a duty endpoint.
Write M for A without u0. Put

    y = M^(-1) A[:,u0],           R = M^(-1) D,
    h_u = e_u^T / y[u]  (u≠u0),   h_u0 = 0,
    z_u = h_u R,                  G[j,:] = z_p − z_q

for pair duty j with endpoints p,q (here q denotes a vertex).
The y entries are nonzero by singleton feasibility. For any
feasible plan the rows (1,z_u) on the t+1 roles are independent
by the complementary assignment minor. Hence rank G=r.
Moreover

    (h_p−h_q) M^(-1) A

is supported on p and q with nonzero entries at both. This
includes u0 in either position, since h_u y=1 for u≠u0.
The same row combination on D gives G[j,:].

Use exactly the common-branch construction and symbolic
linear matroid parity algorithm of [germparity, Sections 3–6](germparity.md#3-why-long-parity-searches-need-few-observations),
using the search order of [Hamada and Iwata, v2](https://arxiv.org/html/2610.03030v2#S4).
For clarity, G uses only the pair duties. Zero endpoint rows
at u0 are constants and need no denominator. Empty matrices
are allowed. Subdivide each pool by the bounded initial slice
type and guess one subtype. The common branch makes G identical
throughout the pool while retaining every individual generic
assignment minor. This is essential for completeness.

Unpooled targets with q>0 are represented by one private
unit per target with all its U ports parallel to that unit.
A U port at candidate i is represented by its private slot
unit plus z_u modulo the common row span of G. Different groups
have disjoint shared coordinates, of total dimension at most
the number of supplies. Each other ordinary vertex has a
private unit. For ordinary edges offer the two endpoint
columns as a parity pair at level zero. For each pair duty
offer a fresh
duty unit paired with the p port of any candidate. For a
single duty offer a fresh unit paired with its one U port.
At a positive level, interpret each exterior assignment
or duty pair as a supply choosing the other column. This is
a linear independent transversal: use one coordinate for
each ordinary negative demand, one slot per target, and
the shared tails. A duty unit becomes a mandatory supply.
A real supply or an incoming reservation for U or for an
ordinary negative vertex chooses a neighboring demand vector.
Seek a basis with only the prescribed real spares unused.
Section 7 incorporates the deferred factor-critical sets.

Each single duty already reserves its corresponding L supply.
Activate each L–L duty in any candidate of the pool. No L
supplies or T supplies remain as ordinary vertices.

To check either construction, the complementary determinant
on unselected U columns and all T has the V rows from all
candidates, sharing T, and the common rows G on T. Selection
of a single duty removes its U just like a selected exterior
edge. For each pair duty subtract the displayed combination
at its chosen payer from its common row. The T entries vanish
and p is already removed, forcing q present. Expand on all
these q positions. Only now use the nonsingular remainder to
recover a support matching, which may redistribute T. Restore
all paid paths. Conversely pay all duties at the intended
candidate. Each other candidate has just a singleton exit,
so expansion gives its singleton minor and the intended
candidate's feasible assignment minor, all nonzero on the
common branch. This works with zero or one exterior exit
as well as with many exits. In particular the number
of selected U ports in a pool is the number of candidates
plus t−r, of which r+l pay duties. Hence its total number
of exterior exits is independent of how duties split.
There is no assumption that
a specialized determinant with a support matching is nonzero.



## 6. Short products for a dual Rado matroid

Here is the projection needed at the positive levels. Let Q
be supplies with options of the form e_i+v in m slot and k
tail coordinates, one slot unit and an arbitrary tail per
option. Write r=|Q|−m−k. Suppose we can test independence
of bounded tuples of tail differences, as supplied here by
[germparity, Sections 4–6](germparity.md#4-a-common-field-for-all-searches).
We want all ordered r-tuples X of supplies whose deletion
permits a full independent assignment on the remainder.
We give an exact cover by disjoint-domain products with
f(r+k)(1+log N)^f(r+k) terms and parameter times polynomial
work. Negative r is impossible. We can also test partial
deletions of size ≤r for extendibility.

For A contained in Q put

    b(A) = |A| − number of slots losing every option on deleting A,
    W(A) = span of tail differences of options in the same
           slot still offered by Q minus A.

Include differences within a single supply as well. The rank
of the remaining options is the number of surviving slots
plus dim W(A), by subtracting one representative per slot.
By [Rado's theorem](https://www.ee.iitb.ac.in/~hn/matroids_evolving_notes/matroidmar3009.pdf#page=44)
or the matroid intersection min-max formula, a full basis
is assignable after deleting X exactly when

    b(A) + dim W(A) ≥ |X|+k       for every A containing X.       (4)

Indeed the maximum size is the minimum of remaining option
rank on Q minus A plus |A minus X|. For partial deletions
the surplus may be left unused. A witnessing assignment
uses ordinary matroid intersection on option copies, with
the supply partition and linear independence. All requisite
rank tests use only k-dimensional difference bases.
First reject if the original slots alone cannot be covered
by distinct supplies.

The function b is submodular, since loss of a given slot
is the indicator of containing its whole supply neighborhood.
Define

    β(F) = min b(A) over A containing F.

This is the rank of F in the dual ordinary transversal matroid
of the slots without tails, by the same formula with k=0.
It is computed by ordinary matching. There is a largest
minimizer A0 by submodularity. It consists exactly of supplies
u with β(F union {u})=β(F).

### A bounded tree independent of X

Start with F empty. At each node use its largest minimizer A0
and record the test

    β(F union X) + dim W(A0) ≥ |X|+k.                           (5)

Choose a basis of W(A0) of actual differences. For each
of their at most 2k endpoint supplies u create a child
with u added to F. Stop when β(F) reaches r+k, or when
there are no children. Every child raises β strictly
by the choice of the largest minimizer, since u lies outside A0.

If (5) fails, take a minimizer for F union X and join it
with A0. Its b value remains minimal by submodularity,
since the intersection still contains F. Its difference
space is contained in W(A0). Thus (4) fails. Conversely
let A* witness failure of (4). While F is contained in A*,
either W(A*) contains W(A0), in which case (5) fails,
or some chosen basis difference is missing from W(A*).
At least one of its endpoint supplies belongs to A*.
Follow that child. The stopping rank cannot intervene,
since β(F)≤b(A*)<|X|+k≤r+k. Thus the tree of bounded
size tests exactly the full condition.

### Encoding the tests

For r+k=0 just test the empty tuple directly. Otherwise
match the ordinary slots to distinct supplies and use the
r+k leftovers as sources of the alternating assignment
digraph of [sparebox, Section 2](sparebox.md#2-covering-the-entire-spare-set).
Independence in β is linkage to the indicated supplies.
Use the short cut lists and bit masks of its Section 1.
For each rank in (5) take the maximum size of a passing
subtuple of the concatenation of the fixed F and X.
This never overestimates rank, since projection cannot
increase separator union size. One common mask preserves
all tests on any bounded collection of queried terminals
and all fixed F names in the tree. The number of positions
to separate, including their lists of cuts, is bounded
in r+k for a single tuple. This also works for any
parameter-bounded number of tuples tested together.

Enumerate profiles and retain only patterns passing (5)
at every node. For repeated positions interpret the right
side using tuple length. Repetitions cannot pass: already
at the root β(X) is at most the number of distinct names
and dim W(A0)≤k. Thus passing profiles give disjoint
domains, since every substitution passes. Restricting a
position to any desired list is harmless. This proves
the projection claim. No large symbolic minors are computed.

## 7. Factor-critical targets in the same projection

At positive level i let the q=0 targets be the plain targets.
Their ports all have m=0, and their internal cost is always
zero. They may still receive many contacts. Include a unit
slot for each such target in Section 6 with options for all
eligible supplies. Such a slot is called its marker.
Duty supplies have no options at plain targets.

To test additional contacts, give each plain port a new
unit slot reachable from its eligible supplies and from a
private shadow supply which has no other option. Deleting
the shadow forces an actual contact. This does not alter r.
If desired one may duplicate port names across targets to
keep them distinct, keeping a single shadow per actual
vertex. All supplies, including duties, are subject to
the same one-use restriction.

Guess profiles of a spare tuple X of real supplies for
the strict edges using this level's
positive ends, including positive ends already promised to
higher levels. Also propose odd sets H_i of at least three
distinct ports at distinct active plain targets, internally
exposable there. Require

    |X| + sum (|H_i|−1) = r.

Thus r is bounded by the strict incidences and extra
contacts. Reject guesses beyond these budgets. For every
simultaneous omission of one port from each H_i require
the Section 6 test on X with the shadows of all other
proposed ports appended. These are full deletion tests.
After each such deletion the number of supplies equals
the ambient dimension. Every surviving shadow therefore
has to take its own slot. A true solution passes by assigning
the omitted contacts to the markers. The preceding necessity
uses the intended
one-payer assignments at the other targets.

For sufficiency fix X. Ignore all plain markers and shadow
gadgets temporarily. On the remaining supplies Q minus X
(without shadows), the subsets independently assignable
to the remaining vectors form a Rado matroid. Equivalently
give each supply the generic linear combination of its
options with separate independent coefficients: expansion
of minors gives this assertion since distinct choices
have distinct monomials. The full deletion tests guarantee
its rank is the remaining ambient dimension. The supplies
available for the plain targets must form a basis of its
dual. Each omission test supplies just such a basis, with
the specified ordinary contacts and one arbitrary contact
per target.

Now apply the matroid version of the grouped Hall argument
in [sparebox, Section 4](sparebox.md#a-sufficient-condition-for-varying-supplies),
based on [fermionoid, cut-covers, a132240](https://github.com/fermionoid/deterministic-exact-matching/blob/a132240afc67a787dbfc060a083f95cf2a95f1c7/research/cut-covers.md).
The ordinary slots are H_i, and a wildcard port v may
replace one member without destroying internal feasibility:
compare a matching exposing H_i to one exposing just v
and switch the alternating path from v, or retain v if
already present. Fix one replacement location per v.
Inactive targets have just their unrestricted marker.
The cited sufficiency result gives a basis assignment
with at most one replacement per active target. To recover
it enumerate the allowed replacement location per active
target, turn all actual slots into unit demands with these
options, and solve together with the other vectors by
matroid intersection. The ordinary positions at a target
are distinct and the added alternatives outside H_i can
appear only at the chosen location. This supplies genuine
local matchings.

Finally these tests can be turned into products **without
guessing the target names**. Guess all shadow and spare
profiles with one common mask for all omissions. Check
that distinct active targets can supply the proposed
profile groups by bipartite matching. At a candidate target
add one dummy per profile adjacent to the corresponding
actual ports and test internal matching. This chooses
distinct actual ports. Every passing profile pattern works
for every spare tuple in its product by the simultaneous
tests and sufficiency just proved. Conversely one mask
separates all names in the cut lists of a true solution
and of the bounded test tree. This proves completeness.

## 8. Complexity and checks

At positive levels the total tail dimension is at most
the number of strict contacts. The number of unused supplies
requested plus all extra contacts at plain targets is O(B).
At level zero the parity search of germparity uses only
bounded observations per query. All weights to guess are
bounded by K. Each level that branches is on the bounded
threshold list of Section 3. Thus list, projection and
branching bounds multiply to f(K)(1+log N)^f(K), absorbed
into a parameter factor times N. All other work has absolute
polynomial exponent. Reversing the constructions recovers
the witnesses.

[pricecore.py](pricecore.py) checks the Rado projection
against direct independent assignments, the simultaneous
omission rule with factor-critical targets, and the price
and path identities on small instances. It uses exhaustive
subroutines in place of the parameterized algorithms.
These are finite checks. There is no proof-assistant
formalization or full implementation of the solver.
