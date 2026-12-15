# Reducing the true maximum parameter to neutral sites

Let K be the maximum cost of a perfect matching in a loopless
undirected multigraph with nonnegative integer edge costs.
The problem considered here asks for **all** attainable costs
and a witness per cost. First check existence by ordinary
matching. In Exact Matching the costs are zero and one.

**Reduction.** For a deterministic f(K) poly(N) algorithm on
general graphs, it suffices to solve the neutral-site problem
below in parameterized time. Conversely that problem has
bounded true maximum in its parameters. Here N is input size,
and the functions of parameters may change between bounds.

**Consequence.** There is a deterministic f(K) poly(N)
algorithm given a tight upper blossom forest in which every
locally mixed nonsingleton of aggregate price zero is a leaf among
the charged sets. The same bound holds for the expansions
specified in Section 7. There is no depth or branching
restriction on the other prices. For example a negative
aggregate price is allowed above arbitrarily many mixed
children of either sign.

This extends [pricecore](pricecore.md) beyond disjoint cuts.
The key is an assignment argument at **positive levels**.
It uses actual matchings inside a candidate and can transfer
one incoming edge to another candidate. It needs no product
theorem for arbitrary skew matrices. At zero the remaining
exterior is an arbitrary graph, so the argument would need
an additional step. We have neither an algorithm here for
arbitrary neutral sites nor a deterministic polynomial
algorithm for unrestricted Exact Matching.

## 1. Upper prices and the remaining problem

Use the original nesting of a maximum-weight blossom dual.
Do not complement the sets to reroot them. The leaves are
vertices with integer prices p. The nonsingleton nodes S
below the root are odd with positive integer charges z_S.
The root represents the whole graph. Write

    a_vertex = p_vertex,
    q_S = sum of a over the children,        a_S = q_S − z_S,
    q_root = 2K.

For an incidence at u in S define d_S(u) to be p_u minus
the charges from u up to and including S, or just p_u for
a singleton. For an edge between children C,D of its lowest
common ancestor the inequality is

    d_C(u) + d_D(v) = 2w(uv) + 2σ(uv),        σ(uv) ≥ 0.          (1)

In each charged node the tight edges between children,
contracting the children, give a factor-critical graph.

These are the usual critical blossom data. For background
see [Sankowski on critical duals](https://drops.dagstuhl.de/storage/00lipics/lipics-vol107-icalp2018/LIPIcs.ICALP.2018.97/LIPIcs.ICALP.2018.97.pdf)
and the [integer weighted matching implementation](https://networkx.org/documentation/stable/_modules/networkx/algorithms/matching.html).
More explicitly one can retain the primal-dual algorithm's
final blossoms before discarding the data, using maximum
cardinality first. With doubled vertex duals y and internal
odd-set duals z the inequality is y_u+y_v+2 sum z over
sets containing both ends at least 2w. Put p_u equal to
y_u plus the charges containing u. This gives (1), and
complementary slackness gives the root sum. A surviving
blossom's defining odd cycle uses tight edges: on its
formation they are tight, and subsequent dual steps at
a containing blossom preserve internal slacks by the
opposite vertex and set changes. Flatten zero-charge nodes.
Replacing a vertex in a factor-critical quotient by a
factor-critical graph preserves this property: delete a
vertex in one part, match the other parts on the quotient,
then complete at the chosen endpoints. This also explains
why the tight quotient condition survives flattening.
For parallel edges use the maximum on each pair to obtain
the dual and restore all alternatives afterwards.
The conditions can be checked by ordinary matching and
integer arithmetic.

For a charged node S put

    m_S(u) = (a_S−d_S(u))/2.

This is the maximum internal cost leaving u free: take
tight singleton completions recursively, matching all other
children by tight quotient edges. A tight completion exists
at **each actual vertex**. For clarity, the cost bound and
the equality follow from the accounting below. In particular
m_S is integral and nonnegative. Give a singleton m=0.

For a local matching covering S with an odd list X of
outgoing contacts let e_S=(|X|−1)/2. Names in X specify
the actual endpoints in S. Count contact costs outside.
Summing (1) on internal edges gives

    L_S(X) = sum_{u in X} m_S(u) − q_S e_S
           = internal cost + internal σ sum
             + sum_{D strictly below S} z_D e_D.                (2)

Each e_D counts all crossings, including contacts in X
leaving D. Indeed the prices of endpoints of internal edges
lose each strict descendant charge once per internal crossing
of that descendant; subtracting the exposed endpoints
introduces the remaining crossings. Equivalently, a direct
double count gives twice the right side without descendant
terms as q_S minus the sum of contact prices at child level
minus twice the descendant terms. At the root

    K = w(M) + sum σ + sum z_S e_S.                              (3)

In a tight singleton completion every descendant is crossed
once, proving the assertion about m. On a true solution
L_S≤K. Any internal solution with those same contacts can
be substituted. In particular the budget L_S depends only
on the endpoint prices and the number of contacts.
For every child C of S we also have q_S≥a_C. A tight
pairing of the other children has nonnegative paired
aggregate sums by (1) and d≤a. Summing these inequalities
over the children gives q_S≥0.

### Neutral-site problem

Take disjoint odd sites S each carrying the above internal
data with a_S=0 and 1≤q_S=z_S≤k. Take an arbitrary ordinary
zero-cost exterior graph on outside vertices and the free
ports (those with m_S=0). Permit h extra supply vertices
to choose one neighbor each from their lists at zero cost,
including site endpoints of m_S≤b. Internal costs obey
(1) and are nonnegative. Find all costs and witnesses.
An exterior edge between two free ports of the same
site counts as two contacts. The desired parameter is
k+h+b. By (2) the true maximum is at most hb, since only
supply contacts can contribute positive m to the sum.
The site interiors can have further nested
charges. We will use only sites with a free port.

This defines the oracle in the reduction. A neutral site
with no descendants is covered by pricecore. For the stated sufficient condition call a node **locally
mixed** if some internal matching of positive cost leaves
at least three vertices exposed, all of which have incident
edges leaving the node in the input graph. Test by forcing
each positive edge in turn and then maximizing exposures
among allowed vertices with all others covered. This uses
ordinary weighted matching (give covering required vertices
first priority and minimizing the remaining coverage second).
This local property can hold even when the outside does
not complete. We need the local version since singleton
tables below are also used for hypothetical transfers.

## 2. Subproblems and when to stop expanding

Compute singleton tables bottom up. For every charged S
and u incident to a leaving edge with m_S(u)≤K store all internal costs leaving u
free, with matchings. No other singleton occurs in a full
solution by (2). A call at S more generally has a list
of at most 2K+1 boundary requests. Each has a domain of
vertices incident to leaving edges of S, with one common m value per request. They
must be assigned to distinct endpoints. Request edges
cost zero. Keep odd list sizes and budgets 0≤L_S≤K.
The singleton table uses a list of length one and domain
{u}. The final call is at the root with no boundary.

A call will open some descendant sets and contract others.
Contraction represents a set by one ordinary marker, with
each incident edge carrying a choice of singleton table
cost at that endpoint. Add both surcharges on an edge
between markers. An edge remembers the actual endpoints
and choices. Omit unavailable options and costs above K.
The lifted configurations are genuine. Conversely in any
solution of the call every singleton-crossed descendant
has m≤K by (2).

Use a mask on descendant names to choose open or contracted.
For a given witness the following prescriptions suffice:

* Mark every multiple-crossed descendant open.
* For each such descendant with a singleton-crossed parent
  strictly below the call top, prescribe contraction of
  that parent.
* Prescribe contraction at the first singleton-crossed
  nodes on descending paths if they spend positive cost
  internally. These nodes are disjoint, so at most K are
  prescribed this way.

There are at most 3K prescriptions by (2) or (3). Try all
projections of binary names to at most 3K bits and all
binary functions on the projected names. Some projection
separates the prescribed names, by splitting a nonsingleton
class at each step. **Also contract** at the first node
where cumulative charges strictly below the call top would
exceed K. This cannot obstruct the witness: a visible
multiple crossing cannot have a singleton-crossed ancestor
on its open path, by the second prescription. Equivalently
one may prescribe every first singleton-crossed ancestor
above multiple crossings to be contracted.

Each call expands down positive-price parts only. Vertex
leaves are always ordinary. An open charged nonsingleton
with a≤0 is processed as a target. Its own interior,
when queried recursively, starts a new call. For a multiple
crossing the budget in that call is at most the current
budget minus the target charge, by (2). A singleton uses
a table. Thus recursive multiple-contact calls have depth
at most K between table lookups.

## 3. A bounded total price without a bound on tree depth

At a charged call top S add one ordinary dummy for each
request of value m, with initial price 2m−q_S. On an edge
to an indicated vertex u the other end's price at child
level is q_S−2m, so the price sum is zero. Total initial
price of children and dummies is 2L_S. Use the original
root prices in the final call.

Put D=K+1 at the top. Shift each child price a to
a+D sign(a), and similarly the dummies. A contracted child
becomes an ordinary vertex with this price. If an open
positive child C is expanded, replace it by its children
using shift size D−z_C instead. Continue downwards using
the decreasing shift size. It stays positive by the cutoff.
A surviving target C of nonpositive price gets level

    j = −a_C − D sign(a_C)

using the shift size at its parent. Its effective external
prices are −j−2m_C(u). Ordinary vertices have the resulting
scalar prices P. All surviving edges outside target interiors
still have price sum at least twice cost including any
contraction surcharges.

To check this last assertion at a sibling boundary compare
the final endpoint price, less twice any surcharge there,
to the original child incidence price d. A positive d
gains at least the local D, a zero d stays nonnegative
and a negative d loses at most D. For a marker use (2).
For a target use d=a−2m. For a positive expansion the
unshifted price one step down is d+z_C and the shift
size is D−z_C, so induction gives all three comparisons.
The two ends at their common boundary use the same D.
This applies also to request edges.

There is a uniform upper bound on

    B = sum of P − sum of target levels.

Fix a maximum-weight perfect matching in the **original**
graph. It crosses
each charged node once, and there the children except one
are paired by tight edges. On a paired pair of children
their aggregate prices sum to twice the edge cost plus
twice the two singleton costs, by (1). Since prices are
integers, their signs sum to at most that price sum.
Thus at a charged node the sum of signs of the children
is at most one plus twice its optimum internal cost.
At the root there is no unmatched child. This accounting
does not require an optimum of a restricted call.

The initial sign shifts therefore add at most
(K+1)(4K+2), counting also the request dummies. Replacing
a positive part by its shifted children adds precisely

    (D−z_C)(sum of child signs − 1).

At one depth the expanded parts are disjoint, so their
positive increments sum to at most 2(K+1)K. At most K
depths are expanded. In particular

    B ≤ 2K + (K+1)(4K+2+2K²).                                  (4)

A branch with negative B is impossible.

## 4. Routing between levels

Use [pricecore, Section 3](pricecore.md#3-levels-and-supplies)
with the new bound. Here are the details that matter for
recursion. Assign each target contact the base price −j
for the moment. Call an edge strict if the sum of the
base prices is positive. Adding all these sums and the
extra-contact payments j times (number of contacts minus
one) gives exactly B. Every strict edge starts at a higher
positive ordinary price or joins two positive ends. Its
sum pays at least twice its cost and twice any target m
at the other end. A contact with m>0 is always strict.

For i>0 form

    D_i = # ordinary P≥i − # ordinary P≤−i − # targets j≥i.

Each D_i≥0 by covering the indicated negative vertices
and one contact of each indicated target. Their sum is B.
A strict edge at a positive end i requires D_i>0; at a
negative end of magnitude j it requires D_(j+1)>0.
An extra contact at positive level j requires D_j>0.
These statements follow by counting the same unmatched
supplies above each threshold. Compute this bounded list
by sorting price breakpoints.

Guess strict incidences by roles, costs and levels, never
by vertex names. Record each strict cost once, including
any marker surcharge. At a target distinguish free and
nonfree endpoints and guess m on each nonfree request,
at most B. Process positive magnitudes from high to low.

At i use P=i vertices as real supplies. Ordinary P=−i
vertices are unit demands. Higher reservations for such
demands or for free ports become supplies with the passed
neighbor lists. Reservations for nonfree target endpoints
are the separate incoming requests of Section 5. Real
supplies also have to be left unused here for strict
edges downwards, same-level positive pairs and earlier
reservations for positive ends here. The local procedure
returns products of domains for this ordered spare tuple,
with fixed local costs. Require real supplies in the
domains. Intersect earlier requirements and choose edges
between same-level positive domains. For a downward
reservation pass all neighbors of its domain with the
prescribed role and cost, remembering one realizing edge
per option. The product guarantee makes all later choices
simultaneously valid. No strict cost is paid twice.
Uninvolved positive levels need only ordinary assignment
to negative vertices and one free marker per target.

At zero the ordinary graph and free ports form the
exterior. The boundedly many incoming reservations are
the oracle supplies. Here (4) bounds h and b and the
cutoff bounds q by K. The problem is precisely Section 1
after the minor qualifications of Section 7.

## 5. Proposals for the positive-level targets

Fix one positive magnitude. Let Q be the supply names
there, including the higher reservations for ordinary
negative endpoints or free target ports. Let X be the
ordered tuple we want to leave unused. Ordinary negative
vertices are always unit demands. A target with no free
port must receive at least one nonfree request. Handle
these targets by name: guess their groups of nonfree
requests and solve the local calls with just those lists.
There can be at most B such targets. From now on each
target has an available free singleton.

A default target takes one free contact and spends zero
internally. It is an ordinary marker, available to every
supply with a suitable edge. The exceptional targets in
a witness are those receiving nonfree requests or taking
more than one contact. Their number and total number of
contacts are bounded by (4), since the level is positive.

Partition the nonfree requests and guess the number of
additional exceptional targets. Each intended exceptional
target gets a group with a fixed list T of nonfree requests
and c free contacts to obtain from Q. Empty T is allowed.
Require c+|T| odd, between 1 and 2K+1, and budget (2) in
[0,K]. Guess the internal cost. Use projections of binary
target names and guess distinct classes to separate these
groups, at most one intended receiver per class. Targets
outside the candidate pools stay default.

For each possible receiver record a type. For each t in T
list the internal costs possible with **only t** as a
single exit, using its actual domain at that target.
Use the singleton tables, recording the empty list if
m(t)>K. Here m(t) denotes the prescribed common value of
that request. Guess one type per group and keep a pool
of candidates of that type, demoting others to default.
This takes bounded branching. Every pool will have one
intended receiver but the procedure need not guess its
name.

We will propose c distinct actual free ports at a receiver
i and a local solution with these ports and T at the
guessed cost. Here and below a contact option includes
its actual endpoint. Write x_1,...,x_c for these proposed
ports. Section 6 describes how to find such proposals
without enumerating names. First consider the assignment
problem for fixed proposals, one at a chosen receiver in
each pool.

### Two tests

Take Q minus X as the real colors, including any incoming
reservations in Q. The number of these colors must be the
number of ordinary demands and default markers plus the
sum of n−1+c over pools of n candidates. Here default
markers in that count are those outside the pools. In
each pool use **all n** default markers in the following
tests.

* A. Omit one proposed port, demanding the other c−1 in
  addition to all markers. Test each choice when c>0.
* B. Demand all c proposed ports and give this pool one
  extra dummy supply that can fill any one of its markers.

Require ordinary bipartite assignment in **every simultaneous
combination** of these tests across pools. Each ordinary
demand or port requires an eligible supply. The tests
are necessary for an intended solution: an omitted port
can serve as the receiver's marker, or the dummy takes
that marker. The tests themselves may assign the receiver's
marker to the same physical port as a separate demand.
The conversion below is essential.

### Transferring one contact

Fix a local witness at i. For any free port v accessible
to a color, compare the witness with a zero-cost singleton
completion leaving v exposed. If v is proposed, just use
its own position. Otherwise the alternating path from v
ends at one of the proposed vertices or at a request in T.
Represent contacts by pendant edges when tracing the path.

If it ends at x_j, switching that path in the singleton
completion gives a matching exposing just x_j. Its cost
has to be zero by (2), so the path costs zero on both
sides. Hence v can replace x_j at unchanged cost in the
witness.

If it ends at t in T, switching in the witness keeps
all proposed ports, adds v and releases t. Switching in
the singleton completion gives a matching with just t.
Its cost is precisely the amount removed from the witness.
Moreover m(t)≤K: the total of the two budgets in (2) is
unchanged by the switch, since the multiset of contact
endpoints and the total contact count are unchanged.
The initial sum is at most K and the other new budget
is nonnegative. By the type we may therefore transfer t
and this cost to **any one** of the other n−1 sites,
in place of that site's default contact. Requests stand
for independent domain choices, so this change need not
preserve the actual endpoint of t. Its original edge
cost was already fixed. The total cost and the use of
all incoming requests are preserved.

### Sufficiency by a grouped Hall argument

Use the homological Hall argument of
[fermionoid, cut-covers, Sections 5–6, a132240](https://github.com/fermionoid/deterministic-exact-matching/blob/a132240afc67a787dbfc060a083f95cf2a95f1c7/research/cut-covers.md)
as in [sparebox, Section 4](sparebox.md#a-sufficient-condition-for-varying-supplies).
We detail the change in its complexes. Let h denote the
vanishing threshold of augmented homology over the binary
field in face-size grading. Thus h≥d means vanishing
in all face sizes below d. The colorful lemma gives a
face using all colors if on every restriction to colors Y
the threshold is at least |Y|. Thresholds add as lower
bounds under joins. A nonempty discrete slot has threshold
at least one.

Ordinary demands and outside default markers use individual
slots of options colored by supply. In a pool use c ordinary
slots at the proposals and one ordinary slot at each of
the n−1 inactive markers. Take their join. Add alternative
vertices for arbitrary free contacts v at i with colors
that can use them. Permit at most one alternative in a
face of the pool.

* For a replacement at x_j its link is the ordinary join
  with that slot omitted.
* For a transfer its link is all ordinary faces missing
  at least one inactive slot. This is **one** alternative
  per option, not a separate vertex for each possible
  destination. The destination can be decided afterwards.
  If there is no inactive slot omit transfer alternatives.

For colors Y let a be the number of hit proposal slots,
b the number of hit inactive markers, and e the indicator
that some color in Y can contact a free port at i. The
ordinary join has threshold at least a+b. Each alternative
link after restriction has threshold at least a+b−1.
For transfers, either an inactive slot is already absent
or the inactive join is truncated to faces of size at
most b−1. Truncation keeps the chains needed for vanishing
below size b−1. Join with the proposal part. Coning each
link preserves the bound a+b by the augmented chain exact
sequence. If a=0, e=1 and b<n−1, the bound improves to
b+1: every alternative link is the entire restricted
ordinary join and some alternative is present.

These bounds suffice. If a>0 use test A omitting a hit
proposal. At most a−1+b+e≤a+b real slots there can take
colors in Y. If a=0 use B. At most min(b+e,n−1) markers
can take such colors, since the dummy takes one. The
improved bound applies precisely where needed. This also
covers c=0 and n=1. Choose these tests simultaneously.
Their assignment uses every real color, so the sum of
the threshold bounds, including the ordinary individual
slots, is at least |Y|. The colorful face follows.

The face has full size, since total slot count equals
the number of colors. In each pool it uses either ordinary
positions only or one permitted replacement or transfer.
In particular there is no repeated physical port. A proposed
port appearing as an alternative can only replace itself.
Recover a solution without a constructive topological
algorithm: enumerate for each pool the replacement position,
transfer to an unspecified inactive marker, or no change.
For a transfer require one transferring contact at the
receiver, keep all proposals and add a dummy consuming
any inactive marker. All these choices reduce to ordinary
assignment, and any destination works for the selected
transfer. Use the stored paths and singleton tables.
The enumeration involves boundedly many pools and proposal
positions, even when n is large.

## 6. Finding proposals and covering the spares

Fix the groups, types and pools at the current level. Use
the ordinary bipartite assignment of supplies to unit demands
and all default markers. Include one dummy per pool adjacent
to its markers. If these demands cannot be filled, reject.
Their surplus of supplies equals

    |X| + sum of c over the pools,

by the count in Section 5. This is bounded. For every
free port add a terminal with the same eligible real
supplies as its options. One can implement a terminal by
an extra unit demand and a private shadow supply serving
only this demand, with the real options also permitted.
Deleting its shadow forces an actual contact. This leaves
the surplus unchanged. In every test A delete the dummy
for that pool. In B retain it. Delete the shadows of the
proposals demanded in the test, and delete X. The deletion
count is exactly the surplus. Thus surviving shadows have
to serve their private demands.

Use the short directed cut lists of [sparebox, Sections 1–2](sparebox.md#1-short-lists-of-cuts)
on the alternating assignment graph from a fixed covering
assignment. Deletions are feasible iff linkable from the
spare sources. The projected test on lists of small cuts
is one-sided: projection can only decrease union sizes,
so passing implies true linkage. A single choice of bit
positions separates all names in the lists of X, all
proposed shadows and the dummy supplies for a true witness.
This uses only boundedly many bits since the total number
of these terminals is bounded. When surplus is zero just
check the empty deletion.

Enumerate the projected profiles of X and the proposed
shadows, requiring passage of every simultaneous A/B test.
They give products on the positions of X. Domains for X
are disjoint: if two positions admitted the same name,
using it twice could not pass the linkage test. Restrict
to the real supplies allowed to be spare. In each pool
try the candidates individually as receiver. The domain
for a free request is all its actual free ports carrying
the proposed shadow profile. Append T with the already
passed nonfree domains. Run the local call for this list
or use the singleton table. Choose one successful receiver
and witness at the specified cost. This chooses actual
ports, without a product of the numbers of candidate
sites. The simultaneous tests still hold for every
permitted X because the profiles have not changed.
Section 5 therefore gives recovery at unchanged cost.

This proves completeness as well: take the actual receiving
sites and their ports in a solution, choose the separating
mask and the appropriate types. Every demand in the
simultaneous tests has its true assignment, so the
projected tests pass. Each intended local call is feasible.
The proof does not require that two different tests use
the same assignment, only the same **supply set** after
removing X.

## 7. The zero level and complexity

For an open neutral target with no free port every contact
is a nonfree reservation. Handle these targets by name
as at a positive level. For the rest use the neutral oracle.
It must preserve ordinary exterior matching, including
the choice of which contacts are used. Every edge to the
exterior at this point is free of further charge.

For the oracle-free consequence, an open neutral node
which is not locally mixed can be left as an ordinary
graph with only its zero-cost internal edges. Keep its
specified free and incoming options. In the desired
witness a paid singleton at the first singleton frontier
was contracted by Section 2. There is a small point if
a paid singleton is deeper under zero-cost singletons:
an ancestor with zero internal cost has no paid internal
matching edge anywhere below it. Thus an open paid node
would need multiple crossings and be locally mixed.
For this reasoning, when a multiple-crossed child occurs
below a singleton, the prescribed contraction directly
above the multiple crossing already captures its cost.
Inside a recursive call the same reasoning starts afresh
at the call top. An ordinary graph completion after
deleting positive edges is always sound.

A remaining charged leaf of price zero has q=z≤K and
a free singleton. Its vertex prices are between −q and q
by tight singleton completions and nonnegative internal
edge sums. The vertices of price q have exactly one more
member than those of price −q, since a tight free singleton
completion pairs opposite prices at zero cost. This gives
precisely U,V,W of [pricecore, Sections 4–5](pricecore.md#4-target-plans-at-a-fixed-level).
The free ports are U, and higher reservations to the
other two classes can guess their roles. Thus all these
leaves together with the ordinary exterior can be solved
by the zero-level algorithm there. One can also allow
locally mixed neutral targets whose **actual** interiors
and available contacts have the supplied form of
[skewsite, Section 1](skewsite.md#1-theorem) with its Q
bounded in K and free contacts using its U. In particular
it allows arbitrary zero-cost factor-critical expansions
of the negative vertices with their specified incidences.
Use the same solver for leaves (singleton blocks). This
extension assumes that the zero-level instance after the
guesses has that form. No restriction on descendants
is needed for the oracle reduction.

### Accounting for calls

For a frame of budget L (root budget K), every descendant
requested with one exit and needed in a solution has
m≤L by nonnegativity in (2). Multiple-contact recursive
calls on a target C are made only with budget at most
L−z_C e_C, a strict decrease. Reject larger guesses.
The call processes all available costs, or filters them
afterwards. For fixed boundary lists the budget does
not depend on the matching chosen. Therefore a different
witness in the same request does not invalidate the
bounds. The auxiliary one-request types in Section 5
use already available tables.

At each call the number of masks, profiles, cost and role
guesses and branches, including their products over levels,
is at most

    f(K) (1+log N)^f(K).

All positive levels outside the threshold list are processed
without branching. Passing lists to a child in a branch
does not require trying individual endpoints recursively.
The targets tried as receivers in one branch are **disjoint
subsets of the original vertices**. For each such target
the number of calls is bounded by the same kind of parameter
and logarithmic factor. Consequently at any fixed recursion
depth the total number of calls is at most N times that
factor raised to the depth, by charging each path to a
vertex it contains. There are at most K multiple-contact
steps. Singleton computations occur separately once per
node and port, with at most a quadratic outer factor.
The local graphs and ordinary work take parameter times
a fixed polynomial, using the original edge identities
and lists of costs, not copies of recursively expanded
witnesses. As usual (1+log N)^a≤f(a)N. This proves the
parameterized bounds, including witness recovery.

## 8. Why the two tests cannot simply use exterior matchings

Here is a counterexample to making **each test separately**
find an exterior matching, with no fixed supply set. Even
the two candidate sites can be identical.

At each of two sites i,j take six positive vertices
a,a',b,b',c,c' in pairs A,B,C. Each class has a private
negative adjacent to its two members. There are two further
negative vertices v_1,v_2, adjacent respectively to A union B
and B union C. Add two supplies t_1,t_2 with t_r adjacent
to v_r at either site. Each site has all red internal edges
between positives. All other edges are blue. The exterior has the edge
aa' at each site and a clique on all B,C vertices of the
two sites together. These exterior edges are separate blue
options, including parallel options. The graph has 24 vertices.

Each positive singleton is free by assigning the bridges to the
other two classes after covering the three private negatives.
With prices +1 and −1 and site charge one, the internal
graph is tight factor-critical. To expose a negative vertex,
drop its assignment from such a singleton matching and use
the red edge on the resulting two free positives.
At site i propose a,b,c and both supplies at cost zero,
with j inactive. The receiver can indeed take these
contacts. The singleton-transfer types agree. With
f the b vertex of j, the three A tests can use respectively
the following ordinary endpoints (unsubscripted names at i):

    b b' c f,       a a' c f,       a a' b f.

In each case pair the indicated four vertices by exterior
edges, giving one contact to each marker and the other
two to the retained proposals. Test B uses a a' b c
and omits the marker at j. Thus every test passes in the
varying-exterior interpretation.

Yet in any zero-cost matching the site receiving t_1
has exactly one A vertex left after its private negative
is matched. Its only possible exterior neighbor is the
already occupied other A vertex. Hence no such matching
exists. For cost one put both supplies and the red
edge ab at i and pair its c to f. At both sites match
the three private negatives to a',b',c'. At j give v_1
and v_2 the remaining a and c.

The 24-vertex instance uses the distinguished exterior
options of Section 1. To realize them in a blossom forest
without same-site exterior edges, replace each such option
by a three-edge blue path with two private outside vertices
of price zero. The path uses both endpoints or neither.
Give the supplies price two. This preserves the spectrum
and tests and gives a tight upper certificate of value two.
This obstruction occurs
even at a level already solvable by the symbolic method.

## 9. Verification scope

[transferpool.py](transferpool.py) compares the simultaneous
tests with direct color assignments for small pools, checks
the counterexample and verifies upper accounting on small
nested instances. These finite checks are separate from
the proof. The program does not implement the entire
parameterized algorithm and there is no proof-assistant
formalization.
