# Flat stars with two restricted hub hits

Consider the two families in [mixedtree, Section 4](mixedtree.md#4-two-forced-families).
The second forces unbounded branching for the mixed-child method,
even at fixed maximum red count. Here we handle both families with
**arbitrary exterior wiring**, sparse internal blue graphs and no
bound on the number or size of the sites. An exchange between two
sites replaces the guess of a named site. A further rank test
allows unbounded numbers of incoming hubs at a single site.

## 1. Input and theorem

There are h independent hubs and disjoint sites. A site has
positives U and negatives V with |U| = |V|+1. Its blue graph
between U and V can match V leaving any one specified positive
free. Red edges within U are arbitrary. Hubs have blue edges to
negatives. An arbitrary blue graph on the positives and additional
outside vertices provides the exterior edges. We use simple graphs
with the roles given and no overlapping edge roles. There are no
other edges. In particular a hub can have different neighborhoods
in every site.

At a site call a hub universal if it sees all of V. Write rank(S)
for the largest number of members of S that can be assigned to
distinct neighbors in V. At sites with red edges impose the
following test on each triple of hubs assignable into V.

* At most two of the triple are nonuniversal.
* If two are nonuniversal, denote them by P. For each red edge uv,
  the set (U minus {u,v}) union P has rank at least its size minus one.

**Theorem.** On this class we can compute the full red-count
spectrum and a perfect matching for each count deterministically
in time

    2^O(h²) poly(N)

for input size N. The test itself is polynomial. In particular
there is no triple to test if at most two hubs can enter a site
at once. The test also passes if at most one nonuniversal hub
can enter a site at once, regardless of how many universal ones
can enter. These conditions are local to each site.

In a perfect matching let T be the hubs entering the site, t
their number, r the internal red count and x the number of
positives using exterior edges. Counting covered positives gives

    x = 1+t-2r.                                              (1)

Hence the total red count is at most h. Call a site paid if r>0.
A local solution on T with exits X means a perfect matching
of the internal graph including T after deleting X from U.
For fixed T and X the count is forced. All local tests below
are ordinary perfect matching tests.

## 2. Removing universal hubs

Fix a true paid site. If x is zero or one, keep its whole
solution. Otherwise we show how to reduce to one exit while
retaining the exact red edges. Denote their 2r endpoints by E
and the original exits by X. Let P be all nonuniversal hubs
in T. We have t at least three. Since T is assignable, the
triple test gives |P| at most two.

The set Y = (U minus E) union P has deficiency at most one
into V. For at most one restricted hub this follows from the
free singleton property, since E is nonempty. For two use
the rank test on any one chosen red edge and delete the other
red endpoints. Deletion cannot increase deficiency.

The set Y minus X is already assignable by the true matching.
Extend it inside Y to size |Y|-1. This is transversal matroid
augmentation, or just successive bipartite augmenting paths
which never uncover an already covered left vertex. Exactly
one member z of X remains out. There are now 2r-|P| unoccupied
negatives. Assign that many universal hubs of T to them.
We have retained a core C of 2r hubs with single exit z.
The removed set D = T minus C has p = x-1 members.

For reinsertion we will only need a set Q of positives
containing X minus {z} and disjoint from E. Forbid every
red edge touching Q in subsequent core tests. A universal
hub can then add any new exit u in Q to a base solution
in this site. The positive u was matched to a negative
v, so replace uv by the hub edge to v. This works
simultaneously for distinct new exits, even when the base
solution has changed. In particular we do not need to restore
the original hub-to-negative assignment.

## 3. A pool of candidates

First partition some hubs into nonempty groups T, one per
intended paid site, and guess r>0 for each subject to (1).
Remaining hubs F will be used only at sites with no reds.
The pools below will be disjoint. Outside all pools keep
the original blue graphs with F, removing reds. Keep all
exterior edges throughout.

For a group with x=0 use only candidates admitting a local
solution on T with no exits. Set C=T and D=Q empty. For x
positive guess D of size x-1, require its members universal
at every candidate, and take C=T minus D. Choose a local Q
per candidate as in Section 5, empty if D is empty. In the
graph excluding reds touching Q compute

    A = {z in U : a local solution on C with just exit z exists},
    L = {a in C : a local solution on C minus {a} with no exit exists}.

Require A nonempty. Guess L and use only candidates with that
same L. A and Q may vary freely across the pool.

The following gadget is part of a single ordinary perfect
matching problem. Retain just the exterior ports U at each
candidate and add a shadow for every u adjacent to u.
Matching a signal to the shadow instead forces u to use an
exterior edge. Every signal must choose one shadow unless
otherwise indicated.

* Give each candidate one marker m. A shared dummy d must
  take one of these markers out of service by matching it.
* For x=0 each remaining marker can signal any port in its site.
* For x positive add one shared signal e for the whole group.
  At each site the marker can signal any port outside A directly.
  The marker and e can each signal a port of A through a common
  gate of capacity one **at that site**. Concretely use two
  vertices l,b with edge lb. Join l to m and e, and b to all
  shadows of A. They match together or relay exactly one signal.
* Each member of D is a separate additional signal, allowed to
  use any shadow of Q at any candidate in the pool, bypassing
  the gate. No hub of T is available outside this construction.

A true paid solution at one candidate and free singletons at
the others fit the gadget. Use d there, use e there when present,
and send D to the removed exits there. At each other site its
marker can still emit any one free port.

## 4. Why scattered signals lift

Ignore the exits taken by D for now. For x=0 the site losing
its marker takes T and uses r red edges. Every other site
has a free singleton. For x positive, if d and e used the
same site it takes C with the approved singleton selected
there, again using r red edges.

Suppose instead that d used site i and e used site j distinct
from i. Site j has two base exits, an approved z and a port
f outside A, since the gate has capacity one. At j compare

* a core matching on C exposing z, and
* a free matching exposing f without hubs or reds.

In their symmetric difference start at **z** along its free
matching edge. The path can end only at f or at a hub of C.
Ending at f would allow the core matching to expose f by
flipping the path, contrary to the definition of A. Thus
the other endpoint is some hub a. Flipping in both matchings
produces a matching on C minus {a} with no exit and one on
{a} with exits z,f. Equation (1) gives r reds in the first
and zero in the second. No forbidden red was introduced.

Consequently a belongs to the L of j and hence to the L of
i. Use a with the two exits at j and take C minus {a} at i
with no exits. All other sites in the pool use free singletons.
This argument needs neither common red edges nor identical
neighborhoods at i and j.

Finally reinsert D as in Section 2 wherever its signals landed.
The shadows guarantee distinctness from all base exits, and
the palette restriction keeps the new exits off all red edges.
This lifts every reduced perfect matching without changing a
single exterior edge. The same proof gives witnesses by local
matching tests, trying the members of L when a transfer occurs.

## 5. Enumeration and time

Number the sites in binary. For h or fewer specified sites,
at most h-1 bit positions distinguish them when h is positive.
While two names agree on selected bits, add a bit splitting
one nonsingleton class. Try all masks of that size, taking
all available bits if fewer exist. Use the empty mask for
h=0. Guess distinct projected values for the paid groups.
For completeness separate **every site receiving a hub** in
the true solution, including sites taking only F. This
prevents an F recipient from being swept into a paid pool.
All additional candidates in a true group are then free
singletons. Sites of the right color failing its local tests
are left outside the pool.

At a candidate with p>0 locally number U. List masks of at
most t-1 bits by the same rule and take for Q the union of
any p projected classes. Some choice separates the p removed
exits and the 2r red endpoints, since p+2r=t. Guess a single
**list index** per group and take that entry at each site,
discarding sites without that entry. The true paid site needs
one successful index. No other site's palette has to resemble
it. For each pool use all candidates passing the resulting
tests, rejecting empty pools.

The partitions and counts use 2^O(h log(h+1)) choices.
Site values take at most 2^O(h²) choices. Local masks and
class selections over the groups cost at most

    (1+log N)^O(h) 2^O(sum_T |T|²).

This count also bounds the product of the longest local list
lengths, regardless of different site sizes. The outer mask
adds another (1+log N)^O(h). The choices of D and L cost
2^O(h) together. Absorb the logarithmic powers into
2^O(h log(h+1)) times a polynomial in N. Each branch takes
polynomial work. Sections 2–4 prove completeness and
soundness, establishing the theorem.

## 6. A limit of independent signals

One cannot simply give the group a separate unrestricted
signal for each output role, even with one gate per role
per site. Use three identical copies of the path on positives
1,2,3,4 with a negative subdividing each consecutive pair.
The only red is 34. Three hubs A,B,C see respectively the
first, second and third negative in every copy. With all
three hubs, one red and exits 1,2 are feasible.

Add four outside leaves forcing exits 1 and 2 at **each**
of the last two sites, with no other exterior edges. The
naive gadget can delete the first marker, send signal 1 to
the second site and signal 2 to the third, and use their
markers for the complementary exits. But both sites need
hub A at the first negative, whose two positive neighbors
are already occupied. There is no perfect matching. This
example falls outside the triple test. It refutes just the
independent scattering rule, not a more coupled reduction.

## 7. Checks and scope

Run `python tokenstar.py` with NetworkX. The [reference code](tokenstar.py)
checks the split transfer, both dense hub patterns at small
size, several peeled exits, forced red collisions and the
three-copy obstruction. It compares full spectra with vertex
subset recursion on 220 seeded stars and verifies returned
edge sets against the original graphs. These are finite checks,
with no proof-assistant formalization.

The starting point is the charged-star obstruction in
[mixedtree](mixedtree.md). The bit separation is the elementary
construction used there. The matching subroutine uses
[NetworkX blossom](https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.matching.max_weight_matching.html).
The algorithm uses no signed coefficient inference. It requires
the given star decomposition and the local test. It leaves open
unrestricted sparse hub incidence, arbitrary nested charged
sets and the general deterministic polynomial-time problem.
