# Exact Matching with sparse holes in one color

Suppose the red edges are arbitrary and the blue edges are covered
by p supplied bipartite relations, called patches. Each patch has
two lists of original vertices. Different patches may overlap and
even the two lists of a patch can overlap. Across its lists every
pair of distinct vertices is blue except for specified holes.
A blue edge needs just one representation.

**Theorem.** Suppose the holes of each patch can be oriented with
outdegree at most d, using separate copies for the two sides.
For p,d at least one, Exact Matching with witness recovery takes
deterministic time

    2^O(p^3 d log(pd+1)) poly(n).

If even the undirected hole degrees are at most d the bound improves
to 2^O(pd log(pd+1)) poly(n). Here n is the number of original
vertices. An orientation can be found by assigning each hole to one
of d slots at one of its ends by bipartite matching. Diagonal pairs
can simply be ignored: a selection always uses disjoint names.

This is a joint parameter bound. The earlier [patch rule](patches.md)
handles the more general exclusion of large empty rectangles but
has a parameter-dependent polynomial exponent. [Endpoint types](sides.md)
allow unrestricted overlap for complete relations. The key here is
to find the exceptional names from a **relaxed matching**, then
prove by bounded exchanges that a feasible solution can retain most
of its endpoint assignments. We never enumerate n choices of an
anchor independently in each patch.

## Slots and small patches

The target is k blue edges. In each patch choose equally many
distinct left and right names, all choices disjoint globally.
Pair the remaining vertices by red edges. In a relaxed patch the
selected sides need only have equal size. This is one compatible
type pair in sides.md. A mandatory slot with an allowed list is
implemented by a new vertex with only red edges to that list.
For every pair of mandatory slots, one per side of a patch, reduce
the residual target by one. The assignments to slots count toward
the patch selections. Residual assignments use the type pair.
Thus the selection problem with arbitrary paired slots and free
lists reduces to the endpoint algorithm with at most 2p types.
An empty free list on both sides prevents any residual assignments.

Put

    r = 2p,  D = 32pdr,  C = 2(D+7d).

Guess which patches use fewer than C pairs. For each such small
patch guess its size and reserve all its pairs by slots. To avoid
guessing actual vertices, color the original names. For a guessed
pair of colors a,b, allow left names of color a having no outgoing
hole to color b, and right names of color b having no outgoing
hole to color a. Each pair of simultaneously assigned names is
blue because one end would report any hole.

For completeness, fix a solution Q and one representation per
blue edge. On all small patches together, it suffices to separate
the selected names and their outgoing hole neighbors, at most
B = 2pC(1+d) names. Number vertices from zero. Try residues
modulo the first 1+B^2 ceil(log2(n+1)) primes. Some prime divides
none of the nonzero pairwise differences, by counting prime factors.
When n <= B just use distinct colors. The alphabet is polynomial
in B and log(n+1) by the standard prime number bound. Guessing
the slot colors therefore costs at most

    (pd+1)^O(pC) (1+log(n+1))^O(pC),

which fits the stated bound since (1+log(n+1))^h <= (O(h))^h (n+1)
for h >= 1. In the remainder work on a branch compatible with Q.

## Find the exceptional names

Keep the small slots fixed as lists, not as assignments. Ignore
all holes of the large patches and require at least C pairs in
each by C unrestricted slot pairs. Find any relaxed solution P
at the target. If none exists discard this branch. From now on
regard the C slots as ordinary large-patch assignments: erase
their dummy vertices, retaining the small dummies. Both P and Q
are now full solutions of the same endpoint problem with the
same residual target. Only the large patches have free types.

For a large patch write S for either selected side of P and T for
the opposite side. A name v on the S side, whether selected or
not, is heavy if fewer than D+7d members of T avoid it, where
avoiding means having no outgoing hole to v. Since |T| >= C,
each heavy name receives more than |T|/2 reports, and there are
at most 2d heavy names per side. This uses only the outgoing bound.
All other names are light.

## Why enough of P can be retained

We recall the exchange argument from [sides.md](sides.md) with
the extra bound on lost names. Compare P to Q. On the red graph
including small dummies, each alternating path of the symmetric
difference changes assignments at two ends. A vertex exposed in
both matchings can change its type independently. Red cycles have
no effect on assignments. On the type side cancel common compatible
pairs as multisets and take the remaining insertions and deletions.

Measure assignment counts minus degrees of the type multiset.
The events each contribute two signed coordinate units, except
for zero red cycles. The sum is zero. Partition into minimal
nonempty zero groups. Pair opposite units at each coordinate.
The resulting tours on events must give a single tour in a
nonsingleton minimal group. No departing coordinate with the same
sign can recur, since the intermediate segment would balance.
Thus at most two positive and two negative units occur per
coordinate and there are at most 2r events per group.

The group changes the residual blue count by at most r in absolute
value: the change is bounded both by the number of assignment-side
events and by the number of multiset edits. Partition these scalar
changes into minimal zero sums, possible since P,Q have equal
targets. Each takes at most 2r groups. Indeed in a nonsingleton
start positive, then always add a term opposing the current sum.
The proper prefix sums including zero are distinct in [1-r,r].
Call the resulting collections bundles.

Every union of bundles works in the relaxation. The red components
and separate reassignments are disjoint, multiset removals are
available, and both discrepancy and total count are preserved.
Each bundle loses at most 4r **original P assignments per side**,
because every loss contributes a negative assignment unit at that
coordinate, even when compensated by another assignment. A vertex
whose assignment changes takes its Q status.

For each large patch, mark every blue pair of Q touching a heavy
name in its assigned side. There are at most 4d marked pairs per
patch. Require their endpoint assignments, and remove any heavy
assignment of P not made by Q on that side. Per heavy name this
requires at most two assignment events: bring in its Q pair if
used there, otherwise remove its P assignment if necessary.
Already correct assignments need no event. Take the union of the
bundles containing these events, at most 8pd bundles. The resulting
relaxed solution retains all marked assignments, has no other
heavy assignments and loses at most 8pd times 4r = D names on
each side of P. Small dummies remain matched to allowed names.
This solution is used only to prove existence.

## The second selection and Hall's condition

Enumerate the marked pairs by their heavy names. A partner may be
another specified heavy name or an unspecified light name. Give
the latter slot just the light neighbors of its specified partner.
Check any two named ends are related. There are at most 4d pairs
per large patch and (d+1)^O(pd) total choices. All remaining
assignments there must be light. On each side S add

    |S| - D - 4d

mandatory slots restricted to light names of S. This quantity is
positive and equal on the two sides. Use unrestricted light names
for the remaining free slots. The solution proved above meets
these demands, since even setting aside every marked pair costs
at most 4d retained names per side. Solve by the same endpoint
algorithm with this revised slot system.

For any result, each selected light name has at least 3d opposite
selected names avoiding it: at most D+4d of the old opposite
selection were lost. At most d of those avoiders are outgoing
holes of the light name itself. Hence it has at least 2d actual
neighbors. Heavy selected names have distinct certified partners
from their marked slots.

If a left subset U violated Hall, let V be the opposite selection
outside its neighborhood. Then |U|+|V| exceeds the common selection
size and V is deficient too. Each deficient set contains a light
name, so both sizes exceed 2d. The hole rectangle U by V would
have more than d(|U|+|V|) edges, impossible by the orientation.
Thus ordinary matching within each patch recovers the blue edges.
The pairing may rearrange the marked pairs. Soundness only requires
the existence of their slot partners in the Hall argument.

For bounded undirected hole degree use C=2d instead. Every
balanced disjoint selection of size at least 2d is matchable by
minimum degree at least half its size. The first relaxation
therefore suffices. Both bounds follow by multiplying the color
and slot enumeration costs by the endpoint solver's cost.
No signed polynomial evaluation or counting assumption is used.

## Why fixing independent lists in advance can be expensive

Let a patch have q left names and q disjoint groups of q-1 right
names. Each right name in group i misses just left name i. Orient
holes toward the left. For each i choose all left names except i
and the full right group i. These q selections are matchable but
any crossed choice is not. In p disjoint patches the q^p diagonal
tuples therefore require q^p products of independent left and
right families if every product must be sound on its own and
their union must cover all feasible selections. The two-stage
algorithm only needs to preserve existence for the given red
graph and target. Its second lists depend on the first solution.

[holes.py](holes.py) uses [sides.py](sides.py) and NetworkX.
It checks small instances against direct enumeration, exercises
both possible repairs of a star of holes at a reduced retention
budget and runs a full-threshold example. The checks are finite,
without formalization. Arbitrary one-color graphs can still require
large p or d, so the unrestricted problem remains open.

