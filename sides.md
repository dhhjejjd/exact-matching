# Exact Matching with endpoint types on one color

Let red edges be arbitrary on n vertices. Give each vertex u a list
of eligible blue types from 1 through p. Two distinct vertices can
be matched in blue whenever they can choose compatible types, one
each. Compatibility is symmetric and may include equal types.
A vertex chooses only when it is used in blue.

**Theorem.** Given this representation, an exact target k of blue
edges, and integer costs, a cheapest perfect matching at the target
or a report of infeasibility takes deterministic time

    (8p+1)^p poly(input size).

Red costs are arbitrary. Blue cost for u,v with choices i,j is
the sum of the assignment costs at (u,i) and (v,j) and a charge
for the unordered type pair {i,j}. Parallel red and blue options
are allowed. Take p >= 1, allowing empty lists. For decision set
all costs to zero.

For example a supplied union of q blue bicliques needs just 2q
types, one for each side, with compatibility across each biclique.
Overlaps are allowed. A blue clique needs one self-compatible type.
The result is polynomial for p log(p+1) = O(log n), regardless
of the complexity of the red graph.

For context see [El Maalouly and Lakis](https://arxiv.org/abs/2510.12552)
on neighborhood diversity of the input graph and [patches.md](patches.md)
for a different one-color model allowing holes inside dense relations.
Here counting endpoint types replaces remembering vertex identities
as in [affwalk.md](affwalk.md). The argument uses ordinary weighted
matching and elementary bounded zero-sum decompositions. It does
not require noncancellation of determinant coefficients.

## Two independent matchings for one profile

Write x_i for the number of blue endpoints assigned type i.
A solution splits into two objects:

1. A red matching with every exposed vertex assigned one eligible type.
2. A multiset of compatible type pairs, with degree vector x, counting
   a loop twice.

The assignment counts must equal x. This is sufficient: biject the
assigned vertices of each type to the slots of that type in the
multiset. Distinct slots always receive distinct vertices, and cost
does not depend on the bijections.

For fixed nonnegative x of even sum at most n, solve two ordinary
minimum-cost perfect matching problems. First add x_i independent
dummy vertices per type that connect only to eligible originals
at assignment cost, keeping the red edges. Second match the copies
alone by compatibility at pair cost, allowing distinct copies of
one type to pair when compatible. The optima add, and the same
copies can be used to recover the witness. The blue count is
half the sum of x.

## A bounded exchange

Compare two full solutions P and Q without requiring equal blue
counts yet. Track assignment counts minus type-pair degrees.
This discrepancy starts and ends at zero.

On the first object, split the symmetric difference of the red
matchings into alternating paths and cycles. Switching a path
changes exposure at its two ends. Remove the old assignment when
an endpoint becomes covered and use the new one when it becomes
exposed. Separately change the type of each vertex exposed in
both solutions whose assignment differs. On the second object
cancel common type pairs and insert or remove one pair at a time.

Each event except an alternating cycle contributes two signed
coordinate units to discrepancy, possibly at the same index.
The signs on type-pair edits are reversed. The events can be
selected independently: red components and reassigned vertices
are disjoint, and removals use only available copies. Any zero
discrepancy subcollection therefore yields another full solution.
Its cost change is the sum of its event costs. Alternating cycles
are retained as individual zero events.

**First decomposition.** Partition the events into inclusion-minimal
nonempty zero-discrepancy groups. Each has at most 2p events and
changes every x_i by at most two in absolute value.

Indeed, in a nonsingleton group pair the positive and negative
units at each index. With each event as a two-ended edge, these
joins give closed tours, and minimality requires a single tour.
Record the index and sign of each departing end. A repeated record
would cut off a proper zero-discrepancy segment: all internal joins
cancel and the final arrival cancels the initial departure.
Thus each index occurs at most twice as a departure. Each join
uses one unit of each sign, so there are at most two units of
either sign at an index. Restricting to the first object's events
gives the asserted bound on x. Singleton groups satisfy it directly.

If a group has a first-object events and b type-pair edits, its
blue count change w satisfies

    |w| <= min(a,b) <= p.

Indeed each first-object event changes the number of exposed
vertices by at most two, and each second-object edit changes the
number of blue pairs by one.

**Second decomposition.** Suppose Q has the target count k.
Add artificial unit weights of the same sign as count(P) minus k,
as many as its absolute value. Together with the group weights w
the sum is zero. Partition into minimal nonempty scalar zero sums.
Each has length at most 2p: for a nonsingleton start positive and
then take a term opposite in sign to the running sum. Such a term
exists until completion. The proper prefix sums including the
initial zero are distinct by minimality and lie in [1-p,p].

Removing the artificial terms now leaves bundles of actual events.
Each bundle changes the profile by at most 4p in every coordinate.
If P misses the target, any bundle containing an artificial term
strictly reduces the distance to k without overshooting. If P
already has the target, every bundle preserves it. All decompositions
are for the existence proof only.

## Algorithm and bit complexity

Obtain any perfect matching ignoring the target, using one cheapest
available realization per edge. Failure certifies infeasibility.
Replace the solution by a cheapest one at its profile. At each step
test all nonnegative profiles within coordinate distance 4p using
the two matching calls above. Keep a strict lexicographic improvement
of (absolute target error, cost), taking the best available.

While the error is positive, failure to reduce it certifies that
no exact Q exists by the exchange proof. Stop there, even if a cost decrease at the same error is available.
This phase takes at most n steps.

At zero error compare to an optimal Q. There are at most 2n
bundles: at most n disjoint first-object events and at most n
type-pair edits. Their improvements sum to the current optimality
gap. A best neighboring profile therefore closes at least a 1/(2n)
fraction of any positive gap. Integer costs of polynomial bit
length give polynomially many steps. This also proves that a
local optimum at zero error is global.

## Representation and a radius lower bound

For unweighted blue edges the representation need not be supplied
to obtain an FPT bound with a larger parameter dependence. Merge
vertices with identical blue neighborhoods outside the two vertices
being compared. This twin relation is transitive by symmetry of
adjacency; each class induces a clique or an independent set and
between classes adjacency is uniform. Give each class one type.
Vertices with equal eligibility lists in any p-type representation
are twins, so at most 2^p classes result. This uses no symmetry
of the red graph.

Linear profile radius can be necessary for moves preserving the
target. Build a ring of a layers, with b vertices on each of two
sides in each layer. Blue edges form a complete bipartite graph
inside each layer. The only red edges biject the right side of
each layer to the left side of the next, cyclically. All layers
must use the same number i of blue edges since each interlayer
red matching covers equal numbers on its two sides. Every i from
zero to b is attained by using the same indices in each layer.
Take a disjoint second ring with a and b exchanged, b=a+1,
a >= 2. At target ab the equation ai+bj=ab allows only (b,0)
and (0,a). With two distinct types per layer the profiles differ
by b in maximum norm, linear in p=2(a+b). Giving first-ring blue
edges cost one and all others zero forces that jump to improve
the worse exact profile. This lower bound concerns exact-profile
moves, not the complexity of decision.

[sides.py](sides.py) uses NetworkX weighted matching and compares
small instances to direct enumeration with signed costs. It also
checks a multi-step case and the arithmetic of the two rings.
These are finite tests, not a formalization. The number of types
can be linear on general inputs.

