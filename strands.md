# Which two-layer linkages survive cancellation?

We continue the two-suffix model of [densecut.md §4](densecut.md).
There are three distinct questions: whether a single monomial
survives, whether a specified minor is nonzero, and whether ordinary
time expansion works universally on a prescribed set of input types.
A cancellation in the first question need not force one in the second.

**Results.** The absolute coefficient of a linked monomial is zero
or a power of two, computable in polynomial time given one linkage.
A minor is nonzero exactly when it has a linkage avoiding a certain
paired cycle, equivalently one with an acyclic choice graph. We also
give a forbidden-cycle characterization of universal exactness.
These are existence criteria. We do not have a polynomial search
algorithm for the unrestricted linkage certificate.

## 1. Compressed model

Each node of an acyclic network has a positive gap g and two copies,
low and high. Internal arcs preserve the gap, go between like copies
and use the same independent variable in both layers. An entry
of type (a,a+g) goes from slot a to a low node or from a+g to its
high copy, again with a shared variable. Distinct base arcs have
independent variables. Prescribed exits are individual node copies.
Use a private final arc per exit. Fix equally many distinct slots
and exits. The matrix entries are path sums between them.

This is the prefix minor after cutting at unique suffixes in
densecut.md. Collapse unique prefixes into the entry weights,
and expand any forced singleton rows first. Interior arcs preserve
the ordering of the two remaining times and their difference.
In reverse, a private input prefix of delay a and exits of delays
zero and g realize an isolated two-layer node. Weights of private
continuations are harmless row factors. As in [timelift.md](timelift.md),
these DAGs give bipartite deletion coefficient examples. To pass
back to the full transfer matrix, select cut arcs independently
linkable downstream and apply the criterion here to their prefix
minor. Distinct cut subsets have distinct cut monomials.

By exchanging intersecting tails in a determinant, only
vertex-disjoint path families in the expanded graph remain.
Call such a family a linkage. Fix one and its base arc multiset,
including the entry arcs. The multiplicities are zero, one or two.

## 2. Strands and choices

Make an auxiliary graph whose vertices are the singly used arcs,
including final arcs. At a once-visited node join the incoming
arc to the outgoing one. At a twice-visited node treat the two
sides separately. On either side join the two arcs if they are
singles. A doubled arc already occupies both layers and needs
no join. The joins at one visit enforce equal layers. Those at
two visits enforce opposite layers.

The components are paths and cycles, called strands. A strand
meeting a final arc is fixed. Every other strand can be flipped
as far as internal constraints are concerned. A cycle has an even
number of opposite joins, since following it reverses direction
at exactly those joins. A free path joins two entries and has
an odd number of opposite joins. It therefore joins one low
entry to one high entry of the same gap.

For a free path with occupied slots a and b+g, respectively,
make the two **choice arcs**

    a -> b,                 b+g -> a+g.                       (1)

Call them mates. They describe the alternative source for each
layer. They do not join the low and high slots of the same entry.
There is at most one outgoing arc per occupied slot. A target
of a choice arc can lie outside the prescribed slots.

Keeping the monomial fixed, flipping a free path switches both
choices. To preserve the starting slots the switched choice arcs
must form a union of directed cycles. Indeed each switched start
must be filled once and no other start may be filled. Conversely
this condition suffices. Cycles in this functional graph are
vertex-disjoint, with loops allowed.

## 3. Exact coefficient for one monomial

Join two directed cycles when they contain mates. Pin a cycle
if any mate of one of its arcs is off all cycles. Each connected
class with no pin may be switched as a whole. Every pinned
class stays fixed. Let f count unpinned classes plus the internal
cycle strands. Then the absolute coefficient is

* zero if any unpinned class contains an odd number of directed cycles,
* 2^f otherwise.

To prove the sign rule, distinguish doubled arcs by their two
layers. For any new assignment the local bijections from incoming
to outgoing occurrences determine the linkage uniquely, since the
graph is acyclic. At a twice-visited node the local bijection
changes parity once per flipped opposite join there. Single
visits preserve the bijection. Multiplying local changes gives
the internal sign, as each transposition exchanges two path
continuations. It is negative once per flipped free path and
positive for each cycle strand.

For k flipped free paths, the starting-slot permutation on
entry occurrences is the permutation from the switched choice
arcs composed with k transpositions: after (1) the low and high
entries exchange roles. The k transpositions cancel the internal
sign. If c directed cycles switch, the net sign is therefore
(-1)^(2k-c)=(-1)^c. This gives the formula by summing independent
binary choices. It also shows why simply counting linkages can fail.

## 4. A certificate for a minor

Call a single directed cycle closed under mating if every arc in it
has its mate on the same cycle.

**Theorem.** The following are equivalent.

1. The specified determinant is nonzero.
2. Some linkage has no directed cycle closed under mating.
3. Some linkage has no directed choice cycle at all.

A closed cycle is an unpinned class of size one, so the coefficient
formula proves 1 implies 2 and 3 implies 1. The remaining implication
allows changing the base monomial.

Choose a directed cycle which is not closed under mating. Switch
just the choices on that cycle. For any pair wholly on the cycle,
flip its path as before. For a split pair, use the newly selected
entry twice and the abandoned entry zero times. Along its strand
propagate this choice: preserve multiplicity through equal joins,
and alternate zero with two at opposite joins. The odd number of
opposite joins gives exactly the required endpoint multiplicities.
Thus once-visited nodes on this strand become unused or have a
double on both sides. At a twice-visited node a modified side
still supplies one occurrence per layer. The two sides may be
changed independently. Fixed exits are untouched, and the chosen
cycle permutes the starting slots. These local data yield a
linkage by acyclicity.

No new single arcs appear. The modified split strands disappear,
and every other strand keeps its joins. In the choice graph the
wholly switched pairs reverse, while split pairs disappear on
both sides. At least one cycle edge disappears. The old cycle
vertices can now only point along the reversed cycle or have no
outgoing arc, so they cannot be part of a new cycle. Elsewhere
edges were only removed. Every remaining cycle is an old one
with unchanged mates. Iteration removes all cycles in polynomial
time from any witness of 2.

For example, take six private nodes. A triple (a,b,g) gives a
node with two entries of bases a,b, gap g, and both copies as
exits. Use

    (2,0,1) (12,10,1) (22,20,1) (0,1,12) (10,11,12) (3,2,18).

Choose base a low and base b high at every node. The choice
cycles are the three translates by 0,10,20 of 0→1→3→2→0.
They form one unpinned class. This monomial cancels, but no
individual cycle is closed. The determinant is nonzero.

## 5. Universal criterion for an allowed set E

Consider networks using only entry types from a specified set E
of ordered pairs (a,a+g), with arbitrary repetitions. Time
linkage detects nonzero minors in every such network exactly
when the following configuration is absent:

* a simple directed cycle of slots whose arcs partition into
  pairs (1), with both (a,a+g) and (b,b+g) in E for each pair.

Absence suffices by Section 4. For necessity realize every pair
by a separate private node with two entries as in the example.
Take both exits at each node. Each exit row has the two possible
slots of its choice arc. The cycle gives exactly two determinant
assignments. They use the same entry monomial, taking each entry
once, and differ by a cycle of even length. Thus the determinant
vanishes although all rows are linkable. In particular the same
criterion characterizes universal equality of rank and maximum
linkage size.

For a finite test one can require distinct entry types in the
obstruction. Take a shortest obstruction. A repeated type must
be used once low and once high, by distinctness of the starting
slots. It then occurs in pairs

    x -> b, b+g -> x+g,       c -> x, x+g -> c+g.

Shortcut x and x+g to obtain the pair c→b, b+g→c+g.
These are two disjoint shortcuts: equalities of their four
outer vertices would give a loop, a repeated predecessor or
successor, or a proper subcycle of the original simple cycle.
More explicitly, b=c would give two separate digons, and
b=c+g or c=b+g would repeat an incoming or outgoing slot.
The removed slots cannot equal outer ones by the same
predecessor and successor conditions. This contradicts minimality.

Orient the selected entry types from occupied slot to alternate
slot. The resulting signed indicator is in the kernel of the
augmented incidence matrix of densecut.md: endpoints balance,
and every pair uses its gap once in each direction. Enumerate
ternary values on free columns after row reduction, recovering
the pivot values. Keep nonzero ternary vectors with distinct
starts. Pair rises and falls bijectively within each gap and
test whether (1) gives one cycle. This is a finite exponential
test, with 3^nullity candidates before pairing. Linear independence
from densecut.md is sufficient but not necessary. For example

    (0,1) (1,3) (3,7) (6,7) (4,6) (0,4)

has the balanced traversal 0→1→3→7→6→4→0. Up to reversal this
is the only nonempty balanced traversal with distinct starts.
The unique within-gap pairing gives two choice cycles, not one.

## Verification and limits

[strands.py](strands.py) compares the predicted absolute coefficient
with a signed sum over all path tuples, including intersecting ones.
It also compares the existence certificate against every reached
slot minor in small examples. These checks are not formal verification.
The certificate can be checked efficiently once a linkage is given.
Efficiently finding a qualifying linkage and general deterministic
polynomial-time Exact Matching remain open here.
