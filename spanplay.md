# Arbitrary linear tests still require many isolation rounds

In the [difference-list game](layergame.md) only actual differences
of target matchings can be tested. Here we allow **any nonzero
rational vector** on the edges, including circulations that cannot
be differences of two matchings. The example and bounds change.

Start with all perfect matchings of a specified red count. In a
round a challenger specifies d nonzero vectors, after seeing the
entire history. The responder assigns integer edge weights having
nonzero dot product with every test, and keeps all current minimum
weight matchings. The goal of the challenger is a singleton.

**Theorem.** There is a family of connected bipartite graphs of
maximum degree three on N vertices, with an interior red target
and every edge used at that target, on which the optimal number of
rounds with polynomial-size lists is

    Theta(log N / log log N).

Here the upper bound uses lists of polynomial size and the lower
bound applies for any fixed polynomial cap. In fact the minimum
possible total charge, summing log2(1+d) over rounds, is

    Theta((log N)^2 / log log N).

The lower bound holds even if the responder must use weights in
[0,3d+1]. The game models guarantees inferred solely from avoiding
specified hyperplanes. It does not lower-bound isolation algorithms
that choose the weights themselves, or methods that inspect all
coefficients of an auxiliary polynomial.

## Construction

Take w large, B = ceil(log2 w), H = floor(log w / log(4B+2)).
Use w copies of the 3 by 3 assignment graph, with local row and
column indices 0,1,2. A directed arc from a row to a column denotes
a possible assignment. First subdivide arc 00 in each copy by a
state z. This gives ten base arcs per copy.

Replace every base arc by the following recursive two-terminal
directed network of height H. Height zero is one arc. One expansion
uses an entrance arc, B diamonds in series, and an exit arc.
Each diamond consists of two parallel routes of two arcs each,
with private intermediate states. Successive diamonds share their
boundary state. Recursively replace all 4B+2 arcs at the next level.

Turn each internal state, including z, into a column for arrivals
and a row for departures, joined by an idle edge. Each final arc
becomes an edge from its tail row to its head column. Add one link
from each z row to the next copy's z column, cyclically.

Inside a network, a state is either idle or has one selected incoming
and one selected outgoing arc. Acyclicity and the single entrance
force either an idle network or a single path. The stems ensure
that expansion does not increase the degrees at the old terminals.
Thus the graph is connected and subcubic, with size
O(w (4B+2)^H) = O(w^2) and at least w vertices.

Color two edges red: the initial entrance for 00 in copy zero and
the initial entrance for 01 in copy one. Use target one. The links
between copies are all used or all unused by balance in each copy.
Without them, each copy chooses a permutation and the corresponding
paths. With them, both halves of z are occupied externally, so 00
is forbidden in every copy. The red counts 0,1,2 are attainable
without links. Every within-copy edge is possible at count one:
one can prescribe the local permutation and routes, then adjust the
other distinguished copy if needed. Idle edges can be used by
avoiding the relevant assignment. All links can be used together
by choosing 01 in copy one.

For the lower bound start by forbidding links and fixing two
permutations and routes in the distinguished copies with total red
count one. These restrictions can be included in the first answer.
The remaining w-2 copies are independent. Every maintained family
will be all perfect matchings on a restricted edge set, already
of the target count.

## Why an arbitrary vector determines a route

Compressing the bottom j levels means choosing, independently for
each arc of the height H-j skeleton, one complete path through its
height j replacement and deleting the other transition edges there.
Retain the idle edges. This gives exactly the lifted skeleton family.

If the skeleton arc has indicator y, every selected route arc has
indicator y, the other arcs have indicator zero, and each new idle
indicator is either 1-y or 1. Thus on **differences and their linear
span**, an arc value a is repeated along its chosen route and zero
on the other arcs. It is readable at a fixed location independent
of the route, by following the entrance stems down to the first
final arc. All idle variations are determined by arc variations.
These statements compose, so after earlier compressions one can
read the current coordinates by a fixed projection.

Fix a nonzero rational test vector before the choices. If it lies
outside the current direction span it stays outside. Otherwise,
to survive in the new span its projected skeleton arc values cannot
all be zero. One such nonzero value, selected by a fixed ordering
from the stem readings, forces the entire random route in its own
replacement: the nonzero transition coordinates there are exactly
the route. If the readings are inconsistent survival is impossible.

The number of routes of height j is 2^p(j), where

    p(0)=0,    p(j)=B+(2B+2)p(j-1).

Indeed there are B branch bits and 2B+2 traversed child arcs.
In particular p(j) >= Bj. Uniform independent routing therefore
leaves any fixed nonzero test in the new span with probability at
most 2^(-Bj). There is no union over skeleton arcs.

## Prices and legal weights

Ignore empty lists. For d < sqrt(w), sacrifice at most d still-free
copies by fixing a complete matching in each. For each vector in
the current span choose a copy on which it is nonzero. This removes
all such vectors from the new span.

For d >= sqrt(w), compress the bottom

    j = ceil(log2(1+d)/B)

levels on all remaining copies. The preceding bound and the union
bound show that some choice removes all d tests from the span.
If W = log2 w and total charge is less than HW/8, fewer than w/2
copies are sacrificed for sufficiently large w, since each nonempty
list costs at least one and HW sqrt(w) = o(w). Also each large
round uses at most 3 log2(1+d)/W levels. The total consumed is
less than 3H/8. Thus the process cannot force uniqueness.

To realize a response, let U be the union of the retained matching
edges. The retained direction span consists precisely of vectors
supported on U with all vertex sums zero. Indeed the average of
the matchings is positive on U. Perturb it slightly in either
direction along such a vector and use bipartite perfect matching
polytope integrality. This step uses the fact that every perfect
matching supported on U is retained, not a general integrality
assumption for an exact-count slice.

Give edges outside U independent uniform penalties from 1 to d+1,
zero on U. Add to each edge the sum of independent vertex potentials
chosen once per vertex from 0 through d. The potentials add the same
constant to every perfect matching. Each test has either a nonzero
outside coordinate or a nonzero vertex sum, so by conditioning on
all but one variable its dot product vanishes with probability at
most 1/(d+1). Some assignment is legal and retains exactly the
desired family.

## Upper bound and signed refinement

For the upper bound use the union and independent-product argument
of [layergame.md](layergame.md). A network has an idle option and
an active family. In the active family the two stems are active and
the B diamonds are independent. In each diamond take a union over
its two branches: the chosen branch uses two active children and
the other two children are idle. Include the unused middle state's
idle edge. The idle family for a whole network is a single fixed
set. This describes the matching edge sets with polynomial size and
union depth O(H). At the top take a union over link status and the
constant number of choices in the two distinguished copies. Other
copies independently choose among at most six permutations with
their associated active networks.

Process live unions bottom up. When the child minima are unique,
list all differences of distinct surviving child winners. A common
outside context extends them to differences of full matchings.
Nonorthogonality leaves at most one winner at that union, and
independent products preserve uniqueness. This costs O(H) rounds
of polynomial list size, as claimed.

Finally, if t copies remain free, then for any given list of fewer
than (3/2)^t signings there is a further subface with 2^t matchings
where every listed signed sum vanishes. Fix one path per base arc.
In each copy the six assignment signs are permutation signs times
local edge signs, since path insertion changes permutation parity
by the number of inserted states. Their product is -1. A random
pair of permutations therefore has cancelling signs with probability
at least 5/15. Apply the independent pair argument of layergame.md.
This concerns the further subface, not the signed sum on the full
target.

## Checks and scope

[spanplay.py](spanplay.py) enumerates height-zero graphs for two
through four copies, checks a positive-height construction's degrees
and connectivity, counts small recursive route sets, and checks
projection multiplicities for two bundles over F3. These finite
tests do not formalize the rational-span argument. For context on
isolation by eliminating circulations, see
[Svensson and Tarnawski](https://arxiv.org/abs/1704.01929).
