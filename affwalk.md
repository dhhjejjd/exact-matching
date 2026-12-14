# An affine filter for Exact Matching on general graphs

A walk can use both endpoints of the same reference pair. The
[temporal frontier](mate.md) remembers earlier visits to prevent
this. Instead, impose one parity vector at the end and propagate
necessary linear conditions in both directions. On the connected
two-gate family of that note, the temporal width is linear and the
new dimension is at most eight, even with a dense set of additional
edges. There is also a linear lower bound for the new dimension on
other inputs.

**Result.** Given a simple graph on 2n vertices and a reference
perfect matching M, the algorithm below computes the support of
red counts and recovers witnesses in deterministic time
2^d poly(n). The dimension d is computable in polynomial time
before enumerating any subsets. There is a second encoding for
targets of parity opposite M, with its own d. Neither bound uses
an odd-girth parameter. M can be found first by ordinary matching.

## Path encoding

Pair i has states 2i and 2i+1, the former positive. Write u* for
the other state. Each edge uv* gives both arcs u to v and v* to u*.
The arc carries its edge's red bit and the unit vector of its tail
pair in F_2^n. Its relative parity bit is its red bit XOR that of
the tail's M edge. M supplies loops.

Build a DAG for the following choices, with a counter of total
arcs used, capped at n. Each walk starts at the positive state of
its least pair and uses only larger pairs internally. Close upon
returning to the starting state. Forbid internal loops and any
other visit to the starting pair. Between walks choose strictly
increasing starting pairs. These choices cost zero and carry zero
vector. Use a common sink immediately upon closing at total length
n. A node within a walk records the counter, root pair and current
state. Between walks retain just the counter and last root.

In the opposite-parity version pick a distinguished first walk.
Allow any positive root and any internal pair other than the root.
Require odd relative parity on closure, using one bit in the node.
Reset the ordering constraint and continue with the ordered walks
above. Include the phase in the node. At output retain only red
counts of the requested parity. A perfect matching of that parity
has an odd component, so it has this representation. A matching
may now have several representations.

Require the sum of the path's vectors to be the all-ones vector.
Each pair then occurs an odd number of times as a tail. There are
exactly n tails, hence each occurs **once**. Each visited state
contributes itself to the outgoing edge and its mate to the
incoming edge, giving a perfect matching. Conversely, superposing
a perfect matching with M gives alternating cycles, with doubled
edges for common pairs. Orient each to use the positive state at
its selected root. These give precisely the required walks.
The parity sum of the relative bits is the change from M.

## Filtering without cancellation

This uses the past/future viewpoint of linear-code trellises
(see [Forney's notes on trellis representations](https://ocw.mit.edu/courses/6-451-principles-of-digital-communication-ii-spring-2005/bb895c1dee9ce0b39d6846e0aa984981_MIT6_451S05_FullLecNotes.pdf#page=131)).
Here the path sets can be nonlinear. We use affine spaces only
as outer approximations.

At each node v first take the affine hull A(v) of all prefix
vectors by a forward pass: initialize the source to {0}, then
take the affine hull of the union of incoming translated spaces.
Allow empty spaces. Intersect the sink with {all ones}. In reverse
order intersect each A(v) with the affine hull of the union of
outgoing neighbors' spaces translated back by their arc vectors.
Repeat forward and backward intersections to stability. In a
forward refinement also intersect with the old space. Each strict
change decreases dimension, counting empty as -1. Thus polynomially
many passes suffice. In homogeneous coordinates use (1,x) and
ordinary spans, discarding intersections with no leading one.
Translations act linearly by (b,x) to (b,x+b times the arc vector).

Every prefix on a successful path survives by induction on updates.
The final A(v) is contained in both the original prefix hull and
the all-ones translate of the suffix hull. Define d as the maximum
nonempty final dimension, or zero if all are empty.

Now propagate actual prefix vectors, keeping one bitset of attainable
red counts per vector. Translate the vector, shift the bitset by
the edge cost, discard vectors outside the destination space and
combine by Boolean OR. One can also reject a repeated pair immediately.
Store a predecessor per attained count for recovery. There are at
most 2^d vectors per node. This proves the bound. No cancellation
between different matchings can erase support. In particular we
never sum the number of walks modulo two.

## A structural upper bound

Keep the nonloop state arcs occurring on any source-to-sink DAG
path before the parity-vector test. On this directed graph take
the binary circulation space (kernel of the incidence matrix)
and let C be its image under summing outgoing arc bits by tail
pair. Then d <= 2 dim C.

Indeed, differences of two nonloop walk prefixes with fixed
endpoints are circulations. So are whole closed nonloop walks.
At a node in the distinguished walk this bounds the prefix
dimension by dim C. In the ordered phase split the indices just
before the current root, or just after the last completed root
between walks. At the reset all indices are on the later side.
Any singleton loops in the prefix lie on the earlier side and
those in the suffix on the later side. Discarding these loops,
prefix differences project from circulations, since any unfinished
walk has fixed endpoints. The same holds for suffix differences.
Consequently on later coordinates the prefix directions are
restricted to the projection of C, and on earlier ones the suffix
directions are so restricted. Adding these two dimension bounds
proves the claim. Only nodes on source-to-sink paths matter.

## Separation from temporal width

Use the opposite-parity encoding and the two-gate construction
in [mate.md](mate.md), with 2m ring pairs, m >= 5, and two extra
detour pairs. The gates are {0,1} and {m,m+1}. For a=0,m the
interior indices are a+2 through a+m-1. Optionally add every
backward arc i to j between positive interior states in the
same interval with i-j >= 2, together with its mate reverse.
Color it red exactly when j=2. This adds quadratically many edges.

Within a transit these new labels preserve the parity of crossing
the boundary between 2 and 3: on the first interior give state
2 potential one and the other interior states and detour zero,
and use the same potentials on mates. Labels there are differences
of potentials. On the second interior all are zero. Internal closed
walks are even. Switches within a single gate also have even total
parity on closed walks. A walk leaving a gate for a transit can
only finish that transit at the other gate: the extra arcs never
reach a gate and preserve sign. Thus an odd closed walk still
requires at least two transits and two gate arcs. Its minimum
length is 2m as before. A backward arc adds at least three steps
over a monotone transit, by net displacement, in either orientation.
It cannot occur on an odd walk of length at most n=2m+2.
The original mixed walks witnessing linear temporal width remain,
so the lower bound in mate.md persists.

Set aside six coordinates, the four gate pairs and two detours.
Consider a node within the distinguished walk that can reach the
sink. All prefixes there can be completed as DAG paths, ignoring
the all-ones test, so none uses an added backward arc. Compare two
prefixes with the same root and current state. Their difference
of arc counts has zero divergence at every state. Along each
interior, in each sign separately, the difference of outgoing
counts is constant: conservation propagates it along the chain,
and the two branches at a detour sum back to the same flow by
conservation at its extra state. This holds even if the common
endpoint is on the detour. Internal loops are forbidden. Reducing
modulo two and adding the signs leaves at most one direction per
interior. Hence the prefix dimension is at most 6+2. Dead nodes
are removed by the reverse pass.

At a later node the distinguished walk already consumed at least
2m arcs. Remaining walks have length at most two. Outside the six
coordinates the only possible such walks are loops: no backward
arc undoes a single step. Completed distinguished walks again
have constant tail parity on each interior by conservation.
At a boundary after root r, all remaining loop indices exceed r.
Within a walk rooted at r, use the cut just before r instead,
since any nonloop short walk uses only gate pairs. At the reset
use the empty initial segment. On the earlier interior coordinates
the suffix has no variation. On the later ones the prefix varies
in at most two directions from the distinguished walk. Intersection
therefore gives dimension at most eight throughout. This argument
already applies after the first reverse pass.

## A limitation even after convergence

Take the complete graph, n >= 5, with only edge {0,3} red.
In the distinguished walk start at state 0, go to state 2,
then visit any fixed-size subset of pairs 2 through n-2 in
increasing order using positive states, then reach state 2(n-1).
Continue through the remaining pairs positively and return to 0.
All these are valid one-red solutions. At the indicated common
node, choose subset size floor((n-3)/2). Their prefix vectors
span an affine space of dimension n-4: swapping one chosen and
one omitted coordinate generates the even subspace on n-3 bits.
Every refinement must retain them. Even the actual prefix table
can therefore be exponential. This is a limitation of this
encoding, not a lower bound on Exact Matching.

[affwalk.py](affwalk.py) computes support and both dimensions
(after one reverse sweep and at convergence). It compares with
ordinary undirected subset recursion, tests both gate variants
and checks the clique lower bound. The code omits predecessor
storage. These are finite checks and no formalization is claimed.

