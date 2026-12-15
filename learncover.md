# Learning conflict covers separately from matching search

We improve the [two-edge branching bound](turnrank.md) for finding
a cheapest perfect matching avoiding one prescribed additive group
sum, subject to a cost budget. Write H for the graph of oppositely
traversed conflicts defined there, and U for its nonisolated vertices
(these are edge indices in the input graph). Fix one minimum
reference matching M throughout. Let A consist of all affordable
perfect matchings, ignoring labels. Write

    rho = min over vertex covers X of H of affdim_Q(A restricted to X),
    p   = number of different restrictions of A to U.

Restrictions are binary indicator patterns. Deal with empty A and
an already valid M directly. Costs are integral and group operations
on the relevant sums are assumed efficient, as in turnrank.md.

**Theorem.** The deterministic time bound is

    min(2^rho, p) poly(input).

Neither H, nor a rank oracle for A, nor any parameter value is
needed. The previous bound was 4^rho times a polynomial. On a
connected red-blue family below, p is linear while the previous
depth search actually makes exponentially many calls. The latter
comparison is specific to that search.

## The cell oracle

A cell specifies present and absent nonmatching edges. Use the
fixed-reference walk routine of turnrank.md with just these
restrictions on the local extension tests. Its possible outputs are

1. a certificate of no avoiding matching in the cell,
2. a globally valid affordable avoiding matching no more expensive
   than any avoiding matching in the cell, or
3. an edge ef of H with both membership bits varying in the cell.

To recall the key points, an avoiding matching supplies an
alternating cycle of nonzero change and no greater excess. It
witnesses every first-edge plus consecutive-pair test on that
cycle. A minimum tested nonzero return is obtained by keeping
two distinct cheapest sums per walk state and length. If it has a
negative simple piece, use that piece. Otherwise use a nonzero
simple piece. Apply the update to two copies of M. An even split
gives output 2 by optimality of M and addition of the two labels.
At a vertex of an odd component with no surviving M edge, one
added edge enters and the other leaves. They were on the original
tested walk, each individually feasible in the cell, but mutually
exclusive. This gives output 3. See turnrank.md for details,
including the length bound and the treatment of negative costs.

The witness in output 2 may violate cell decisions. Once all cells
of a partition of A finish without output 3, the cheapest returned
witness is globally optimal. If all reject, no solution exists.

## Learn only encountered conflicts

Start with an empty list J of edges of H. Choose any cover X of J.
List all patterns of A on X by prefix search. Feasibility with
required and forbidden edges uses just ordinary minimum-cost
perfect matching after charging required edges and removing their
endpoints. The search has polynomial delay, including the first
and last steps. Run the oracle on every full pattern, keeping the
best witness. Upon output 3 add the conflict to J and restart.
Neither endpoint could have been in X, where the bits are fixed.
Thus each conflict is new. There are at most quadratically many
restarts in the input edge count.

Taking X to be both endpoints of every learned conflict already
gives the p bound since X is contained in U. A second strategy
gives the rank bound.

## A sample suffices to choose a cover

Keep an initially singleton sample S containing M. For fixed J
find a cover X of minimum affine projection dimension **on S**.
To do so form the matrix of sample indicator differences from M,
with columns indexed by the endpoints of J. Projection dimension
is the rank of the selected columns.

Try rank limits starting at zero. Maintain independent chosen
columns and take for free all columns in their span, including
zero columns. If this closure covers J, return the closure.
Otherwise branch on the two endpoints of an uncovered edge,
adding one column and increasing rank by one. Stop a branch if
this would exceed the limit. A cover within the limit must
contain an endpoint, so following its choices never exceeds
its rank. This proves exactness. Through the first successful
limit r the work is O(2^r) times a polynomial. Always r <= rho
because S is a sample of A and J is a subgraph of H.

Now enumerate the full patterns on X as above. Before calling
the cell oracle, check if the pattern belongs to the affine hull
of S restricted to X. If it lies outside, insert its witnessing
matching in S and restart. This raises the sample dimension even
on the full graph, so there are at most as many such restarts
as graph edges. Keep S across conflict restarts as well.

Before the first outside pattern there are at most 2^r patterns.
Indeed projection onto r pivot coordinates injects that affine
space into r coordinates. It is important to search **all** of X.
Taking just one feasible extension per pivot assignment could
miss an outside pattern with the same pivot values. With exact
rational elimination on binary differences, all rank tests have
polynomial bit complexity. This proves the second bound. Interleave
the two deterministic strategies to get the minimum bound.

The same sampling argument with all of H supplied, skipping the
cell calls, computes an actual minimum-rank cover. At termination
every pattern on X lies in the sample hull, so its true rank
attains the sampled lower bound. H itself can be constructed in
polynomial time by the two visit bits in turnrank.md.

## A separation on a connected graph

Let m be odd and at least seven. Use cost one for red edges and
zero for blue. Forbid even parity and take budget m-1. Start
with a blue edge xy. Attach m disjoint blocks and one bipartite
graph to these same two vertices. All components after deleting
x and y have even order. A perfect matching therefore uses xy
or connects x and y to the **same** component.

Each block consists of two pentagons T and V with cyclic labels
0 through 4, a bridge between their zeros, edges from x to T1,T4
and edges from y to V1,V4. Color just T01, x-T1 and the two y
attachments red. When inactive the block has a unique matching,
the bridge and the edges 12,34 on each pentagon. When active,
choose one attachment at each side. Exposing 1 leaves 40,23,
and exposing 4 leaves 01,23. Thus there are four possibilities
and each costs two.

For the bipartite part use the ring flow idea of [laps.md](laps.md).
There are m stations in a cycle, each with two rows and two
columns. Put in all blue row-column edges within each station and
all red row-column edges between neighboring stations in both
directions. Join x to one row and y to one column at station zero
by red edges. Even upon using these attachments each station has
equally many remaining rows and columns. Across every boundary
the forward count minus the reverse count is therefore the same
integer z. The interstation cost is m|z| plus twice the sum of
the smaller directional counts. Odd cost requires at least m.
One forward edge per station with internal completion attains m.

Thus the minimum is zero, the least odd cost is m, and every
edge occurs within budget. For an interstation edge take a
reverse edge and complete internally. The ring attachments can
be used together with internal completion. The block claims
follow from the four choices. Even the zero-cost family has at
least 2^m matchings.

Every minimum M uses xy, the inactive blocks and internal ring
edges. On a tested closed walk, passage through the matching
edge xy uses consecutive attachments. The local tests force
them into the same component, also across the closing seam.
A walk consequently stays in one component together with x,y.
The ring with x,y and xy is bipartite. Such a walk cannot traverse
edges in opposite senses at a common vertex, since all its states
lie on one side. Thus U uses only block and block-attachment
edges, and **p <= 1+4m**.

Each untouched block admits the cyclic list of added edges

    T23, T40, V01, V23, V40, T01.

The states before these additions are T2,T4,V0,V2,V4,T0.
The cost is one. With T23 as first edge every consecutive pair
together with T23 is witnessed by some active choice in this
block. Indeed no pair demands both 01 and 40 on one pentagon.
T40 and T01 traverse T0 in opposite senses, and likewise for
V40 and V01. Hence the four active choices are distinguishable
on U and **p = 1+4m**. Any cover must select at least one of
01 and 40 on each pentagon. On those 2m selected coordinates,
activate a single block and choose to hit just one of its two
selected edges. This realizes every unit vector relative to M.
Conversely take 01 and the attachment at 4 on every pentagon.
They have identical indicator bits. The remaining nonmatching
edges in one block are pairwise disjoint and no conflict crosses
blocks. This is a cover of rank 2m, so **rho = 2m**. This cover
has just 1+3m patterns.

### Cost of the earlier depth search

Consider the precise present-first, two-pivot iterative depth
search of [turnrank.py](turnrank.py). A path of j absence decisions
leaves at least m-j untouched blocks. As long as one remains, the
displayed odd walk is still witnessed by activating just that
block with internal ring completions. No globally valid answer
exists. The oracle therefore has to report a conflict.

In fact each pivot permanently eliminates one block from the odd
walk search. For a closed walk in the block write a,b,c,d,e for
the added multiplicities of T01,T23,T40,x-T1,x-T4, with primed
letters for the other pentagon and its y attachments. The added
degrees at the ends of every M edge agree. Hence

    a+d = b = c+e,    a'+d' = b' = c'+e',
    a+c = a'+c',      d+e = d'+e'.

Adding gives 2b = 2b'. The cost is a+d+d'+e' = b+d+e.
Edge 23 has no incident nonmatching competitor on either side.
Any pivot therefore fixes, if this block is active, the choice
on one pentagon. Each added edge must have a feasible extension.
On that side either 01 and the attachment at 4 disappear, or
40 and the attachment at 1 disappear. The equations give d+e=b
in either case, also when it was the primed side that was fixed.
So the block can now contribute only even walks. The bipartite
part cannot give an affordable odd return either, since splitting
it would give a globally valid answer.

Presence also rules out activation of all other blocks, so each
presence call rejects immediately. Absence leaves every untouched
block available. With h untouched blocks along an absence path,
depth h suffices and every smaller depth returns unknown, by
induction from h=0. Indeed for insufficient positive depth both
pivots must be tried and both absence calls return unknown.
The depth m-1 iteration therefore has at least 2^(m-1) leaves.
The bound concerns this recursion without memoization. It does
not apply to general algorithms or even to all ways of choosing
subproblems on these graphs.

## Use and checks

As in [oddhit.md](oddhit.md), polynomially many integer normal
queries now compute the affordable affine hull with the same
parameter bound, since H ignores labels. Combined with the
layout result of [masksign.md](masksign.md), counting all red
totals through the budget takes

    (min(2^rho,p) + 2^O(k^2)) poly(input),

where k is the branch-width of the affordable difference space.
The two costs add because the hull is obtained once before the
layout search. No polynomial upper bound on these parameters
is proved for general Exact Matching. The parity example concerns
matching existence, without identifying signed coefficients
from support.

Run `python learncover.py` and `python turnrank.py` with NetworkX
3.x, SymPy, double.py and oddhit.py. The new code implements the
two strategies separately. It compares both with enumeration on
105 instances, checks pattern listing and 50 small rank-cover
optimizations, and tests the pentagon choices and ring costs.
The actual old and new searches are compared on one to three
blocks without the ring, and the ring is enumerated separately
at lengths three and five. The general separation is proved by
hand. Layout search and formal verification are outside these checks.

