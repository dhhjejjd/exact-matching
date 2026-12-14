# A sharp depth barrier for excluding matching differences

The [hidden-cover isolation argument](cover.md) avoids ties on short
lists of differences. Can one justify progress merely from the
directions avoided, choosing each list after seeing the whole
surviving face? The following example requires logarithmically many
polynomial-size rounds even with this adaptive choice. The bound
concerns a proof strategy, **not** the cost of isolating with weights
chosen by the algorithm itself.

## Model and result

Start with a family of perfect matchings of one red count, identified
with incidence vectors. In a round the challenger lists d nonzero
differences of pairs in the current family. The responder chooses
any integer edge weights nonorthogonal to those differences and keeps
all current minima. A subface avoiding the listed pairs need not be realizable this way:
its direction span must also avoid the listed differences. We give
explicit weight ranges ensuring this stronger condition. The challenger sees all previous answers.
The aim is a singleton.

There are connected bipartite graphs on N vertices with an interior
target, every edge used at that target, for which forcing a singleton
requires

    sum over rounds i of log2(1+d_i) = Omega((log N)^2).

In particular any fixed polynomial cap on d_i requires Omega(log N)
rounds. The product of the list sizes plus one per round is therefore
at least quasi-polynomial. This is not a lower bound on their sum.

The same lower bound holds starting from an explicit proper face
of the target family. On that face O(log N) polynomial-size rounds
suffice. Even a prescribed list of exponentially many edge signings
can have zero signed total on a further subface after a low-budget
play. This last conclusion concerns a refinement, not every face
encountered in the play.

## Graph

Start with K_(3w,3w), w large, with rows and columns split into w
corresponding triples. Leave off-diagonal edges as they are. Replace
each of the 9w within-triple edges by its own layered network. Use
L=w layers of width w, a source row, a sink column, and all forward
arcs between successive layers, including the source and sink
boundaries. Split each internal state into an incoming column and
outgoing row joined by an idle edge. Each arc gives the edge from
its tail row to its head column. Thus N = 6w + 18w^3.

A network is idle or routes exactly one path. Indeed at each state
the incoming and outgoing arc usage agree, the network is acyclic
and the source has capacity one. Paths with the same endpoints are
different choices for a single macro edge. Global choices project
to permutations.

Number the first two rows 0 and 1. Color a macro edge red if it is
within-triple from row 0 or off-diagonal from row 1. For a network
put this color only on the source arcs. Everything else is blue.
Use target one. The first two rows must both go inside their triple
or both go outside. Each of counts zero and two is possible. Every
macro edge occurs at the target: even after prescribing a different
row, two inside columns remain for rows 0 and 1. If prescribing
one of these two rows, choose the other in the same category, then
complete arbitrarily. Every arc lies on some path and every network
can be left unused.

Forbid all off-diagonal edges to get the starting subface F. It is
a product of w independent three-row assignment families with private
path choices. The responder can also make this restriction in the
first round from the full graph, as detailed below.

## One round

Maintain F with complete transitions between layers of current width
u and current length l. A current state may stand for a fixed chain
of original states. Unused states take idle edges. The network
choices still have unique lifts. All restrictions below delete edges.

For a listed difference choose a network where its two paths differ,
allowing the empty path. Some state is used by just one path. If the
list was submitted before restricting to F, discard differences
already nonzero on an off-diagonal edge. Remaining nonzero differences
still have such a network, even if the two original matchings shared
some off-diagonal edges.

For small d, remove one such state per difference. Pad the deletions
to the same width in every layer, losing at most d states per layer.
Removing a state means forbidding its incident transitions and
retaining its idle option. At least one changed transition is lost
for each listed difference.

For a larger list choose an integer B >= 2 with B <= l and partition
into floor(l/B) consecutive groups of lengths B through 2B-1. Within
each group keep only a uniformly random permutation of transitions
at each boundary, independently. Do this in every network. Between
groups retain all transitions. Contract each resulting chain to a
state, preserving width u.

For a fixed difference, consider a group containing the changed
state. If the two paths coincide at some state in this group, then
at a merge or split inside it they use two different transitions
sharing a head or tail. Both are in the difference support, so at
least one is deleted. Otherwise one path uses a specified sequence
throughout the group disjoint from the other path. Its internal
transitions are all in the support. Each survives with probability
1/u independently. Therefore the probability that **no changed
edge is deleted** is at most u^(1-B). This argument tracks original
edges between the current chains. If d u^(1-B) < 1 a simultaneous
choice exists.

To implement the answer, give kept edges weight zero and each newly
forbidden edge an integer from 1 through d+1. Independent uniform
choices make any one listed dot product zero with probability at
most 1/(d+1), by conditioning on all but a deleted edge of nonzero
coefficient. Thus a legal digit exists. Its minima are exactly the
retained matchings. This proof would not work for arbitrary vectors
in the tangent space that are not actual matching differences.

## Budget

Let W = log2 w. Ignore empty rounds. Suppose the total charge is
less than W^2/40. Small rounds with d < sqrt(w) together remove
at most W^2 sqrt(w)/40 states per layer, so u >= w/2 for sufficiently
large w. Otherwise put x = log2(1+d)/W >= 1/2 and take

    B = 2 + floor(2x).

Since u >= sqrt(w), the strict union bound holds. Each length loss
factor is at most 2B and log2(2B) <= 8x. The product of these factors
is at most w^(1/5). In particular the scheduled B fits at each
step: the product including that step is already less than w.
At least w^(4/5) layers remain. Even after fixing one path per
network, the remaining family has 6^w matchings.

## Matching upper bound on F

On F use a union and independent-product circuit as in cover.md.
Describe a path by splitting its layer interval in half and taking
a union over the two boundary states, inserting their joining arc.
Keep the first and last states of each interval as gate indices.
Leaf choices include the idle edges for the other states in that
layer. Use separate fixed idle options for inactive networks, union
over the six permutations at each triple, and take the product over
triples. This is polynomial size with O(log w) union depth.

For clarity, in each round keep at each gate its lexicographic minima
under the preceding digits. A gate is live if it participates in
a surviving root derivation. Every one of its minimizing choices
extends using the same outside context, by independence of products.
Process unions bottom up by union depth. When the children have
unique minima, list differences between distinct surviving child
winners at each live union. These are actual root differences by
the common context. Any legal response leaves unique minima at
these unions if still live. Dead alternatives cannot reappear.
Products preserve uniqueness. This proves the upper bound and also
rules out polynomial-size, constant-union-depth descriptions of F
in this model.

## Signed refinement

After any such low-budget play, fix one retained route per network.
For any list of fewer than (3/2)^w edge signings there is a further
subface of 2^w matchings on which all listed signed target sums
vanish. The list must be fixed **before** choosing this refinement.

Indeed the terms factor over triples. Within a triple they are a
permutation sign times edge signs and a fixed sign. For a direct
check, replacing a macro edge by a path through l' original states
inserts those l' states into the permutation relative to their idle
assignments, multiplying the sign by (-1)^l'. The remaining signing
ratio is local to the chosen path. Thus over the six choices in a
triple each term has an odd number of negative signs. A uniformly
random pair of distinct choices has nonzero sum with probability at
most 10/15. Choose pairs independently across triples. The expected
number of surviving signings is less than one. Each selected pair
is a face by restricting to its union, since distinct permutations
on three letters differ by one cycle. This establishes the claim.
It does not imply that all coefficients at other weights vanish.

## Verification and limits

[layergame.py](layergame.py) enumerates small path pairs and permutation
restrictions, compares graph counts against macro counts, and tests
factorization and cancellation on actual lifted signings. No formal
verification is claimed. For context on isolation via faces see
[Svensson and Tarnawski](https://arxiv.org/abs/1704.01929).
The result only limits guarantees deduced from avoiding listed
matching differences. In particular a challenger allowed to choose
the digit itself could privilege a known matching immediately.
