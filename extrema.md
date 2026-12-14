# Two local cycle bounds suffice for integer interpolation

Let A and B be specified minimum and maximum perfect matchings of an
undirected graph with integer edge weights. Write a and b for their
weights. Assume every single alternating cycle flip at A gains at most
P and every such flip at B loses at most Q. Put D = max(1,P,Q), with
nonnegative integer bounds.

**Theorem.** The conclusions of [Quadratic margins](integer.md) hold
under these two local promises. There is a computable d between 1
and D such that, on [a+320D²,b-320D²], an integer is attainable iff
its residue modulo d occurs anywhere. Decision and witness recovery
for every target take deterministic time N^O(D²) in input size N.

The first proof in [fermionoid's bounded-change note](https://github.com/fermionoid/deterministic-exact-matching/blob/f4415710f37af6d8bd70701f72655bafcb6008f6/research/bounded-change.md)
already explicitly permits bounds at just two extrema via an LCM argument.
Here we retain a period at most D and quadratic margins and search depth
under that same local hypothesis. The earlier proof in this repository
uses a bound at a mixed choice of sides of disjoint cycles. Such a
choice can lie far from both extrema. We remove that use below.
The [ordered shortcut test](anchors.md) is also unnecessary here.

## A representative that works before pruning

Let U be the full union of A and B, including common edges and all
zero-gain cycles. For any d >= 1 and any attained residue modulo d,
choose a perfect matching Y of this residue minimizing, in order,

    number of edges outside U, weight, number of edges outside A.

A component cycle of A symmetric-difference B is intact if Y contains
its entire A side or its entire B side. Call the other cycles broken.
Write g(C) for the gain from switching C from A to B. Each is
nonnegative and at most min(P,Q). Then

    w(Y) - a <= (d-1)P,
    sum over broken C of g(C) <= (d-1)(P+Q).

Also every intact cycle with gain divisible by d uses its A side.

Indeed, any d disjoint difference cycles with a fixed reference have
a nonempty subfamily whose flips preserve the residue, by comparing
d+1 prefix sums modulo d. For reference A each flip toward A cannot
increase weight by minimality of A applied to the reverse flip at A.
It adds no outside edge and strictly reduces distance to A. Thus
there are at most d-1 difference cycles in all, proving the first
bound. Resetting one intact B side of gain divisible by d gives
the same contradiction.

For reference B count only difference cycles containing an edge of Y
outside U. There are at most d-1, since a residue-preserving subfamily
would strictly reduce the first objective even if weight increased.

Remove all intact cycles on their full vertex sets and all common
edges used by Y on both endpoints. The remaining vertices T are
matched internally by all three matchings. Every remaining difference
cycle against B contains an outside edge, since the only cycles inside
U are entire component cycles. Common A,B edges missed by Y must stay
in T. Writing w_T for weight restricted to T gives

    sum of broken gains = w_T(B) - w_T(A)
      = [w_T(B) - w_T(Y)] + [w_T(Y) - w_T(A)]
      <= (d-1)Q + (d-1)P.

Both comparisons use flips in the original graph at the supplied
extrema. Retaining the full union in the first objective allows this
identity even when many gains will be discarded.

## Applying the lemma

Use Sections 2–4 of [integer.md](integer.md) unchanged. In detail,
prune the positive gains as in Section 3 there. The retained gains
are multiples of the resulting d. The lemma loses at most 2(d-1)D
of their mass, leaving every other retained cycle available from Y.
The discarded mass is at most 206D². The same subset-sum interval
argument fills the interior in every attained residue.

Guess at most floor(2(d-1)D/d) broken retained cycles. Fix the other
retained cycles to A. The minimum including fixed edges is still a.
Find weights up to (d-1)D above it by forcing at most 2(d-1)D edges
in the remainder and minimizing completions, using
[El Maalouly, Haslebacher, Taubner and Wulf, Theorem 9](https://arxiv.org/pdf/2506.22619).
For the correct guess a completion of the required weight occurs.
Subset-sum on the fixed cycles restores the target. Near either end
use the same forcing theorem directly with depth at most 640D².
No local promise is needed on a residual graph.

## Strict separation even with unique extrema

Use a two-rail ladder with 2m columns numbered from 1. Each column
has a blue rung and a private length-three path between the same
endpoints with colors red, blue, red. Along the rails both edges
starting in an odd column are red. At even starts one is red and
one blue. This is a simple bipartite graph of bounded degree.

The private path either uses both outer edges or its middle edge.
Taking the leftmost uncovered column therefore gives a tiling by
single columns of weight 0 or 2 and adjacent pairs of weight 2 or 1.
The unique minimum A uses only zero singles, the unique maximum B
only weight-two singles. Each changed tile contributes one separate
difference cycle against either extremum. Hence P=2 and Q=3 suffice.
Long lists of mutually separated rungs defeat any fixed ordered
shortcut parameter at A.

Compare the all-pairs tiling with the shifted pairs tiling having
zero singles at both ends. They differ on just the perimeter cycle.
Their weights are 2m and m-1. Thus a single flip elsewhere changes
weight by m+1, unbounded even though both local bounds are constant.

## Why one local bound does not imply this periodicity

For n >= 3 construct a bipartite graph as follows.
Make row and column copies of symbols x_i,y_i indexed cyclically
modulo n. Allow blue identities, both red directions between x_i
and y_i, and the directed circuit x_i to x_(i+1) with just one red
arc. Every nontrivial permutation cycle is a local transposition
or the whole circuit, since visiting y_i forces a return to x_i.
The latter circuit excludes all transpositions. Thus the spectrum is

    {0,2,4,...,2n} union {1}.

At the identity minimum P=2 suffices. For any fixed period d and
fixed margin, a central odd integer congruent to 1 modulo d exists
for sufficiently large n and is missing. So global residues cannot
describe the interior with period and margin bounded in terms of P
alone. Negating weights gives the symmetric obstruction. This does
not preclude another algorithm under a one-sided promise.

## Verification and limits

Run [extrema.py](extrema.py) with [integer.py](integer.py) and
NetworkX 3.x. The checker enumerates all red-blue colorings of K6,
500 seeded eight-vertex instances with signed weights, small members
of both families and an interior witness on a connected ladder.
The solver accepts specified extrema and assumes the local bounds.
It does not certify them or find favorable extrema among ties.
This is a human proof with finite tests, without Lean formalization.
The unrestricted polynomial-time problem remains open here.
