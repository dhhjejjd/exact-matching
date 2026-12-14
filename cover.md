# Isolating a target without knowing its cover

The [reciprocal test](reciprocal.md) controls sign-changing primitive
directions globally. Here is a different promise under which a short
deterministic list works, even if **every** signing has exponentially
many such directions. The algorithm does not need to find the pieces
of the cover. It isolates one matching and allows cancellation at all
other weights.

## Two stages

Index the m edges from 0. Let F be the incidence vectors of perfect
matchings with the requested red count. Suppose F is the union of at
most s families F_i. Suppose the convex hulls of the individual F_i
have altogether at most b distinct unoriented edge directions. We
count a repeated direction once. No assumption is made on the number
of directions in the convex hull of the union. The pieces may overlap.

**Claim.** Given just the graph, target and bounds b,s, decision and
witness recovery take deterministic polynomial time in the input size,
b and s. More generally it suffices that some b directions hit every
exposed face of conv(F) with more than s vertices, meaning that such
a face contains two distinct vertices differing in a listed direction.

To see the generalization, if more than s vectors tie for the minimum,
two belong to the same piece. Its minimizing face has positive dimension
and thus contains an edge. All vertices of that edge are among the
global winners. No direction list is needed.

Assume m,s positive, treating empty cases directly. Take primes p,q
just above max(1,(m-1)b) and max(1,(m-1) binom(s,2)), respectively.
Use all p q weight vectors

    w_i = (1 + m(q-1)) (a^i mod p) + (c^i mod q),
    0 <= a < p,    0 <= c < q,

with zeroth powers one. For each listed direction that occurs, a
difference vector has entries in {-1,0,1} and defines a nonzero
polynomial of degree at most m-1 over the first field. Thus some a
avoids all the roots. At this a, equality of first digit sums as
integers cannot occur along any listed direction. The minimizing
face has at most s vertices. Apply the same argument to their pairwise
differences over the second field to obtain c. The radix makes the
second digit a strict tie breaker. For nonempty F a unique minimum
results. This proof chooses c conditionally, while the actual list
is independent even of the graph apart from its size and the bounds.

Use one variable for the red count and another for w in a skew
adjacency Pfaffian. At the isolating trial the lowest weight at
the target has coefficient +1 or -1. No converse assertion about a
zero coefficient at an individual trial is needed. The degrees are
polynomial by Bertrand's postulate. Exact interpolation and Pfaffian
expansion recover a witness as in [the earlier note](reciprocal.md).
Use the successful coefficient for recovery, since arbitrary edge
deletions need not preserve the promise. Outside the promise a hit
remains valid but an all-zero list is inconclusive.

## An interior slice separating the two direction bounds

Start with the nine edges of K_(3,3). Replace each by a chain of
t stages, t positive and even. Each stage consists of two internally
disjoint three-edge paths between its terminals. Consecutive stages
are joined by a single connector edge between their respective end
and start terminals. Only the first and last terminals of a chain
are original vertices. Color the first edge of the second path in
each stage red and all other edges blue.

A stage either uses both middle edges (off), or both outer edges of
one path and the middle edge of the other (on). A connector is used
exactly when both adjoining stages are off. Thus the state propagates,
and the on chains are a permutation of the original three rows.
The connected bipartite graph has 54t-12 vertices and maximum degree
six. All edges are allowed.

At target 3t/2, each of the six permutations gives a piece with
exactly 3t/2 of its 3t binary choices set. Its convex hull is an
affine image of a hypersimplex. More directly, two configurations
differing by more than one swap cannot be adjacent: exchanging just
one opposite pair of choices between them gives two other vectors
with the same midpoint. Hence b <= 6 binom(3t,2) and s=6 suffice.

Now fix **any** signs. For each of the nine chains independently
choose one route string containing t/2 red choices. There are
D = binom(t,t/2) choices per chain. Use these routes when the chain
is on. The six permutations give six target matchings. Their signed
terms have both signs. Indeed, relative to the bipartite determinant,
a transposition of two assigned columns exchanges one cycle of length
4(4t-1). Each on versus off path contributes its three edges and
each connector contributes one. The half length is even, so this
reverses the ordinary determinant sign. Additional edge signs factor
as a common off-state sign times one on/off ratio per selected chain.
Each chain is selected twice among the six permutations. Their six
term signs therefore have product -1.

Any two different permutations of three differ on a single cycle.
The lifted opposite-sign pair thus differs on a single alternating
cycle as well, necessarily primitive. Its edge difference records
all route strings on at least four chains. One such direction can
therefore account for at most D^5 of the D^9 assignments. Every
signing has at least D^4 distinct reversing primitive directions.
This separates the promises, not the empirical success rates of
individual weight tests.

## More than two stages

The same list argument works for a hidden circuit of families of
edge sets. Leaves are singletons. Gates take unions or independent
products on disjoint edge supports, with a product forming every
union of one choice per child. Suppose at most d union gates occur
along any path, and B bounds the sum of binom(fanin,2) over union
gates. No disjointness between alternatives of a union is required.

Use one new digit per union level with prime above max(1,(m-1)B)
and radix 1+m(p-1). Inductively each nonempty child already has a
unique minimum for the preceding digits. Products preserve this.
At a new union level avoid ties among distinct child winners at
each gate simultaneously using the root bound. Identical edge sets
in different children count as one. New digits preserve earlier
strict comparisons. Enumeration takes p^d trials with weights below
the radix to power d. Thus fixed d and polynomial B suffice, without
being given the circuit. For background on iterative isolation in
a different setting see [Gurjar, Thierauf and Vishnoi](https://eccc.weizmann.ac.il/report/2017/127/).
No general polynomial bound on these hidden descriptions is asserted.

## Finite checks

[cover.py](cover.py) enumerates the actual graph at t=2,4, tests the
blind weight list on the resulting 120 and 5544 target matchings,
checks all 512 macro signings and samples 32 expanded signings at
t=2. It tests isolation by enumeration, not a polynomial-time
Pfaffian implementation. No formal verification is claimed.
