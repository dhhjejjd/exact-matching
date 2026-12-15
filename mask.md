# Hiding an arbitrary Exact Matching instance from projected face tests

The [width examples](width.md) use subset-sum no-instances.
Here the hidden problem can be any simple red-blue graph, the
construction is deterministic, and the obstruction survives
logarithmically many edge decisions. Unlike the [floor test](floor.md),
the statistics may vary arbitrarily among matchings of equal cost.

**Theorem.** Given an even-order input on n >= 4 vertices, construct
in deterministic polynomial time a connected simple matching-covered
red-blue graph on N vertices and a shift b. For each 0 <= k <= n/2
its perfect matchings with b+k red edges are in bijection with
the input perfect matchings with k red edges.

For some absolute c>0 and all sufficiently large n, prescribe any
at most c log N edge bits admitting a completion of any weight.
For **every** integer edge-statistic matrix B with at most

    c sqrt(log N) / log log N

rows, project the surviving matchings to (red count, B). Take
the intersection of the projected convex hull and the affine
integer lattice of the projected matchings at count b+k. These
candidates are nonempty and are not contained in any proper face
of the projected hull. Thus [projected face filtering](slice.md)
makes no progress, even with repeated adaptive choices of B
within the row bound. In fact a single relative interior point of the pinned
polytope survives the intersection of all convexified pullbacks
defined below. This gives no general running time lower bound. The construction itself has visible switches.

## 1. An isolated subset with spread

Use an even m of order log n, starting at the next even integer
at least 8 log2 n. Put M=4^m, H=4n² and epsilon=1/100000.
Choose m lengths a_i in [M,2M) with both properties:

* The sum b of the first half differs by more than H from the
  sum of every other subset.
* For each nonintegral rational t of denominator at most 2M,
  the sum of distances ||t a_i|| to the nearest integer exceeds
  epsilon m.

Here is a deterministic version of the spread argument in width.md.
Start with independent uniform choices. Count a bad event for
each competing subset within H, and for each reduced fraction
modulo one with at least 99 percent of its distances at most
1/1000. Avoiding all events suffices. The expected first count
is at most 2^m (2H+1)/M by exposing one differing coordinate last.
For denominator q >= 256 the probability of a small distance
per coordinate is at most

    (2q/1000+1)(1/q+1/M) <= 0.018.

Thus the expected large-denominator count is at most
4M² 2^m (0.018)^(0.99m), tending to zero. For 2 <= q < 256
a small distance means divisibility by q, with probability at
most 0.501 for large m. The binomial upper tail tends to zero
and there are constantly many such fractions.

One can test the initial expectation exactly, increasing m by
two until it is below one and M>10H. These requirements hold
already at the starting size for all sufficiently large n.
At each coordinate choose a value minimizing the conditional
expectation. To count completions at a prefix use convolution
of the remaining signed summands for each competing subset
(range within [-2mM,2mM]), and binomial counts with exact
residue frequencies for each fraction. All counts have polynomial
bit length and even enumeration of all subsets, fractions and
alphabet values costs polynomial time in n. The final event
count is zero. This is a theoretical size bound.

## 2. Connecting the graph

First use nonnegative integer costs. Complete the input to a
clique, keeping original costs 0 and 1 and assigning cost n+1
to missing edges. For each length make a disjoint cycle on
2a_i vertices with alternating costs zero and one. Its two
choices contribute 0 and a_i. Add two hub vertices with a
zero edge between them. In each part (the clique or a cycle)
designate an adjacent pair, a zero edge for a cycle. Connect
one member to each respective hub vertex, at cost n+1 per link.

If the hub edge is absent, both links used go to the same part
by parity. In that part the designated pair is removed. A hit
cycle then contributes zero internally by its unique completion.
Other cycles are independent. Every edge is usable and avoidable:
the clique has order at least four, both cycle sides are possible
with the hub closed, and each pair of links can be used together.
Replace an edge of cost j>=1 by a private path of length 2j-1
with odd positions red and even positions blue. Keep zero edges
blue. The two path states are unique and encode use and nonuse,
so all edges remain supported. The order N is Theta(mM), since the O(n³) clique
padding is dominated by the switches, and log N is Theta(m).

All contributions outside the switch sums lie in [0,H].
A count b+k therefore forces exactly the planted subset. Since
k<n+1 no expensive link or missing input edge can be used.
The hub closes and the remaining matching is precisely an input
witness of count k. The reverse extension is unique.

## 3. Every pinned projection stalls

Fix one feasible hub choice and one compatible clique matching
(possibly on the remaining clique vertices), including path
states. Each pin can fix at most one additional switch. Within
this mode we have a cube of free switches. With p original pins at most
p+1 switches have now been removed. The remaining cost equation
is a.x=t on a box [0,1]^l, subtracting fixed contributions from
b+k. Here a denotes the remaining lengths.

Set u=t/sum a_i and let y be the constant vector with entries u.
For every integer matrix T with at most r rows and every real
linear objective h we prove

    T {x in [0,1]^l : a.x=t, h(x)>=h(y)}
        intersects T {z in Z^l : a.z=t}.                     (1)

This suffices since the original B on the cube is a constant
plus such a linear map. The fractional preimage is a convex
combination of cube vertices and the integer preimage an affine
integer combination, using zero and the unit vectors. They need
only agree after projection.

Use a nondecreasing lattice flatness bound F(r)>=1 of order
O(r log²(2r)) for dimensions one through r by
[Reis and Rothvoss, v5, Corollary 9](https://arxiv.org/pdf/2303.14605v5#page=6).
Take r>=1 and

    p+1+4r F(r) <= epsilon m/2.

This allows the stated simultaneous bounds with small enough c.
Throughout the following recursion at most epsilon m/2 coordinates
have been removed, including the initial ones. The ratio
u=t/sum a_i remains in [1/4,3/4]: each original half sums to
at least mM/2, removals cost at most epsilon mM and the extra
offset has magnitude at most H. Both t and its complement
are thus at least mM/2-epsilon mM-H, while either original
half is at most mM, giving the claimed ratios for large m.
The remaining distance sum exceeds 3 epsilon m/4 since each
removal costs at most 1/2. In particular gcd(a)=1 by testing
the reciprocal of any common divisor.

For clarity we repeat the dimension drop from width.md.
Put U=ker a. Translate by the image of an integer solution.
The half-section has full dimension after projection in TU:
the halfspace through y either imposes no restriction or retains
an open half of a relative neighborhood. The lattice
T(U intersect Z^l) spans TU. In dimension zero (1) holds.
Otherwise if (1) fails, flatness gives a nonzero dual lattice
form of width at most F(r). Its pullback to U agrees with
an integer vector f: extend from the integer kernel by setting
the value zero on a Bezout vector of weight one.

The box contains the central kernel section of radius 1/4
around y. For each opposite pair of displacements at least
one remains after imposing h, as does y. The projected half
therefore retains at least half the symmetric section width,
so the width is at least

    (1/4) min_lambda sum_i |f_i-lambda a_i|,

by linear programming duality for maximizing f on the unit
box in U centered at zero with radius one. A minimizing breakpoint
lambda=f_i/a_i exists. A nonintegral one contradicts the remaining
distance bound since 4F(r) <= epsilon m/2. Subtract the integral
multiple lambda a from f. The result has support at most 4F(r).
Fix those bits to zeros or ones. To choose their values, consider
independent Bernoulli(u) bits on that support. Subtract their
weight from t and fill every remaining coordinate by the adjusted
target divided by the remaining length sum. This new center,
including the fixed bits, has expectation y by linearity. Some
assignment therefore does not decrease h. Use that assignment
and restrict h to the remaining coordinates, dropping constants.
Failure persists: any solution of (1) for the new center lifts by
inserting the fixed bits in both preimages and meets the old
halfspace. The image of the new kernel lies in the nullspace
of the nonzero dual form. At most r drops are possible, proving (1).

For a fixed B take the pinned matching polytope points whose
projection is a candidate, then take their convex hull in the
original space. This is the convexified pullback. Within each
mode the analogous set of fractional x before convexification
is compact: the possible integer images are bounded and finite.
By (1) no linear functional strictly separates y from its convex
hull. Thus each mode center belongs to every convexified pullback,
independently of B. Average those centers over all feasible modes
including the fixed clique choices. This point lies in the
relative interior of the pinned polytope, since each mode center
is a strictly positive mixture of all vertices of its cube and
the modes cover all pinned matchings. Its projection rules out
any proper projected face containing all candidates.
The argument uses matching support only and assumes no sign
agreement among Pfaffian terms.

## Checks

[mask.py](mask.py) compares the conditional counts with exhaustive
extensions on a small alphabet. It separately enumerates weighted
and expanded graph matchings on three inputs, checking support,
avoidability, spectra and planted multiplicities. The tiny planted
example tests isolation only, not asymptotic spread. The flatness
argument is a hand proof and no large reduction is benchmarked.

