# Searching for an unspecified projection target

Let P be the perfect matching polytope of a general graph on 2r
vertices. Let Z be a supplied rational affine map to h coordinates
that is integral at matchings and whose single-flip differences
form a totally unimodular (TU) matrix. Let w be an affine cost
integral at matchings, for example red count.

Assume that in any set of disjoint alternating flips at a matching,
each inclusion-minimal nonempty group with total Z change zero has
absolute total w change at most two. There is no bound on the
individual costs of flips changing Z.

**Result.** We reduce deciding w=k and finding a matching to
2^O(h) lattice feasibility problems in at most h variables with
strong separation oracles costing 2^O(h) times polynomial work.
In particular this removes the need to specify Z=t in
[rootrow.md](rootrow.md). Using the deterministic oracle IP bound
of [Aggarwal and Morolia, Hexagon 2612.01866v1](https://hexagonmath.org/2612.01866v1)
gives deterministic 2^O(h) poly(input length) time, polynomial for
h=O(log(input length)). The runtime uses the recent preprint's
compact convex set result with a strong separation oracle and outer
radius. Its proof is not independently verified here. The geometric
reduction and parity optimization below do not rely on that result.

Handle an empty P first. Discard dependent rows by selecting a
maximal independent set of coordinates on the direction space of
Q=Z(P), retaining the name Z and writing h for the new dimension.
This leaves the fibers unchanged and preserves TU. Affine spans
are obtained by optimizing along a basis orthogonal to the current
span and adding any escaping point. Translate by a reference
matching so Q lies in [-r,r]^h, by decomposing differences into
disjoint cycles. Dimension zero is covered by the fixed-fiber result.

## Optimizing with a parity restriction

For any affine statistic p integral at matchings we can maximize
u·Z among the matchings with p odd in time 2^O(h) times a
polynomial in the input and query bit lengths. This lemma needs
no assumption on w. The objective must factor through Z.

Use the ternary inequalities in [tufiber.md](tufiber.md) to describe
Q. Keep actual facets by testing the dimension of each tight face,
using lexicographic ordinary matching optimization. Every primitive
facet normal v satisfies

    |v·d| <= 1

on **all** single-flip columns d. Indeed the preimage of the facet
is a face, and h-1 independent projected edge differences in it span
the facet directions. Their cofactor normal is primitive by TU.
Pairing it with d evaluates a full determinant. Consequently facet
widths are at most r by the same disjoint-cycle comparison.

Choose a maximizing matching A projecting to a vertex by refining
ties lexicographically in Z. If it has the desired parity return it.
Write u as a nonnegative linear combination of at most h tight
outward facet normals v_i at that vertex. This is the normal cone
description and conic Carathéodory, implemented by a basic feasible
solution. Every single flip from A loses either zero or one on
each v_i. Write lambda_i for the coefficients.

A best odd matching, if one exists, can be reached by a single
flip from A. Split the difference to any odd optimum into disjoint
cycles. At least one changes parity, and none improves u·Z.
For each subset I of the chosen normals, test whether the face
keeping those normals tight contains an odd matching. If yes,
take one and extract one parity-changing difference cycle from A.
It keeps every normal in I tight by nonnegative individual losses.
Its objective loss is at most the sum of lambda_i outside I.
For the subset of all zero losses of a best odd flip, this bound
is exactly the optimum loss. Return the best extracted matching.

The face test uses integer affine generators of its matchings as
in [slice.md](slice.md), using [Silina's matching lattice theorem](https://arxiv.org/abs/2511.03863)
and tight-cut contraction on faces. If every generator is even,
every matching in the face is even. Otherwise an odd generator
is a witness. This is an integer lattice test, not an assumption
that all binary cycles are matching differences.

## Convex tests for minimal faces

For a parity predicate let R be the convex hull of projections of
the matchings satisfying it. Set epsilon=1/(r+1). For an integral
t in Q, the smallest face of Q containing t contains a projected
witness exactly when

    t in (1-epsilon) Q + epsilon R.

Indeed, any tight inequality must remain tight on both summands,
so a decomposition supplies a witness. Conversely let z be a
projected witness in the face. Then (t-epsilon z)/(1-epsilon)
belongs to Q: on tight facets this follows from equality, and
on others the slack at t is at least one while the slack at z is
at most r. The same epsilon works for every face and predicate.

## Unknown target search

Enumerate rho in {0,1}^h and seek t=rho+2x for x integral.
Impose the convex condition

    t in Z(P intersect {w=k}).

For every b in {0,1}^h also impose the preceding Minkowski-sum
condition, with R built from matchings M satisfying

    w(M)-k = b·(Z(M)-rho) modulo two.

An empty R kills the branch. Each predicate is convertible to
odd parity by adding a constant.

A target matching passes all conditions using itself. Conversely
let an integer solution give t and let F be the inverse of the
smallest projected face containing t. At Z=t the continuous w range
contains k. By integrality of the Z section its endpoints are
attained. By the group bound in rootrow.md the only way k can
be missing inside the range is for all matching values there to
have parity opposite to k. By the congruence propagation theorem
in that note, there is then a b such that throughout F

    w(M)-k = 1 + b·(Z(M)-t) modulo two.

This contradicts the convex test for that b. The fixed-fiber
algorithm of rootrow.md recovers a witness at t. Different parity
tests may have used entirely different witnesses.

## Oracle details

The first convex condition is a rational polytope projection.
Linear optimization over it is ordinary LP with perfect matching
separation and one equality. For the Minkowski sums, optimize the
two summands separately, using the parity algorithm for R.
The standard strong optimization/separation equivalence of
Grötschel, Lovász and Schrijver applies to these well-described
polytopes: the parity and ordinary projection vertices have bounded
integer coordinates, and vertices of the sliced projection have
polynomial bit length by the original rational LP description.
Rational scaling and addition preserve polynomial vertex bit bounds,
hence polynomial facet bit bounds by determinants. This works also
for lower-dimensional polytopes. Intersect by testing each oracle
and returning any violated cut, substituting t=rho+2x. A box of
radius r+1 in each x coordinate suffices. The oracle overhead is
single exponential in h, including all parity predicates.
If an IP decision routine supplies only yes/no, recover x by binary
search with additional coordinate bounds.

## A bipartite consequence with a low digit

Suppose given integer scales 13 <= g_1 < ... < g_h <= 2r,
successive ratios integral and at least seven. Suppose every
oriented single flip changes red count by

    e + sum_j g_j v_j,     |e| <= 2,   v_j in {-1,0,1},

with integral e. Assume the v columns are TU and that on any
minimal nonempty zero-sum group of v columns from disjoint flips
the sum of the e entries has absolute value at most two. One
sufficient condition is that all minors using the extra e row
have magnitude at most two, by rootrow.md. This allows exceptions
to TU in the augmented matrix.

The digit data need not be supplied. For i=1,...,h apply
[the bipartite lift](ears.md) modulo g_i at bound
2+sum_{j<i} g_j. Six times this bound is strictly below g_i by
induction. The resulting linear matching statistic L_i changes
by exactly the low part e+sum_{j<i} g_j v_j. Take L_(h+1)=w,
normalize all statistics at the same matching, and use
Z_i=(L_(i+1)-L_i)/g_i. These have precisely the v changes,
and on groups preserving Z only the e sum remains. Hence the
scalar target algorithm applies with h logarithmic in r.

## Limits and tests

[oddfacet.py](oddfacet.py) compares the normal-subset procedure
with direct enumeration on products of K4 matching choices. It
checks the scaled Minkowski sums by exact planar convex hulls
including boundary cases. The test uses finite enumeration for
face queries and integer search. It does not implement the general
oracle IP routine or formally verify the proof.

A suitable map is an input promise. Taking zero rows would require
all original flip changes to be at most two. Adding enough coordinates
to distinguish all matchings can violate TU or the dimension bound.
We have no such construction for unrestricted Exact Matching.
