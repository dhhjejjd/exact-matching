# Deterministic separation of nonzero Pfaffian roots

Consider a list of even graphs with perfect matchings on a common
set of edge variables. Vertices and edges may be omitted in each
graph. Give the edges polynomially bounded signed integer weights
w_e. Red and blue edges correspond to weights one and zero.

**Theorem.** One can deterministically choose nonzero scalars a_e
in polynomial time such that substituting

    x_e = a_e t^(w_e)

in every listed Tutte Pfaffian preserves its minimum and maximum
perfect matching weights as the two extreme exponents. Moreover,
after stripping off the minimum power of t, the irreducible
matching factors specialize to squarefree polynomials, and
different factors specialize to relatively prime polynomials.
Use a sufficiently large prime field of polynomial size. Runtime
is polynomial in list size, graph size and maximum absolute
weight, with dense univariate arithmetic.

In particular all nonzero root multiplicities and common roots
are accounted for by the repeated or shared matching factors.
A factor of spread zero becomes a unit after normalization.
The result concerns the endpoints and roots of the polynomials.
An intermediate coefficient can still cancel, even at a feasible
red count. Section 4 gives an example.

## 1. Factors and the tests to preserve

Each graph has a generic alternating matrix with separate variables
on its edges. Use the same order of vertices on overlaps.
Remove edges in no perfect matching and split into connected
components. Their Pfaffians, up to signs, are the irreducible
factors by [ratios, Section 3](ratios.md#3-cancel-before-optimizing).
Here the graphs need not be induced from the same ambient graph.
Use the actual **supported edge sets** as identifiers. Different
edge sets give nonassociate factors, by genuine dependence on
each supported edge. The empty Pfaffian is one.

Write lo(f), hi(f) for the minimum and maximum weight and
d(f)=hi(f)−lo(f). Obtain both endpoints and matching witnesses
by ordinary weighted matching. For any choice of a let

    F(t) = t^(−lo(f)) f(a_e t^(w_e)).

Its degree is at most d(f). Each coefficient has individual
degree at most one in each a_e. Thus it suffices to retain
nonvanishing of

* both endpoint coefficients for each F,
* the fixed-degree resultant of F,G for distinct factors,
* the fixed-degree resultant of F,F' for d(f)>0.

Treat nonzero constants as units and use the derivative only
in characteristic greater than all spreads encountered. With
the endpoints kept, nonvanishing can be checked by univariate
gcd. For example evaluate Pfaffians at d(f)+1 distinct nonzero
t values and interpolate. Degrees in any one scalar for the
pair and derivative resultants are bounded respectively by
d(f)+d(g) and 2d(f), by the Sylvester determinant. Include the
endpoint bounds too when using a combined predicate.

Use the point merging rule in [poleflag](poleflag.md). Given
a point for each test, make all points agree in one scalar
after another. For each test the polynomial in this scalar
is currently nonzero at its own point. The sum of individual
degrees bounds the number of bad values. Each endpoint by
itself has a unit matching witness with all other weights
set to zero. Intermediate witnesses need not have nonzero
scalars everywhere.

## 2. A recursive witness for coprimality

Given distinct factors f,g, exchange them if needed and choose
an edge e of f absent from g. Expand

    f = f₀ + x_e f₁.

Here f₀ omits the edge and f₁ deletes its endpoints, with
the appropriate sign. Choose a nonzero h among f₀,f₁ not
divisible by g. This is possible since otherwise g divides
f. The test only uses matching factorization of the two
smaller graphs.

Recursively separate every irreducible factor of h from g.
Merge these witnesses with endpoint tests for both f and g.
All recursive tests are independent of a_e. At each root
of G, which is nonzero, the specialization of h does not
vanish. Indeed each factor has kept its endpoints and is
coprime to G. Therefore the value of F at this root is a
nonzero affine polynomial in a_e, allowing nonzero constants.
There are at most d(g) bad values from the roots in the
algebraic closure, plus at most two from the endpoints of F.
A grid search with gcd tests suffices, with no need to find
the roots. This proves the pair step, including the case
of constant h.

For the running time, use the product of the two supported
edge counts as potential. The factors of h have disjoint
edge sets omitting e, all contained in the support graph
of f on which the expansion was made. The sum of the child
potentials is strictly smaller than the parent potential.
Thus one pair test invokes at most that initial product
many calls, without memoization. A child returns a point
for its own pair and endpoints. Testing that condition
never reruns its construction.

## 3. A witness for simple roots

For positive spread choose any supported edge e. The
irreducible f is not a single edge, so e is not forced.
Both terms f₀,f₁ are nonzero and relatively prime by
irreducibility. Apply Section 2 to all cross pairs of
their irreducible factors. Merge these witnesses with
the endpoint conditions for the factors and for f.

Now vary just a_e. The two terms in the normalized pencil

    F(t) = A(t) + a_e B(t)

are relatively prime polynomials: away from zero this is
the pair condition, and at least one has nonzero constant
term. Their maximum degree is d(f) by the endpoint test.
Thus −A/B is nonconstant of degree d(f). Its derivative is
not identically zero in characteristic greater than d(f):
a rational function with zero derivative in characteristic
p belongs to the field of functions of t^p. Any repeated
root after the variation must be a zero of A'B−AB',
since B cannot vanish there. Each of at most 2d(f) such
roots excludes at most one scalar. Avoid also the two
endpoint failures. This supplies the desired witness.

Finally merge all pair and simplicity tests for the original
factor list together with endpoint tests and the individual
conditions a_e nonzero. All merging bounds are polynomial:
each graph has at most as many factors as edges, and all
spreads are bounded by twice the number of edges times
the maximum absolute weight. Choose a prime above all
local sums of bounds and interpolation lengths. For example
100(m+r+1)^5(1+max |w_e|) suffices, where m counts the
union of edges and r counts the input graphs. A prime
of polynomial magnitude can be found by trial division
and the prime-between-N-and-2N bound. Multiplication of
the component polynomials proves the theorem for the list.

## 4. A feasible count can disappear

On the complete graph with vertices 0 through 5 make only
01 and 23 red. Give upper triangular entries scalar one
except for 03, which gets two. Counts 0,1,2 are all feasible,
but the Pfaffian after substitution is

    t² + 1.

Indeed eliminate the pair 45. The two corresponding columns
on vertices 0 through 3 agree, so the correction is zero.
The remaining Pfaffian is t²−1+2. There is a single
matching-covered factor. Both endpoints survive and all
roots are simple in odd characteristic. Hence even this
simultaneous root guarantee is insufficient to decide
Exact Matching by reading the coefficients.

[rootsafe.py](rootsafe.py) implements the construction
and checks small lists by independent enumeration, including
signed weights and the cancellation above. It uses the
fixed prime from starweb with grid and interpolation bounds
checked on the examples. Use Python 3.10 or newer with
NetworkX and assertions. These are finite tests, without
proof-assistant verification.
