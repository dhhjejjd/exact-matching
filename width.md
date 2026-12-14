# When all low-dimensional target projections stall

The [face filter](slice.md) projects the red count w and some
integer edge statistics, intersects the projected convex hull
with the projected affine integer lattice at w=k, and pulls back
the smallest face containing the candidates. Here we allow an
arbitrary integer matrix B of r statistics at once, with no
coefficient bound. The lattice is generated affinely by matchings,
so integer coefficients can have either sign and must sum to one.

**Theorem.** For every fixed r there are connected matching
covered bipartite graphs with no perfect matching at k on which
every such projection leaves the entire face unchanged. The same
holds for r growing as a small constant times

    sqrt(log N) / (log log N)^(3/2)

where N is the graph order. There is even a common relative
interior point surviving the convexification of each projected
lattice slice. For r=1 we give a 938-vertex example at k=234.

These are limitations of a particular filter. The examples
themselves are easy by subset sums. Section 5 gives a complementary
sufficient test for exact weights using Fourier inversion.

## 1. Switches and the target lattice

Take n independent assignment cycles of lengths a_i >= 2.
Rows and columns have blue identity edges and red successor edges.
Each cycle either follows all successors or takes all identities.
In switch coordinates the polytope is the cube and the affine
integer lattice is Z^n. Put S = sum a_i and k=S/2, with S even.

For the connected version add a hub label with a blue identity.
Give each cycle one designated label and connect it both ways
to the hub in blue. A permutation either fixes the hub or swaps
it with one designated label. The latter forces that cycle off,
since all other labels of the cycle must take identities. Thus
the attainable weights stay unchanged and every edge is supported.

Fix a hub mode and optionally some cycle bits. On the remaining
switches the statistics are affine integer forms. Absorb constants
into translations and denote the free weights by a, the remaining
target by b and the linear part of the statistics by B. It suffices
for a projected lattice candidate that

    B {x in [0,1]^m : a.x = b}  intersects
    B {z in Z^m : a.z = b}.                                  (1)

The two preimages can differ. An integer z gives an affine integer
combination of cube vertices by using zero and the unit vectors.
It need not be a matching.

For the full connected instance, solve (1) in each mode swapping
the hub with label j. Pair the resulting fractional and integer
preimages x,z with 1-x,1-z on the same free coordinates in the
mode fixing the hub and taking cycle j fully red. The latter
target is S/2 - a_j, exactly the complement in the free sum.
The projections agree within each mode, including its constants.
The midpoint of the two fractional matchings is independent of B
and of x. Average these midpoints over j. The result is positive
on every edge, hence in the relative interior by the bipartite
degree description. Its projection belongs to the convex hull
of the candidates for every B. No proper projected face contains
them. For the disconnected cube just use reflection about its center.

## 2. Measuring thin directions

Let gcd(a)=1, A=max a_i and define, using distance to the nearest
integer,

    R(a) = min over i and 1 <= p < a_i of sum_j ||p a_j / a_i||.

Write U for the real kernel of a and c=b/sum a_i in (0,1).
The image lattice B(U intersect Z^m) spans BU. Any linear form
on BU integral on this lattice pulls back on U to the restriction
of an integer vector f. Indeed, split Z^m along the integer
kernel and a Bezout vector of weight one and extend by zero on
that vector.

The width of the left side of (1) along this form is at least

    2 min(c,1-c) min_lambda sum_i |f_i - lambda a_i|.         (2)

The section contains c times the all-ones vector plus the kernel
intersected with the centered box of radius min(c,1-c). Maximizing
f on the kernel section of the unit box gives the displayed
minimum by linear programming duality with one equality.
A minimizing breakpoint lambda=f_i/a_i exists. If nonintegral,
the minimum is at least R(a). Otherwise subtract the integer
multiple lambda a without changing the form on U.

## 3. Explicit obstruction for one statistic

Take the connected construction with lengths

    10, 15, 24, 31, 34, 44, 49, 56, 63, 65, 77.

Their sum is 468 and no subset sums to 234. For the list and
each single deletion, at b=234 the gcd is one, the scaled
quantity 2 min(c,1-c) R(a) is at least 6908/6647, and the scale
itself is at least 1/2. These finite statements are checked by
[width.py](width.py) with exact rational arithmetic.

In dimension one, measure width in units of the projected lattice
step. A nonintegral breakpoint in (2) gives width at least one.
For an integral breakpoint the corrected vector has integer l1
norm. Norm at least two suffices by (2). Norm one means a signed
coordinate, which ranges over a full unit interval because
max a_i <= b <= sum a_i - max a_i after each deletion. A nonzero
form on BU cannot give norm zero. Thus the interval meets the
affine lattice. Dimension zero is automatic by gcd one. Section
1 now applies to every integer statistic, without enumerating it.
A smaller disconnected example uses 9,10,16,17,22,28,42 at 72.

## 4. Growing the number of statistics

Use M=4^n. There exist n weights independently drawn from the
integers in [M,2M) with the following simultaneous properties
for all sufficiently large n:

* S is even and no subset sums to S/2.
* For every noninteger rational of denominator at most 2M, the
  sum of distances of its multiples by the n weights to the
  nearest integer is at least epsilon n, with epsilon=10^(-5).

Indeed parity is even with probability 1/2. Each fixed signed
partition sums to zero with probability at most 1/M by conditioning
on all but one weight. For a reduced fraction modulo one with
denominator q >= 256, a single distance at most 1/1000 has
probability at most

    (2q/1000 + 1)(1/q + 1/M) <= 0.018

for q <= 2M. Failure needs at least 0.99n such distances. The
union bound 4M^2 times 2^n times 0.018^(0.99n) tends to zero.
For 2 <= q < 256 a small distance requires divisibility by q,
of probability at most 0.501 for large n. A binomial tail bound
suffices for these constantly many fractions.

Use the lattice flatness theorem with a nondecreasing bound
F(r) = O(r log^3(2r)) on the width of a lattice-free convex body
of dimension at most r in some nonzero dual lattice direction.
This conservative bound follows from [Reis and Rothvoss](https://arxiv.org/abs/2303.14605).
Use F(r)>=1. Suppose

    1 + 2r F(r) <= epsilon n / 2.

Start with one cycle off in the hub-swap mode. Throughout the
next at most r reductions, at most epsilon n/2 coordinates will
be deleted, always by setting them to zero. Then c stays between
1/4 and 3/4 since each original weight is below 2M and S >= nM.
The distance bound on the remaining coordinates is at least
3 epsilon n/4 since each deletion costs at most 1/2. This also
forces gcd one, by testing the reciprocal of any common divisor.

If (1) fails, translate the image section by the image of an
integer solution and work inside BU with its image lattice.
The translated body is full-dimensional there. Flatness gives
a nonzero dual direction of width at most F(r). By (2) its
minimum l1 distance is at most 2F(r), strictly below the remaining
distance bound. Hence a minimizing breakpoint is integral.
After correction the form is supported on at most 2F(r) coordinates.

Fix those coordinates to zero. The image of the new kernel lies
in the nullspace of that nonzero direction inside BU, so dimension
strictly decreases. Any intersection on the smaller section
would lift to the original by padding both preimages with zeros.
Failure would therefore persist down to dimension zero, impossible
by gcd one and real feasibility. This proves (1) for every B.
As N = 2(S+1) is of order n4^n, the dimensional claim follows.
The exponential expansion of the weights into vertices matters.

## 5. A sufficient interval test in the other direction

For any positive integer list with A >= 2 let L=S+1 and
C=sqrt(n log(L)/2), using the natural logarithm. If R(a)>2C,
then **every integer k with |k-S/2| < S/(4C) is a subset sum**.
This also works on independent alternating flips of positive
gains a_i above a base matching, translating k by the base cost.

Put H(t)=sum_i ||t a_i||. Between successive points where some
multiple is integral the function is concave, since each summand
is a tent on its current unit interval. On [1/A,1-1/A] it is
therefore at least R(a). On [1/(2A),1/A] concavity from zero
gives at least R(a)/2.

Fourier inversion modulo L gives the probability of sum k for
independent fair bits. After multiplication by L the zero frequency
contributes one. The real contribution at frequency t=j/L is

    cos(2 pi (S/2-k)t) product_i cos(pi a_i t).

Reflect frequencies to [0,1/2] by conjugacy. For t >= 1/(2A)
we have H(t)>C. For smaller frequencies the product is nonnegative.
If the prefactor is negative there, then
t > 1/(4 |S/2-k|), giving H(t)=tS>C as well.
Whenever H(t)>C, the absolute product is bounded by

    exp(-2 sum_i ||t a_i||^2) <= exp(-2 H(t)^2/n) < 1/L,

using the elementary cosine bound and Cauchy-Schwarz. Thus the
nonzero terms cannot cancel the initial one. There is no wraparound
because all sums lie in [0,S]. In particular a missing central
integer forces a small rational distance sum.

## Checks and limits

Run width.py with Python 3.10+ and no dependencies. It checks
the finite examples by both bitsets and direct subset enumeration,
and a conservative Fourier interval on 1200 switches. The
arbitrary-r argument is a hand proof by existence, not a formal
verification or a time lower bound. The Fourier test concerns
independent choices and does not solve general Exact Matching.

