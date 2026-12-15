# A deterministic rank test using poles of matching polynomials

Let f range over the distinct irreducible factors of a list
of nonzero principal Pfaffians of a generic alternating Tutte
matrix. Consider a tuple of nonzero rational functions

    r_i = c_i product_f f^(a_if),      A_f = (a_if)_i,       (1)

with nonzero constants and signed integer exponents. In
particular these can be observed inverse entries, Schur
entries, or the joint ratios on the disjoint four-cycles
of [cyclelift](cyclelift.md).

We give a deterministic sufficient test for all algebraic
relations to follow from multiplicative ones on the torus.
On success we construct a dominant slice using exactly
the dimension in raw edge variables. The method always
succeeds on a single ratio. The test is polynomial for
the explicit input and polynomial-size prime fields in
the applications below. Use a sufficiently large odd prime,
or characteristic zero for the identities. Images refer
to algebraic closures.

## 1. The rank test

Use [ratios, Section 3](ratios.md#3-cancel-before-optimizing).
On each vertex set retain the edges in some perfect matching,
then split into connected components. The component Pfaffians
are irreducible by the unit grading at each vertex. The same
vertex set identifies the same factor up to order signs.
Thus the exponent vectors are available by ordinary matching.
Suppress zero vectors. All multiplicative relations up to
scalars are given by the integer left kernel of the exponent
matrix, by unique factorization. Constants can be recovered
by reordering vertices and keeping the Pfaffian signs.

Write d for the rational rank of the A_f. It is an upper
bound on dimension: the tuple factors through a monomial
map of that rank. Over the working field let

    U = span of all A_f,
    V_e = span of A_f for which f contains raw edge e.

Take the characteristic large enough to retain rank d, or
simply check it. Use the following rules to grow a space S
inside U.

* Start with zero. One may include the vectors
  (sum over f meeting v of A_f) at all vertices v. More
  generally for edge weights making each f homogeneous of
  degree b_f include the sum of b_f A_f. See
  [ratios, Section 4](ratios.md#4-all-cost-assignments-at-once)
  for finding homogeneous weights, using integer weights
  before field reduction.
* If dim(S+V_e)=dim S+1, replace S by S+V_e and continue.

**Theorem.** Reaching d certifies dimension d and gives
a deterministic construction of a dominant raw coordinate
slice. In particular the test succeeds if the initial space
has codimension at most one in U. If growth stops below d,
dimension is still at least dim S+1 and that many independent
output directions can be realized. A stop short of d makes
no claim of an additional polynomial equation.

Indeed the logarithmic derivative column at raw variable e is

    L_e = sum_f A_f (∂_e f)/f.                                (2)

Its span contains the seed by Euler's weighted identity.
At a growth step take a linear functional killing S and
nonzero on V_e. Its value on L_e is nonzero: a summand
with nonzero coefficient has a simple pole at its own
irreducible f and the others are regular there. This uses
multiaffinity and genuine occurrence of e. Since L_e is
in V_e this recovers the whole extra direction. The same
argument gives one final direction at an incomplete stop
by choosing an e with V_e not contained in S.

Nonzero differential rank lower-bounds dimension over a
perfect constant field. At full rank the image closure
therefore equals the translated monomial image closure
by irreducibility. In particular no further equations on
the torus are needed. The proof concerns complete signed
Pfaffians throughout.

## 2. Constructing an evaluation at a pole

The rank test itself used no symbolic rational-function
evaluation. To turn it into an actual slice we need a
point retaining each chosen nonvanishing in (2). Here
and below use the mixed-minor oracle in
[Cunningham, Theorem 20](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22).
A perfect path-matching gives a unit forest making the
corresponding determinant nonzero. A nonsingular principal
Pfaffian has a unit matching witness.

For a single test on e, choose f with nonzero projected
coefficient, and write f=f₀+x_e f₁. We want its simple
root in x_e to differ from the roots of every other g
occurring in the scalar test. For g=g₀+x_e g₁ it suffices
to keep

    f₁ g − f g₁ ≠ 0.                                       (3)

To construct a witness for (3), choose an edge w present
in just one of the two factors, say f after exchanging
roles if needed. Their supported edge sets are different.
There is a nonzero polynomial

    (∂_e f)(∂_w f) − f (∂_e∂_w f).                          (4)

Indeed f is irreducible and cannot divide either nonzero
partial. Up to sign this is a **single mixed Tutte minor**
of the matrix defining f, deleting the two endpoints of e
from the rows and those of w from the columns. To see this,
differentiate ∂_e f / f, an inverse entry up to sign.
The inverse derivative gives a two-by-two minor of the
inverse, and Jacobi complements it with denominator f².
This works also for incident edges.

Merge a forest witness for (4) with witnesses for f₁,g₁
by matching after endpoint deletions. Merging means making
one coordinate common at a time among separate points,
avoiding each test's roots at its own point. Each test
is currently nonzero at some value of that coordinate.
The sum of individual-degree bounds of the tests suffices
for the field size. Now varying x_w changes the root
−f₀/f₁ with nonzero derivative by (4), while g is fixed.
A bounded grid therefore gives (3) with both slopes nonzero.

Merge these separate witnesses over g, also retaining the
slopes. Condition (3) has individual degree at most two.
On this line in x_e the projected sum (2) has a genuine
pole, so one can find an ordinary **nonpole** evaluation
where it is nonzero. With h terms the cleared numerator
has degree at most h−1 in x_e. Avoid also the h roots
of the denominator. For just one term use the witness
for its slope directly.

## 3. Simultaneous specialization and applications

For each chosen test keep its cleared numerator. Merge
all these points with nonvanishing witnesses for every
input Pfaffian used as a factor or denominator, and any
required full matching pivots. At the common point the
rank argument of Section 1 still applies. Keep a basis
of raw derivative columns and fix the other variables
to that point. At rank d this slice has the same image
closure by the dimension argument. Rank zero only needs
the required nonvanishings.

To clarify field size, suppose b original principal
Pfaffians cover all factors, and also include in b the
pivots to be kept. At most b distinct factors involve
any given raw edge, because a raw edge occurs in at most
one component of each Pfaffian. Each cleared test thus
has individual degree at most b. There are at most d
tests. A prime greater than 10(b+1)(d+1) suffices for
the grids, subject also to the exponent rank check.
One can retain all b original Pfaffians by b matching
witnesses even when the number of component factors
depends on graph order. In bounded-pin applications b,d
and all exponents can be bounded in the pin count.
The rank condition holds for all sufficiently large primes
by an integer minor bound.

For H=(C⁻¹)[T,T] each supported entry is a quotient of
the pair-deletion Pfaffian and the full Pfaffian, with
a fixed sign. For a Schur matrix K use the interior
Pfaffian and that of the interior augmented by the two
pins. Success for the whole K suffices when the interior
and whole graph have perfect matchings, by inversion.
For direct Schur coordinates the corresponding direct
edge itself gives an isolated direction by (2).

In particular consider the dense pin graphs of cyclelift
with arbitrary body and one interior incidence per pin,
where every cycle coordinate is supported. Vertex scalings
at the pins and direct-edge directions already give all
but one dimension per four-cycle: on the cycle the unsigned
incidence matrix has rank three. With a single four-cycle
and otherwise arbitrary direct coordinates the test is
therefore complete. With many cycles the missing coordinates
are the joint cross ratios. The same argument applies
to one even cycle of any length with all its other pin
pairs direct, assuming invertibility. The cycle relation
is absolute just when the alternating product ratio has
zero exponent vector. Its constant then includes the
signs, which cannot be discarded.

## 4. A further independence criterion for two ratios

Take a nonconstant ratio of two products of two nonzero
principal Pfaffians with equal numerator and denominator
vertex gradings. This includes a four-cycle ratio of
inverse entries after canceling common denominators.
After cancellation into coprime products some vertex
has degree **one** on each side. Otherwise every remaining
vertex has degree two, so it occurs in both Pfaffians
on each side. The remaining vertex set would then be
a union of whole supported components in each of
the four Pfaffians, with no other component left.
Restricting each to this set gives the same induced
Pfaffian up to sign. This contradicts nonconstancy.

Consequently the rational function field of raw weights
is purely transcendental over the field generated by this
ratio: choose an incident variable occurring genuinely
after cancellation, and solve the linear fractional
equation for it. For two such nonconstant ratios,
algebraic dependence is therefore equivalent to a
constant Möbius transformation between them. Indeed
each must lie in the rational field generated by the
other. Mutually inverse one-variable rational functions
have degree one by multiplication of degrees.

In particular distinct reduced vertex gradings certify
independence: an invertible constant linear transformation
of a coprime numerator-denominator pair preserves its
grading and coprimality. This does not decide every
equal-grading case. Multiplicative independence alone is insufficient:
the three products of opposite two-by-two minors on four
generic two-vectors have a signed linear Plücker relation,
though the two ratios to the same product have independent
factor-exponent vectors. Such wedges occur by eliminating
a private matched pair as in [fourpin](fourpin.md).

## 5. A constructive two-ratio test by weighted degrees

Let r,s be two nonconstant ratios as in Section 4. For
any polynomially bounded signed edge weights w define
h_w(r) on its reduced numerator and denominator. Take
the largest matching weight on either side minus the
smallest on either side, adding the weights of factors
in a product before taking extrema. This is the generic
degree as a one-variable rational function on
x_e = a_e t^(w_e), by [rootsafe](rootsafe.md): the two
products retain their endpoints and have no common
nonzero root. Strip their **common** minimum exponent.

Choose a unit edge weight v with h_v(r)=1, available
by Section 4. If a second weight w satisfies

    h_w(s) ≠ h_v(s) h_w(r),

we can construct a raw rank-two slice. Use rootsafe for
both directions at the same base a, by merging their
endpoint and coprimality tests. Include also any required
nonvanishings at a. Substitute

    x_e = a_e t^(v_e) u^(w_e).

Both degrees in each parameter are exact over the field
of the other: specializing the other to one already
attains the upper bound. Since r is linear fractional
in t, the field in t,u is the field in r,u. Dependence
would give s as a rational function of r alone. Degrees
of composition in t and u then contradict the displayed
inequality.

After solving for t, the degree of s in u at fixed r
is at most h_w(s)+h_v(s)h_w(r), by substituting the
linear fractional solution and clearing denominators.
Use characteristic above this bound so that the
derivative in u is nonzero. Thus the two-variable
Jacobian has rank two generically. A polynomial grid
on nonzero t,u suffices to retain this rank and all
required denominators: after clearing, degrees are
polynomial by the weight bound. The chain rule gives
two independent raw columns. For a bounded number of
original Pfaffians one may do this in an extension of
polynomial size and descend the raw point one variable
at a time as in [hinge, Section 6](hinge.md#6-lifting-the-reductions),
provided the characteristic and base size meet the
derivative and raw individual-degree bounds.

For example take w equal to one on the entire star
of a vertex and zero elsewhere. Then h_w is zero by
homogeneity, so such weights alone cannot help. Unit
edges distinguishing the supports, or weights on
parts of several stars, can provide a certificate.
The test is sufficient. No search over all w is assumed.

[poleflag.py](poleflag.py) implements the growth and
specialization algorithm for supported inverse and Schur
entries with the vertex seed. The finite checks do not
constitute a formal verification. The general inverse
slice problem and deterministic polynomial Exact Matching
remain open.
