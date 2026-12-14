# Two incompatible pins and a real-rooted support test

The [residual criterion](residues.md) tests sets of compatible edges.
Here we deliberately use **incompatible** alternatives. The first
derivatives at their joint pole expose two consecutive coefficients
of a common polynomial. Over the reals, Rolle's theorem can preclude
simultaneous cancellation.

## The switch theorem

Let P be the signed perfect matching polynomial at the chosen red
count, on 2r vertices with distinct real abscissas a_e. Suppose its
target family consists of independent binary choices subject to a
single cardinality constraint. More precisely, aside from fixed edges,
there are disjoint alternating even cycles. A matching takes one full
side of each, and the target family consists of **all** choices taking
the second side on exactly k cycles, 0 <= k <= s, where s >= 1 is
the number of cycles. Edges not used by any target matching are
irrelevant. For example this applies when every switch has the same
positive red gain and the required gain is k times this value.

**Theorem.** For any nonzero real edge scalars c_e, the substitution

    X_e = c_e / ((a_e-x)(a_e-y))

does not make P identically zero. In particular degree two is sharp
for arbitrary distinct real abscissas on this class, by the
[algebraic degree-one counterexample](residues.md).

There is a direct test without knowing the cycles. Try every pair
of incident distinct edges e,f. Set the other edge weights to

    w_j = c_j / ((a_j-a_e)(a_j-a_f)).

Test the target signed coefficient with e forced, then with f forced,
giving the forced edge unit weight. An incompatible pair from opposite
sides of **any** one switch works in at least one test. For consecutive
integer labels and unit scalars this gives deterministic polynomial
time and witness recovery on the promise, using rational arithmetic.
A singleton family needs only the unit test. A hit is unconditional.

## Proof

Choose e and f meeting at one vertex of a switch, with e on the
first side. They cannot occur together. In P after substitution,
multiply by (a_e-x)(a_f-y) to obtain a function regular near
(x,y)=(a_e,a_f). Its first-order part is a sum of two terms:

* the terms containing e give a_f-y times the e-forced test,
  scaled by c_e/(a_e-a_f),
* the terms containing f give a_e-x times the f-forced test,
  scaled by c_f/(a_f-a_e).

All other terms vanish to at least second order. Thus formal
cancellation requires both tests to vanish. The same argument
works for edges never used together on the target even if disjoint.

Group the cycle vertices together by a fixed permutation. This
changes the Pfaffian by one global sign. The choices on disjoint
cycles now contribute multiplicatively, including their local signs.
Evaluate all other edges as above. On the s-1 remaining cycles let
A_i and B_i be their signed side products. They are nonzero real
numbers. Define

    F(z) = product_i (A_i + B_i z).

Up to nonzero factors from the forced cycle and fixed edges, the
two tests are [z^k]F and [z^(k-1)]F, respectively. At k=0 or k=s
one is an endpoint coefficient. Otherwise simultaneous vanishing
would give a multiple root at zero of the (k-1)-st derivative.
A real-rooted polynomial has a derivative root between every two
distinct roots, in addition to the inherited multiplicities. These
account for its entire derivative degree, so a multiple derivative
root must have been a root before differentiation. Iterating would
make F(0)=0, a contradiction. The empty product is one.

No common-sign hypothesis was used. The argument concerns the
**formal** degree-two probe and the forced tests at a singular
point. One must not evaluate an unmodified inverse at a pole.

## A composition rule beyond single cycles

Say that a polynomial survives at degree D if the substitution by
the reciprocals of a generic monic degree-D polynomial evaluated at
its labels is nonzero for every independent nonzero real rescaling.
Degree zero uses the constant polynomial one.

Suppose the signed target polynomial, up to a common monomial on
separate variables and nonzero scalar, is

    [z^k] product_{i=1}^s (A_i(X) + z B_i(X)),

where the variable sets of distinct factors are disjoint, all
polynomials are multilinear, and 0 <= k <= s. In one pivot factor
there is an edge e occurring only on side A and an edge f occurring
only on side B. They need not occur in every term of their side.
Assume that

* every nonpivot A_i and B_i survives at degree D,
* the pivot coefficients [X_e]A and [X_f]B survive at degree D.

Then the target survives at degree **D+2**, independent of s.
The same conclusion holds for a product times a common monomial
by first removing that monomial.

Indeed, write the new denominator as (t-x)(t-y)g(t) with g generic
monic of degree D. Apply the same two first-order tests. For the
remaining variables the two specialized factors simply give
nonzero real rescalings. The finitely many required polynomials
are simultaneously nonzero for some real choice of g off the
poles: clear denominators and avoid the zero set of the product
of their nonzero numerators and denominators. The preceding Rolle
argument applies to that common specialization. For D=0 it applies
directly. This proves the rule, including when the two pivot tags
are not mandatory. It can be combined with the product and pin
rules in [poles.md](poles.md). For example the nonpivot levels can
themselves be signed sums of path choices rather than single terms.

For fixed degree d the formal guarantee gives a polynomial-size
rational list. With m edges, clear the denominators once and multiply
by their product again to exclude illegal points. Total degree in
the d free coefficients is at most 2m, so a grid of 2m+1 distinct
integers per coefficient suffices. Rational input of polynomial bit
length gives polynomial-size intermediate numbers by clearing the
edge denominators and interpolating the marked Pfaffian. The proof
does not justify using an arbitrary single finite field.

## Checks and limits

[rolle.py](rolle.py) implements the direct incident-pair test over
the rationals. It uses [signhit.py](signhit.py) for exact Pfaffian
elimination, clears rational weights by a common multiple, and
extracts a balanced digit at a base exceeding twice the absolute
coefficient bound. Forcing a nonzero incident summand repeatedly
recovers a witness without relying on monotonicity under deletion.
The tests include 200 signed, rescaled cycle targets with shuffled
integer labels and a cancellation at unit weights. These are finite
checks, not formal verification.

The switch promise alone is easy if a decomposition is supplied.
The result here is nonvanishing for a fixed probe family without
that decomposition. Different gains need not yield consecutive
coefficients of a real-rooted polynomial, and arbitrary matching
families need not factor. General Exact Matching remains open in
this approach.
