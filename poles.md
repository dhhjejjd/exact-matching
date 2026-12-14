# A rational support test that gets past the linear-test example

The [adaptive lower bound](spanplay.md) only concerns progress deduced
from nonorthogonality tests. Here we choose actual edge values. We
give a sufficient condition on the signed target polynomial and prove
it for the whole recursive example in that note, with **constant**
parameter independent of its depth. The probes do not use the
decomposition or the special edges in the proof.

The generator itself is a special case of rational function evaluation
(RFE). See [Hu, van Melkebeek and Morgan, arXiv:2211.01062](https://arxiv.org/abs/2211.01062)
for the general framework and its vanishing ideals. Our use of it is
a pole argument for normalized matching polynomials. We do not assume
that arbitrary nonzero polynomials survive RFE.

## Probes

Index the m edges by distinct points a_e = 0,...,m-1. On a simple
graph of even order n, choose a prime p greater than max(2m,n,2)
and at most twice that bound. Work over F_p. For each monic polynomial
f of degree d+1 over the field having no root at the assigned points,
use edge weights

    X_e = 1/f(a_e).

Give red edges a further indeterminate y. Test the degree-k coefficient
in y of the skew adjacency Pfaffian. With formal edge variables this
coefficient is a multilinear polynomial P, one signed monomial per
target matching. Any edge signs can be fixed in advance. Formal
nonvanishing is equivalent to target support, but evaluated terms can
cancel.

## Sufficient condition

Use finite derivations of the following rules over the chosen field.
The intermediate expressions may be Laurent polynomials, with negative
exponents allowed. A depth bound can always be increased.

* A nonzero scalar times a monomial has depth zero.
* Products of certified expressions have depth the maximum of the
  bounds. In particular one may remove common Laurent monomials.
* For a sum U+V, suppose U is certified, every monomial of U has
  strictly positive total degree, and no variable occurring with
  positive exponent in U occurs with positive exponent in V.
  Then the sum inherits the bound for U. There is no requirement
  on V beyond this disjointness. Negative exponents may overlap.
* To pin an edge e, take the coefficient of the highest power of X_e.
  If that Laurent polynomial in the remaining variables has bound b,
  the original expression has bound b+1.

**Theorem.** If P is empty or admits such a derivation of depth at
most d when nonempty, the probes decide the target and recover a
witness in time p^(d+1) times a polynomial in n+m. The bound is on
nested pins, not their total number. A successful probe needs no
promise. A miss outside the promise is inconclusive.

### Proof

For every certified expression and every D greater than its depth,
substitute X_e = c_e/f(a_e) for arbitrary nonzero field scalars c_e
and a monic degree-D polynomial f with algebraically independent
lower coefficients. The result is a nonzero rational function.

This holds immediately for monomials and products. For a sum, view
the constant coefficient of f as an indeterminate T over the field
of the other coefficients. The denominators f(a_e) are distinct
monic linear polynomials in T: the points are distinct for D=1,
and for D>1 their coefficients of the free linear term differ.
Each monomial of U is strictly proper in T, so their sum is strictly
proper and nonzero by induction. It has at least one finite pole,
necessarily among the linear factors from its positive exponents.
V has no pole there. Hence the sum is nonzero.

For a pin of highest exponent j, divide the expression by X_e^j.
Then specialize f(z) = (z-a_e)g(z) with g generic monic of degree
D-1. The lower powers vanish because they now carry positive powers
of f(a_e). No other denominator vanishes identically. The top
coefficient is evaluated using g, with each remaining scalar changed
to c_i/(a_i-a_e). The induction hypothesis applies precisely because
it allows arbitrary nonzero rescalings. This proves the assertion.

Finally put D=d+1 and c_e=1. Let Q be the product of all f(a_e).
By multilinearity QP after substitution is polynomial of total degree
at most m in the free coefficients. Multiply once more by Q to
exclude invalid probes. The resulting nonzero polynomial has degree
at most 2m < p, so some field assignment is nonzero. This last
step converts formal nonvanishing into the stated finite list.

Interpolate in y through degree at most n/2 using ordinary finite-field
Pfaffian elimination. To recover a matching at a hit, expand at a vertex and **force** any
incident term with nonzero contribution, continuing on the smaller
Pfaffian with the red target adjusted. Each step is justified by a
nonzero sum, even if other contributions cancel.

## Application to the recursive network

Use the split-state graph and target one of [spanplay.md](spanplay.md).
The following proof works over any of the fields above and with any
nonzero fixed edge rescalings.

For a two-terminal network, divide its active matching sum by its
idle monomial. A route of length l uses l arcs and removes l-1
internal idle edges, so its ratio has total degree one. Relative
signs factor locally: replacing one assignment arc by a path inserts
its internal states in the assignment permutation, multiplying the
permutation sign by (-1)^(l-1). Fixed edge signs also give a product
of local ratios. Equivalently give each omitted idle edge a negative
inverse factor.

A series composition multiplies its two ratios and a negative inverse
idle variable at the join. A parallel composition adds the ratios.
The two branches have disjoint internal variables, since no endpoint
idle edge is included in a branch ratio. Thus the sum rule applies
at every diamond, and the active ratio has depth zero at every
height. Idle factors and fixed external assignments only give
monomial multipliers.

Pin one link between copies. Balance forces the entire link ring
and forbids assignment 00 in each copy. Target one then forces
assignment 01 in copy one. What remains factors over copies up to
a fixed sign and monomial, as the cross pairs are fixed and the
remaining permutations are independent. In each copy pin the
initial entrance of assignment 11. With 00 forbidden this forces
02,11,20. In copy one use the entrance of 10 instead, giving
01,10,22. Each remaining factor is now a product of active network
ratios and monomials. These local pins occur in parallel.

Consequently **d=2 suffices**. A universal list of at most p^3
probes hits the target, even though the number of levels in the
linear-test game is unbounded. The example itself has an explicit
combinatorial solution. The point is that the same algebraic list
works without being told the graph structure.

## Verification and limit

[poles.py](poles.py) implements the probes and finite-field coefficient
tests. Run beside [spanplay.py](spanplay.py). It compares signed
coefficients with explicit recursive expansion on 100 random graphs
and checks three network instances with cancellation at unit weights.
The tests are finite, with no proof-assistant formalization.
No constant depth bound is established for arbitrary target families.
