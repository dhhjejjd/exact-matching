# Recognizing diagonal motion of inverse Tutte blocks

Let A be a generic skew Tutte matrix of a simple graph G with a
perfect matching. Its independent edge variables generate the field
K over the rationals. Give edges binary-encoded integer costs w.
Scale each variable by z to the power of its cost and write B(z)
for the inverse. Write B=B(1). On any sets X,Y put

    W(z) = col B(z)[X,Y],    W = col B[X,Y].

**Question.** Are there integers a_x such that, over K(z),

    W(z) = diag(z^{a_x}) W ?                                  (1)

**Theorem.** There is a deterministic polynomial decision algorithm
for (1) in each of the following cases:

* G is bipartite, with arbitrary X,Y.
* X=Y, on any G.
* The ordinary rank of B[X,Y] is at most one, on any G.

The algorithm also applies under a local circuit test below.
It computes the exponents in the positive case. Even the entire
rational subspace of costs giving (1) after clearing denominators
can be computed in polynomial time in the covered cases.

This gives a converse test for the *motion property*, beyond the
sufficient equations in [motion.md](motion.md). It is not a
converse for the existence of small representative sets. A negative
answer does not decide Exact Matching. On a positive answer,
the coefficient rank and an exact row basis follow deterministically
as in Section 5.

## 1. Normalize a row basis

Use [ordinary mixed minors](slotpivot.md) to select a row basis
I of B[X,Y]. The ranks are unchanged over K(z), by invertible
scaling of the independent variables. Write row x outside I as
the unique combination of the basis rows with coefficients
lambda(x,i). Its nonzero support D consists exactly of the i
for which replacing i by x preserves rank. An empty D imposes
no constraint. Write Z=D union {x} for a nontrivial fundamental
circuit.

Projection onto I identifies W with the whole coordinate space
on I. Normalizing the marked and unmarked spaces this way proves
that (1) is equivalent to

    lambda(x,i;z) / lambda(x,i;1) = z^{a_x-a_i}                (2)

on every nonzero entry. Thus we test for single powers and solve
the exponent differences by graph traversal. If rational slopes
are permitted by adjoining a root of z, all differences in (2)
are still integral by the order at zero. One can always use
integral slopes after shifting each connected component.

## 2. Turn each coefficient into a ratio

For a vertex set H write F(H) for the Pfaffian on the induced
subgraph, with F(empty)=1. We omit constant ordering signs.
For each coefficient we will find H with x in H and i outside H
such that

    lambda(x,i) = ± F(H-x+i) / F(H).                          (3)

These identities continue to hold after scaling. We use the
Pfaffian complement identity as in [coeffrows.md](coeffrows.md).

**Principal route.** If B[I,I] is nonsingular and B[X,I] spans
W, use columns I instead of Y. These conditions are ordinary
rank tests. They always hold for X=Y since independence of rows
of a skew matrix gives independence of the same columns, and
restricting to the basis rows is injective on the column space.

In the principal route H=V(G) minus I. Indeed lambda is entry i
of B[x,I] B[I,I]^{-1}. For an invertible skew principal matrix,
the ratio of Pfaffians after and before replacing index i by x
is that coefficient up to sign. To see it, express the new row
on the remaining indices by the basis rows and expand with its
corresponding column. Every term except i repeats an index.
Taking complements gives (3).

**Circuit route.** For each Z choose columns C whose restrictions
to Z form a basis of col B[Z,Y]. Columns outside Y are allowed
if contained in this space. Require either B[Z,Z]=0 or B[C,C]=0.
Call such a set with zero internal block isotropic. These tests
again use ordinary ranks. In this case Z and C are disjoint:
a shared index yields a zero column in the first case or a zero
row in the second, impossible for this basis and nontrivial circuit.

On Z the unique row dependency is unchanged by using C. By
Cramer's rule the ratio is that of the determinants on rows
Z minus i and Z minus x, both on columns C. Each determinant is
up to sign a principal Pfaffian of B on those rows concatenated
with C. Indeed the isotropic side forces all pairs to cross, as
the two sides have equal size. Complementation now gives (3)
with H=V(G) minus (D union C).

A singleton column is isotropic, so this covers rank one.
In a bipartite graph the inverse vanishes within each shore
by block inversion. Rows from distinct shores on Y have disjoint
column supports. Each nontrivial circuit therefore lies in a
single shore and is isotropic. Outside the promised cases the
code also tries alternative columns, without claiming a complete
search. An unresolved circuit leads to an undecided answer unless
a checked obstruction already disproves (1).

## 3. Cancel before optimizing

For each of the two induced graphs in (3), keep the edges used
in some perfect matching, by testing the remainder after deleting
their endpoints. Factor the Pfaffian over connected components of
this supported graph. These are exactly the irreducible factors
over the rationals, up to signs. To prove this, note that each
edge variable has degree at most one and occurs genuinely for
each supported edge by distinct matching monomials. Hence it
occurs in just one factor. For each vertex the polynomial is
homogeneous of degree one in the incident variables. Minimal
and maximal degrees add in products, so each factor is homogeneous
for that grading. Only one factor can use that vertex. Connectivity
now forces a single nonconstant factor per component.

Identical supported components give the same factor up to sign.
Their vertex sets suffice as identifiers: the restrictions are
induced graphs on those vertices with the same edge variables,
and any internal perfect matching can be used with the other
components. Different vertex sets have different vertex gradings.

Cancel common components, obtaining coprime polynomials P,Q in
the edge variables. The normalized ratio in (2) is a single
power exactly when P and Q are each homogeneous for w. Indeed
if P(z)Q(1)=z^e P(1)Q(z), the scaled pair is still coprime in
the Laurent polynomial ring in z with polynomial edge variables.
Uniqueness of reduced fractions makes each scaled polynomial
an associate of its original, since the extra power is a unit.
The units are rational constants times powers of z. This forces
homogeneity. The converse gives e as the difference of the two
degrees.

Thus compare minimum and maximum perfect matching costs on
each uncanceled component separately. A difference disproves
(1). Otherwise add the degrees on the numerator side and subtract
the denominator degrees. These computations take polynomial
time even with signed binary costs. No polynomial identity test
on a specified red coefficient is used.

## 4. All cost assignments at once

The graph, circuits, pivot choices and cancellations do not
depend on w. For each remaining component require w orthogonal
to its perfect matching difference span. To compute that span
start with a reference perfect matching. Optimize each member
of a rational basis of the orthogonal complement of the current
span in both directions. Any deviation from the reference adds
an independent difference. If none exists the span is complete.
There are at most the number of edges many increases, and the
linear systems use incidence differences of polynomial bit size.

In the exponent equations use any one reference matching per
component for its degree, now a linear form of w. Eliminate the
a variables from these homogeneous linear equations together
with the span conditions. This computes the claimed subspace.
The implementation tests individual cost assignments only.

## 5. Consequences and checks

The marked signed deletion matrix is Pf(A(z)) B(z), where A(z)
denotes the marked Tutte matrix. For its X by Y block concatenate
all Laurent coefficient matrices. A row relation over K holds
exactly when it annihilates W(z). Under (1), distinct powers
separate the slope groups. Consequently the coefficient rank is

    sum over distinct slopes j of rank B[{x in X : a_x=j},Y].

Take ordinary bases separately in those groups. Their union
simultaneously preserves all costs attainable after deleting x
and any odd subset of Y as in [coeffrows.md](coeffrows.md).
The result concerns support, not matching multiplicities.

[ratios.py](ratios.py) checks the algorithm against direct signed
Leibniz expansions of complementary determinants on small graphs.
The independent test compares all nonzero maximal minor ratios
against one base, by multiplying out the two cross-products and
solving for slopes. Sampled coefficient ranks provide a separate
regression check on positive cases. The final 12-vertex example
has X={3,5,8} and Y={6}. All three deletions with 6 admit costs
1 and 2. The rigid test fails and the previous vertex-potential
implementation returns two names without certifying exact rank.
Here the common factors cancel and one name suffices. No
proof-assistant verification or general decision algorithm
for arbitrary mixed blocks is claimed.

