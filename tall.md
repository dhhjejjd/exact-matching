# Optimizing the maximal-minor gcd of a mixed Tutte block

Let A be the generic skew Tutte matrix of any simple graph G.
Use independent variables over the rationals. Take **arbitrary**
row and column sets R,C such that F=A[R,C] has full column rank.
Let g be the gcd of all its maximal minors in the edge variables.

**Theorem.** Given binary integer edge weights, one can find the
exponent vector of a minimum-weight monomial of g deterministically
in polynomial time. This gives a linear optimization oracle for
its Newton polytope. No containment of R and C, or even perfect
matching of G, is required.

The main issue is to decide whether an internal edge produces a
common root in two different row equations. A skew boundary form
turns that identity into an ordinary rank test. An application below
removes the nesting requirement of [divisor.md](divisor.md) for
inverse blocks on graphs whose supported edges connect all vertices.

## One variable at a time

Fix an edge ij with variable x. Regard all other variables as
coefficients in their rational function field. By localization the
univariate gcd is g up to a scalar in that field. Remove precisely
the rows containing x from F, leaving rows D. Write q for the
nullity of A[D,C], at most the number of removed rows.

* If q=0 some nonzero maximal minor is independent of x.
* If q equals the positive number of removed rows, take any
  nonzero maximal minor. All such minors use all removed rows.
  Their dependence on x is identical up to scalars: expand after
  changing column basis to end in a basis of the q-dimensional
  kernel. The last q columns are zero on D and give a common
  square determinant on the removed rows.

The remaining case has i,j in both R and C and q=1. Let v span
the kernel on D, extended by zeros outside C. Put

    f_i = (Av)_i,     f_j = (Av)_j.

The univariate gcd is the gcd of these two affine polynomials.
Indeed all maximal minors lie in their ideal by expansion along
the kernel column. Conversely adjoining either row to a basis
on D gives the corresponding polynomial times a nonzero scalar.
If just one is nonzero use that minor. If both are nonzero but
one slope vanishes the gcd is a unit. Otherwise their slopes are
v_j and -v_i up to a simultaneous sign. They have a common root iff

    v_i (Av)_i + v_j (Av)_j = 0.                              (1)

In that case take the minor adjoining row i. Thus in every case we
either know g is independent of x or obtain a nonzero minor whose
quotient by g is independent of x. The zero tests for f_i,f_j are
ordinary ranks after adding a row. The support L of v consists of
those coordinates whose column deletion preserves rank on D.

## Why (1) is an ordinary rank test

Let K=D intersect L and S=L minus K. In the remaining test i,j
lie in S. Write N for the kernel of A[K,L] on coordinates L.
We claim (1) holds identically iff the same quadratic expression
vanishes on **every** vector of N.

For the nontrivial direction, vary v within N to a generic vector
u. Each row of D outside L seeing L uses its own independent
edge variables into L, disjoint from A[L,L]. Solve for one such
variable per row to make that row kill u. Its coefficient is
nonzero generically because every coordinate in L was nonzero
at v. These substitutions return the original entries at u=v.
Consequently a fixed nonzero rank witness on D stays nonzero
generically, while u extended by zero is in the new kernel.
The kernel identity specializes to this family: one may write
its generator by signed cofactors of the witness rows, so no
identity with a vanishing denominator is needed. Neither the
quadratic expression on L nor N uses the adjusted variables.
This proves the claim, including when some external rows see
no vertex in L.

Consider the boundary image

    H = { (u_S, (Au)_S) : u in N, extended by zero }.

For the split quadratic form (p,q) -> p^T q this is totally
isotropic by skew symmetry. Its dimension is |S|, since the
kernel of the boundary map has dimension |K| minus rank A[L,K]
and A[L,K] has the same rank as A[K,L]. Thus H is its own
orthogonal complement for the polar form.

Project H onto the four coordinates of i,j, retaining both
values and both outputs. The orthogonal complement of this
projection within the four-space is the intersection of H with
that four-space, hence is contained in the projection. It follows
that the projection is isotropic iff it has dimension two.
This isotropy is exactly (1) on N. The projection dimension is

    2 + rank A[K union {i,j}, L minus {i,j}] - rank A[K,L].

Indeed impose the two zero coordinates and the two zero outputs
on N and subtract kernel dimensions. This completes the test.

## Extracting a single optimal monomial

Perturb all costs consistently: for m edges numbered from zero
replace cost w_e by 3^m w_e + 3^e. Every edge exponent in a
minor or its factors is at most two, so this isolates a minimum
without changing primary optimality. For each variable use the
minor selected above. Its minimum monomial has the same exponent
of that variable as the unique minimum monomial of g, since the
other factor is independent of the variable and minima multiply.
For a unit local gcd put zero. It is important to use the same
perturbation for every minor.

For a square mixed minor optimize over directed even factors
saturating the indicated tails and heads, using only allowed
arcs. For a rectangular rank maximize arc count instead. To
justify both statements group determinant terms by undirected
edge multiset. Paths have forced orientations, odd cycles cancel
by reversal, even cycles reinforce, and digons are unambiguous.
Different multisets give distinct monomials. Thus merely finding
a permutation in the support would be insufficient. All cycles
have their reverses and symmetric weights. A sufficiently large
per-arc bonus prioritizes saturation, so
[Takazawa's weighted even-factor algorithm](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf)
applies with polynomial bit lengths. The optimum modulo 3^m even
encodes the multiset itself. This proves the theorem.

For example, take the cycle 01,12,23,30 and edges 04,15,46,56,
with R={0,...,5}, C={0,1,2,3,6}. The cycle Pfaffian divides all
maximal minors. Those omitting 4 or 5 contain its square, and
deleting a cycle row gives a linear combination of cycle
cofactors times the Pfaffian by expansion along the last column.
There is no forced row. Dropping column 6 would lose the divisor:
rows 2,3,4,5 then give a monomial, while rows 0 through 3 give
the square. Thus simply truncating to nested sets can fail.

## Application to arbitrary inverse blocks on connected support

Assume now that G has a perfect matching and its edges belonging
to perfect matchings form a connected spanning graph. Then Pf(A)
is irreducible by the vertex-grading argument in
[ratios.md §3](ratios.md). Given arbitrary X,Y choose a column
basis J in Y of the inverse block on X,Y, of size r. The empty
case is constant. As in [divisor.md](divisor.md), set R=V minus J,
C=V minus X. The unmarked Plücker coordinates up to signs are

    M(U) = det A[R,V minus U],      U within X of size r.

Their gcd is needed to compute the primitive degree after marking.
Here F=A[R,C] has full column rank by a nonzero coordinate.

**Nonisotropic J.** Suppose A^{-1}[J,J] is nonzero. The entire
row matrix A[R,V] has unit maximal-minor gcd. Indeed its only
possible prime divides det A by expansion, hence is Pf(A).
Modulo this prime the skew matrix has corank two, and the
Pfaffian adjugate spans its kernel. An inverse entry within J
with nonzero deletion Pfaffian gives a nonzero two-by-two block
of this adjugate modulo the prime: its entry has smaller degree
than Pf(A). The kernel projects injectively onto J, leaving no
left dependency supported on R.

Consequently the gcd of the M(U) is exactly g from the theorem.
At each prime put the compulsory columns F into Smith form over
the local ring. After dividing out their elementary factors,
the reduced columns are independent and extend to a basis using
the other columns because the full row matrix stays surjective.
This proves equality of valuations. Compute the global width of
the M(U) by optimizing even factors with tails R and mandatory
heads C as in [plucker.md](plucker.md). Subtract the width of g
using two calls to the theorem.

**Isotropic J.** If the inverse block on J,J vanishes, use the
complementary Pfaffians on V minus J minus U instead, as in
[plucker.md](plucker.md). Add r independent dummy vertices to
G minus J, adjacent to X minus J. The augmented Pfaffian has
these coordinates as coefficients up to sign in the independent
dummy edges, one per assignment. Their gcd is the product of
supported component factors avoiding the dummies: any divisor
in the old variables divides all coefficients iff it divides
the polynomial. Therefore the primitive degree is the sum of
cost spreads on components meeting dummies, with dummy edges
given zero cost. This branch needs no connectedness promise.

In both cases marking edge variables by powers of z is a Laurent
ring automorphism, so no new common nonunit factor arises on
marking and passing to the edge function field. Removing the
common z-power leaves exactly the width after cancellation.
Row shifts by -p are allowed: add p to used heads in X in the
first case, or -p at dummy assignments in the second. Neither
changes the old common factors. Hence the diagonal-motion test
of [divisor.md](divisor.md) applies to arbitrary X,Y under the
connected-support assumption. In particular primitive degree
zero or one determines the static rank exactly.

## Checks and remaining scope

[tall.py](tall.py) compares initial monomials against signed
determinants and multivariate gcds, including projection dimensions
two, three and four. It also compares unshifted primitive degrees
against direct mixed coordinates. The small-instance LP backend
from [pencil.py](pencil.py) checks rational certificates but may
fail on large perturbations. It is not the polynomial algorithm
cited in the proof. The checks are not formal verification.

The tall-block theorem itself has no connectivity assumption.
For disconnected support, a common prime of the full row matrix
and the compulsory columns can still complicate the inverse-block
application outside the nested case. Primitive degree alone does
not in general compute static rank. General deterministic
polynomial-time Exact Matching remains unresolved here.
