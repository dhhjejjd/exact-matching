# Arbitrary rectangular flags and shifted degree one

Let A be the generic skew Tutte matrix of any simple graph over
the rationals with independent edge variables. Choose row set R,
allowed columns T and mandatory columns C contained in T. Assume
L=A[R,T] has full row rank and F=A[R,C] has full column rank.
A flag minor uses all rows of L and a basis of columns containing
C. Such a basis exists by extension.

**Theorem.** The Newton polytope of the gcd of the flag minors
admits deterministic polynomial-time linear optimization with
binary integer weights. Neither R nor T needs to contain the
other. There is no perfect matching assumption.

**Consequence.** For arbitrary inverse blocks in [shiftone.md](shiftone.md)
of optimal shifted degree at most one, the original static rank
and an exact row basis are computable deterministically in
polynomial time. No nesting hypothesis remains. See Section 5.

## 1. Reduction to two tall blocks

Let g be the flag gcd. Write a,b for the maximal-minor gcds of
the two tall matrices L transposed (equivalently A[T,R]) and F.
By the Smith argument of [flag.md](flag.md),

    lcm(a,b) divides g,    g divides ab.

All three divide any fixed nonzero flag minor M. Work one edge
variable x=A[i,j] at a time over the function field in the other
variables. A local associate of g suffices for that exponent of
its optimal monomial: clear denominators and use the same ternary
tie break in every optimization, as in [tall.md](tall.md). Our
possible sources are 1, a, b and M, each covered by that theorem.

If L contains at most one occurrence of x then g has degree at
most one, so either use 1 if both local gcds are units or use
M otherwise. In a tall matrix with just one occurrence, a local
nonunit occurs exactly if removing the affected row creates a
one-dimensional kernel whose vector is nonzero at the affected
column. This follows by expansion along that kernel vector.

Otherwise i,j are in R intersect T. In each tall block A[D,H]
remove both rows i,j and let q be the resulting nullity. If
q=2 on either side, use M. For the left side every full-row minor
of L then has the same x-dependence up to constants by expansion
in a kernel basis. For the right side the two kernel vectors are
supported on compulsory columns and force that same conclusion
for the flag minors. If either local gcd is a unit, use the other.

## 2. Comparing two directions

We are left with q=1 on each side and two linear local gcds.
For either tall block, let v span the kernel after removing the
pair of rows, extended by zero. Let p=(v_i,v_j), called its
direction. The entries of Av at the two rows are

    f(x) (v_j,-v_i),

where f is the monic linear local gcd, and p is nonzero.
Indeed both entries vanish at its root and their slopes are as
displayed. These tests are deterministic by [tall.md](tall.md).
Use w for the left direction and p for the right one.

If w and p are parallel, use M. Otherwise use a. To verify this,
let N be the kernel of L after removing rows i,j, with columns
still T, and let B(x) be the two removed rows restricted to N.
The kernel-column elimination in [flag.md §3](flag.md) applies
unchanged to T: after extracting b, the flag gcd is the gcd of
the entries of p transposed times B(x). In detail, use the
right kernel vector as first compulsory column, pivot the other
compulsory columns on the remaining rows, and complete those
pivots using optional columns. After clearing the pivot rows,
the unused columns together with the first span N. Each remaining
flag determinant pairs the first column with one of those unused
columns. These operations preserve the ideal by multilinearity.

The row p transposed times B is nonzero and affine. Its entries
can have a common root only at the root of a, because the
maximal-minor gcd of B is a up to a unit, by the same elimination
without compulsory columns. There the left null line of B is w:
the original left relation restricts to w, and a simple root
allows only one dimension of rank loss. Thus parallel directions
give degree two for g, exhausting the degree of M. Otherwise g
is associated to b, hence to a since a divides g. No assumption
that the slope of this affine row is nonzero is needed.

## 3. Boundary data

Axis directions are read from the support of v. For both
coordinates nonzero, let U be that support and K the intersection
of U with D minus the two endpoints. On vectors u supported
on U satisfying A[K,U]u=0, consider the image

    (u_i,u_j,(Au)_i,(Au)_j).

By the external-row specialization and split quadratic form in
[tall.md](tall.md), this is a two-dimensional totally isotropic
space. Its projection onto the first two coordinates has dimension
one or two. Recall the constructions in [flag.md](flag.md):

* In the line case the direction is determined by internal
  equations. Retain a row basis of K on U. Border A[U,U] to
  invertibility with nullity-many fresh vertices adjacent only
  outside the retained rows. Inverse columns indexed outside the
  retained rows span their kernel, so a nonzero endpoint pair
  gives the line by signed deletion Pfaffians. Two lines can be
  compared by signed factorization, with distinct fresh labels
  for the two completions.
* In the plane case the output is f(x) times the alternating
  matrix applied to the values. Extend a row basis of K on U
  together with i,j to a full row basis of A[U,U]. The principal
  matrix on that basis is nonsingular by skew symmetry. Its
  Pfaffian vanishes at the root of f because both output rows
  there belong to the span of the retained internal rows. Thus
  f is locally associated to a supported component Pfaffian P
  on a vertex set S contained in U. In particular P divides
  this side's gcd in the original polynomial ring by primality.

For two planes, sharing a root is exactly equality of the two
component sets by irreducibility and vertex gradings. If the
roots differ, use M by divisibility. If they coincide we need
to know whether P squared divides g. This is exactly the test
S contained in R intersect T and no feasible flag even factor
crossing S. Indeed two copies exhaust the vertex degrees on
S. Conversely all tails in S then use all heads there, and
each nonzero determinant splits off det A[S,S] after deleting
crossing entries. The signed multiset argument of tall.md
justifies the deletion. Use M for two copies and a otherwise.

## 4. One line and one plane

Let P,S come from the plane side, and write A[D,H] for the
line side. **S is contained in D** because the columns on each
side are contained in the rows of the other. Write U for the
line-side kernel support in Section 3. The following test decides
whether P divides the line-side gcd. Once decided, apply the
same distinct-root or square test as for two planes.

**Internal case, S contained in U.** Sharing is impossible.
Suppose otherwise. Modulo P the line-side kernel has a vector
supported exactly on U: specialize its original generator, which
is independent of x. Put K as in Section 3. The rank of
A[D intersect U,U] is unchanged modulo P. Indeed the internal
kernel before adding the two rows is independent of x. Its
boundary image has a one-dimensional value projection and a
nonzero pure-output vector. Varying x only shears outputs by
the alternating matrix applied to values. The pure-output vector
persists, and all outputs lie on its line: the output of a
generator with nonzero value is perpendicular to that value by
isotropy, as is the pure output. So adding the two rows raises
rank by exactly one even at the root.

Every remaining row in D outside U seeing U has its own
independent variables on U, still independent modulo P since
S is internal. Each such row cuts the kernel by one dimension
modulo P. In fact without the row there is a solution nonzero
on its neighborhood, namely the final full-support solution.
The solution space without the row is defined over the field
excluding its variables, so a generic equation on that
neighborhood cannot vanish on the entire space. This argument
also works in any sequential ordering. Thus the internal
nullity exceeds the number of these rows. Since it was unchanged,
the generic matrix could not have full column rank on U, a
contradiction.

**External case.** Pick s in S outside U and a supported edge
st of P. If t is also outside U, sharing is impossible. Indeed
under sharing the line-side kernel modulo P vanishes at both
ends. Removing the two rows s,t leaves a matrix independent of
y=A[s,t]. The kernel vector with those endpoint zeros would
therefore give a nonzero kernel even generically: impose both
zeros and all rows, making the equations independent of y.

Otherwise use y as local variable and remove s,t from the line
side's rows. Nullity zero rules out sharing. Nullity two forces
sharing, since the flag gcd is locally associated to this side's
gcd by Section 1, and the other side supplies P.

At nullity one, sharing holds exactly when the line side has
a nonunit local gcd in y and its new kernel direction is the
t-axis. Necessity follows by specializing the original vector
modulo P, with support U. For sufficiency let alpha be the new
line-side root and beta the root of P in y. Take the new
line-side kernel vector l at alpha and the plane-side kernel
vector v at beta. The latter is the original plane generator
reduced modulo P, viewed over the field excluding y. This
identification is valid because the residue field is the same
in either linear presentation of P. Its coordinates on S are
nonzero since its original support contains S and the generator
was independent of x. The scalar

    l transposed times A(y) times v

vanishes at alpha and beta by skew symmetry and the two support
inclusions. Its slope is nonzero since l_s=0 and l_t v_s is
nonzero. Hence the roots coincide. This completes the local
test without comparing a mixed determinant to a Pfaffian by
general identity testing.

All steps use polynomially many ordinary ranks, supported
factorizations and weighted even factors. For the crossing
test require tails R and heads C, allow heads only in T and
maximize crossing count using dominating incidence bonuses.
Cycle reversal preserves costs, so the [weighted even-factor
algorithm of Takazawa](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf)
applies. Opposite orientations of odd cycles cancel. Distinct
surviving undirected multisets give distinct edge monomials.

## 5. Removing the nesting condition at shifted degree one

Use the notation of [shiftone.md](shiftone.md). Write J for any
column basis of the inverse block on X,Y and p for an optimal
shift. In degree one the shifted plane has the form

    col [ H, a + z b ],

with constant core H of rank r-1 and a,b independent modulo H.
For any group of rows take an ordinary basis I of its restriction.
Contract I, meaning impose zero on those coordinates and project
to the remaining coordinates. The resulting primitive degree d
is computed by the theorem with

    R=V minus J,    T=V minus I,    C=V minus X.

Indeed its coordinates are precisely the original Plücker
coordinates on bases containing I, up to signs. Use adjusted
endpoint costs as in shiftone.md and subtract the divisor width.
The fixed shift on I does not affect width. Marking the variables
is a Laurent ring automorphism as in flag.md.

The rank of the core on this group is exactly |I|-1+d. If the
core spans the I coordinates, use constant core columns to clear
the moving column on I. The two corrected vectors stay independent
modulo the remaining core, so d=1. Otherwise the core has rank
|I|-1 there and the moving coefficient must vanish in every
contracted vector, so d=0. Rows outside I in the group contribute
no further core rank because they are dependent on I even before
restricting to the core columns.

This supplies the missing input to the path calculation in
shiftone.md for every row subset. In particular it gives an
exact greedy row basis with no assumption on J relative to X.

[rectflag.py](rectflag.py) checks initial monomials by signed
determinants and multivariate gcds, and compares nonnested static
ranks against deletion Pfaffians. The tests use small-instance
enumeration and a rationally checked LP backend, not the claimed
polynomial runtime algorithm. They are finite checks, not a
formal verification. Higher shifted degrees and general
deterministic polynomial-time Exact Matching remain open here.
