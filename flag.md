# Primitive degree and diagonal motion for arbitrary inverse blocks

Let G be a simple graph with a perfect matching. Give each edge
its own variable over the rationals, forming the generic skew
Tutte matrix A. Mark the variables by powers of z with arbitrary
binary integer costs. Write W(z) for the column space of the
marked inverse restricted to rows X and columns Y.

**Theorem.** For arbitrary X,Y, deterministic polynomial time
suffices to compute the primitive Plücker degree of W(z), also
after any given integer row shifts. One can decide diagonal
motion W(z)=diag(z^p) W(1) and recover slopes in polynomial time.
No containment, isotropy or connected support is assumed.

The degree is the largest polynomial coordinate degree after
clearing denominators and dividing out the gcd. As in
[divisor.md](divisor.md), ordinary rank r and degree d imply
r + 1_{d>0} <= h <= r+d for constant row rank h. Diagonal motion
gives an exact coefficient basis by [ratios.md](ratios.md).
Higher degree without diagonal motion still leaves a gap.

## A determinantal divisor with required columns

Choose a column basis J within Y by ordinary mixed rank tests.
Let R=V minus J, C=V minus X, L=A[R,V], F=A[R,C]. Work first
with unmarked variables. By Jacobi the Plücker coordinates up to
sign and a common scalar are the determinants of all full row
minors of L containing the columns C. Call these flag minors.
At least one is nonzero. Denote their gcd by g and the ordinary
maximal-minor gcds of L,F by a,b. Then

    lcm(a,b) divides g,     g divides ab.                     (1)

The first claim follows by expansion. Locally at any prime,
write L=D T by Smith reduction with T surjective and det D
of valuation ord a. For T the required-column divisor is just
the maximal-minor divisor of T[:,C]: normalize those columns
by their Smith factors and extend them to a basis modulo the
prime using the remaining columns. Its valuation is at most
ord b since F=D T[:,C]. This proves (1).

We compute an optimal monomial of g by the common ternary
perturbation in [tall.md](tall.md). For each edge variable x
it suffices to identify a polynomial associated to g over the
univariate ring obtained by treating all other variables as
field coefficients. Indeed an association here means the ratio
is independent of x, so their unique initial monomials have
equal x-exponent by clearing scalar denominators. Our sources
will be b, a supported component Pfaffian P, or one fixed nonzero
flag minor M. The tall theorem optimizes b and M, and perfect
matching optimizes the Pfaffian. Use identical perturbed weights
throughout, with the same edge order even for submatrices.

## First reductions at x

Write x=A[i,j] for i<j. Since a divides det A, its only possible
nonconstant local factor is the unique supported component
Pfaffian P involving x. If none exists or a is a unit, use b
by (1). If a has degree two, use M because every flag minor
has degree at most two in x.

Here is the test for a, recalled from [divisor.md](divisor.md).
At P the full matrix has corank two and simple positive Smith
orders. The same simplicity holds for L by restricting an
inverse. Its corank counts kernel vectors of A supported on R.
The reduced Pfaffian adjugate has rank two, with invertible
block on i,j since the derivative in x is nonzero modulo P.
Restrict its columns indexed by J to those two endpoints.
Their rank subtracted from two is the required corank by the
rank-two skew decomposition. In corank one, any nonzero such
column spans the line w of endpoint values of kernel vectors
supported on R. These entries are independent of x. Compare
directions by signed cross products of deletion Pfaffians using
supported-component factorization as in divisor.md.

Henceforth a has degree one, locally P. If either endpoint is
outside R, use P since the flag minors have degree at most one.
Otherwise put D=R minus {i,j}, N=ker A[D,V] and let q be the
nullity of A[D,C]. All these kernels can be taken over the
field excluding x. If q=0 use P by (1). If q=2 use M: the
two kernel columns supported in C force all x-dependence
into a common two-by-two determinant, by changing basis among
the required columns. Only q=1 remains.

## The one-dimensional case

Let v span the kernel on C extended by zero. Write B(x) for
the two rows i,j of A acting on N and p=(v_i,v_j)^T.
The local b is the gcd of the entries of B(x)v by
[tall.md](tall.md). Use its rank test. If b is a unit use P.
Otherwise p is nonzero and

    B(x)v = f(x) (v_j,-v_i)^T

for a monic linear f, locally b. After dividing by f, the flag
gcd is the gcd of the entries of the row

    p^T B(x) on N.                                            (2)

Indeed change basis in C to put v first. The other required
columns are independent on D. Eliminate them there, and
use remaining rows of D to pivot on optional columns.
Equivalently choose an invertible change among optional columns
so their first part completes the pivots on D and their remaining
part maps to zero modulo the required image on D. Such changes
preserve the flag ideal by multilinearity in both directions.
Subtract required columns to clear that remaining part on D.
Every nonzero flag minor now uses all pivots and one additional
column, giving a determinant of B(x)v with the image of that
column, times a common unit. These additional columns together
with v span N, and (2) kills v.

The slope of (2) is nonzero. The projection of N onto i,j is
surjective since it contains the two inverse columns i,j after
field extension and the inverse ij entry is nonzero. At the
root of P the matrix B drops rank by exactly one, with left
null line w by elimination of the independent rows D. It has
no other rank drop because its maximal-minor gcd is locally a.
Thus if p is parallel to w use M (the common degree is two).
Otherwise (2) has unit gcd, so g is locally f and must be
associated to P. The issue is how to compare p to w without
symbolic mixed determinants.

## Two boundary cases

If p lies on a coordinate axis, comparison is immediate. Otherwise
let U be the support of v and K=D intersect U. Apply the boundary
argument of [tall.md](tall.md). For vectors u supported on U
satisfying A[K,U]u=0, the image

    (u_i,u_j,(Au)_i,(Au)_j)

is a two-dimensional totally isotropic plane for the split form.
Indeed b nonconstant gives the quadratic identity there by
the external-row specialization of tall.md. Test the dimension
of its projection onto the first two values by ordinary ranks.

**Line.** Take a basis T of the rows K on U. Border A[U,U]
to an invertible skew matrix using nullity-many new vertices
adjacent to U minus T. This works because the old kernel injects
onto those coordinates, as in divisor.md. The new inverse columns
indexed outside T span the kernel of the rows T of the bordered
matrix. Their old parts span exactly the prescribed solution
space since rows T have zero entries on new vertices. Hence a
nonzero endpoint restriction of such a column supplies p up
to scale. Compare with w via signed deletion Pfaffian products.
Use the enlarged field here, with the same original variables.
The auxiliary graph induces the original edges on old vertices.

**Plane.** If the two values vary freely, the output pair on this
space is a skew linear function of the values. It equals f(x)
times the standard alternating matrix, by the nonzero vector p.
At the root of f both output rows therefore vanish on the
solution space. Start with a row basis of K on U, adjoin i,j
(independent modulo those rows over the function field), and
extend to a full row basis T of A[U,U]. The principal matrix
on T is nonsingular: for a skew matrix the same indices give
a column basis, and restriction to a row basis preserves column
independence. Its Pfaffian vanishes at the root of f because
the two added rows there lie in the span of the initial rows,
which are independent of x. Thus f is associated to its unique
x-dependent component factor. Compare this component to P by
vertex set. Distinct roots force degree two by (1), so use M.

For equal roots one must still distinguish one copy of P from
two. Let S be the supported component of P in the full graph.
Two copies divide every flag minor iff S lies in R and **no**
feasible even factor of a flag minor has an arc crossing S.
Indeed every vertex of S has degree two in P squared for the
vertex grading. This exhausts both available incidences and
rules out crossings, since distinct surviving edge multisets
cannot cancel. Conversely all tails in S then use all heads
there. Deleting crossing entries leaves all the determinants
unchanged by odd-cycle cancellation. Every nonzero determinant
splits off det A[S,S]=P squared. Test by maximizing crossing
count with mandatory tails R and mandatory heads C. It is not
necessary that S be contained in C. If two copies occur use M,
otherwise use P.

## Algorithm and scope

This gives the full initial exponent vector, using polynomially
many ordinary matching and mixed minor tests and weighted even
factors. All crossing and edge objectives are symmetric, and
required head and tail bonuses preserve cycle sums under reversal.
The [weighted even-factor algorithm](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf)
therefore applies. Grouping determinant terms by edge multiset
is essential: odd cycles cancel and even cycles reinforce.
A support permutation alone would not justify any rank test.

As in divisor.md, subtract the width of g from the global width
of the marked flag minors. Marking is an automorphism after
adjoining z and its inverse, so no additional nonunit gcd
appears. Row shifts change the global optimization by head
charges only. For diagonal motion, choose candidate slopes from
minimum-degree differences along fundamental exchanges on a
spanning forest and test whether the shifted primitive degree
is zero. Free component offsets do not affect any nonzero entry
of the normalized identity chart. This proves the theorem.

[flag.py](flag.py) implements the red-blue case for a given column
basis J. It compares degrees with direct signed determinant gcds
and samples slope decisions against complete basis equations.
It uses the small-instance certified LP backend of [pencil.py](pencil.py),
which is not a polynomial runtime implementation of the cited
algorithm. Tests do not cover every branch or constitute formal
verification. The result does not compute arbitrary static
coefficient rank or solve general deterministic Exact Matching.
