# A variable cross-ratio in marked matching

The obstruction in [threepins.md, Section 5](threepins.md#5-why-four-constant-lines-can-fail)
forces a fourth direction that depends on the input indeterminates.
Here we allow that dependence. The algorithm detects all relevant
kinds of specializations without computing a single algebraic root.

**Projection theorem.** Let A be a rectangular matrix with a
different indeterminate at each allowed position and zeros elsewhere.
Use the algebraic closure of the rational function field over Q.
Seek plane vectors h_v, one per column, satisfying

    sum_v A_iv h_v = 0             for every row i.              (1)

Each column is unrestricted, forced to zero, or restricted to
one of four lines spanned respectively by

    (1,0), (0,1), (1,1), (1,z),         z different from 0,1.

There is a deterministic polynomial-time test for whether **some**
z and solution separate two given columns x,y, meaning
det(h_x,h_y) is nonzero. In fact the algorithm gives a polynomial
list of pair-separation patterns, each realized simultaneously
by one solution. Every solution's pattern is contained in a
listed one.

**Matching consequence.** In [the marked-list problem](repairpairs.md)
with deficiency r=2p and at most four bad parallel classes per
list in every completable context, reduce each list to at most
binom(r,2) edges in deterministic r^O(r) times polynomial work.
This is sharp for preserving each outside choice. For an arbitrary
positive class bound t one may use d=ceil(t/4) in place of
ceil(t/3) in the symmetric-power size bound of [threepins.md](threepins.md).
The dependence on t remains. This does not give unrestricted
polynomial time for Exact Matching.

## 1. Ordinary rank and a finite lattice

Write D_v for the given domain and let a tuple U choose in each
D_v zero, a listed line or the plane, subject to containment.
Order tuples by inclusion, taking sums and intersections componentwise.
Define

    Y_i(U) = sum of U_v over neighbors v of i,
    b(U)   = sum_v dim U_v - sum_i dim Y_i(U),
    delta  = max b(U).

Use **ordinary** to mean z independent of the entries, for instance
a rational constant different from 0,1. The dimension of the
solution space is then delta. We use
[Hirai and Iwamasa, Theorem 1.1, Corollary 2.2 and Section 3](https://arxiv.org/pdf/2004.10443)
for generic block matrix rank, the min-max formula and an optimality
witness. Each block of (1) is one variable times a constant map
of dimensions at most two, padded by zeros as necessary. In the
nullity formula, a choice of input subspaces must pay the dimensions
of their images summed at each row. Unlisted lines may all be
replaced by the same listed line: no input dimension changes and
no row dimension increases. Thus ordinary nullity is independent
of the four distinct directions. This applies also over an
extension field independent of the entries.

The maximizers form a lattice. The function b is supermodular
by the dimension identity, Y preserving sums and

    Y_i(U intersect V) contained in Y_i(U) intersect Y_i(V).

For maximizers this containment is equality in every row. Denote
the least maximizer by M. In an ordinary generic solution the
smallest tuple containing its values is M. Indeed every maximizer
has at least delta solutions in the sense of dimension and thus
contains the whole kernel. Conversely if a tighter domain still
contains the kernel, maximizing in that domain gives another
global maximizer. A generic solution here and below is a linear
combination of a kernel basis with fresh independent coefficients.

For any tuple X use the following separation test:

* both columns must be nonzero in X and cannot both be the same
  listed line,
* on T={v : X_v is nonzero}, the scalar kernel of A[:,T] must
  project onto two dimensions at x,y.

The latter image dimension is the nullity on T minus the
nullity on T with x,y deleted. Ordinary scalar ranks are
bipartite matching sizes by distinct monomials. For M this
test gives the ordinary generic pattern by the perturbation
argument in [threepins.md, Section 2](threepins.md#2-why-these-conditions-suffice),
which works for any fixed finite set of lines. A nonzero
polynomial on a solution space remains nonzero at a generic
point, so all passing pairs occur together.

## 2. Only one extra dimension is possible

Fix any allowed z, now possibly algebraic over the entry field.
Let s be the solution dimension and h a generic solution.
If s=delta then the ordinary generic pattern contains its
pattern. Indeed a maximal minor still nonzero at the chosen z
gives a rational kernel parametrization regular there. Any
generic determinant identity persists by clearing denominators.
In particular this covers every z algebraic over Q.

Suppose s>delta. Let X be the smallest tuple containing h.
Among its plane entries group the vectors by their actual
projective directions, calling the resulting groups free classes.
Let c be their number and T the support of X. Write s_i for the
dimension spanned by the actual neighboring h vectors in row i.
If A has m indeterminates, the joint transcendence degree of
A,z,h over Q is m+s. Conversely one can describe these data by

* one parameter for z, one amplitude per supported column,
  and one slope per free class,
* all but s_i coefficients of each row i.

Indeed (1) solves for the omitted coefficients using independent
neighbor vectors. Consequently

    s <= 1 + |T| + c - sum_i s_i.                                (2)

For a free class C, call a row pure for C if its supported
neighbors are nonempty and all lie in C. There are at most
|C|-1 such rows. The submatrix on those rows and C has a
scalar kernel vector nonzero throughout C, given by the
amplitudes. Every nonempty subset of the rows must have
strictly more neighbors than rows. Otherwise a minimal violating
subset has equally many neighbors and a perfect transversal
by Hall, forcing their amplitudes to zero by an invertible
generic square submatrix.

The difference dim Y_i(X) minus s_i is one precisely for
these pure rows and zero elsewhere. Also the total input
dimension is |T| plus the sum of |C| over free classes.
Substituting in (2) gives

    delta < s <= 1 + b(X) <= 1 + delta.

Thus s=delta+1, X is optimal, and every free class has exactly
|C|-1 pure rows. On C these rows have rank |C|-1 by Hall,
forcing all scalar kernel coordinates there to be proportional
even after taking all rows into account. This proves the
separation test of Section 1 for X as well: an unlisted
common direction is detected by the scalar test. No specialized
rank calculation at an algebraic root is needed.

## 3. Which optimal tuples occur?

A nonminimal maximizer X is join-irreducible here if it is
not the sum of two strictly smaller maximizers. Equivalently
it has a greatest strict predecessor P among maximizers.
For such X let B_X be the matrix induced by (1) from the
direct sum of X_v/P_v to the direct sum of Y_i(X)/Y_i(P).
It is square by equal b values. It is ordinarily nonsingular:
on P and X the kernels have dimension delta, and the map on
P is onto its indicated row spaces. A quotient kernel vector
would therefore lift.

**Criterion.** In addition to M, output the pattern for each
join-irreducible X whose det B_X has a root other than 0,1
as a polynomial in z over the entry field, in the bases
specified below.

First suppose a special solution space has dimension delta+1
and smallest tuple X as above. If X=M, the separation test
in Section 2 already gives exactly the ordinary pattern, so
no additional output is needed.

For X different from M, every strictly smaller maximizer U
inside X has kernel dimension delta at this z. Otherwise its
kernel is the whole solution space, contrary to minimality
of X for the generic solution. Suppose X=U+V with both
strictly smaller maximizers. Their intersection is optimal
and its map is onto its indicated row spaces. Split any
solution on X into pieces on U and V. Their row images
are opposite and lie in the row spaces of the intersection
by Section 1. Correct the pieces by a preimage there to
make both solutions. But the two smaller kernels each have
dimension delta and share the intersection kernel of that
same dimension. Their sum cannot have dimension delta+1.
So X is join-irreducible and the quotient is singular.

Conversely, take a root of det B_X other than 0,1. It cannot
be constant algebraic over Q by ordinary nonsingularity.
We must check that the map on P still has full row rank there.
The same incidence variable can occur in the map on P and
in B_X only if the corresponding predecessor column and row
are the same line and both enlarge to the plane. Thus in
the predecessor all shared variables occupy scalar-to-scalar
positions.

If the predecessor lost rank, a nonzero maximal minor of
that map and det B_X would have a common irreducible factor
depending on z and at least one entry, by clearing denominators
and unique factorization. This factor can involve only shared
entries and z. Expand the predecessor minor in all nonshared
entries. In each nonzero coefficient the chosen monomial
fixes which shared scalar rows and columns are still unused:
their dimensions are one. The coefficient therefore factors
as a polynomial in z alone times an ordinary determinant on
the remaining shared positions, with zero at missing positions.
Indeed the shared maps act as identity in consistent line
bases, and grouping the unused rows and columns fixes the
permutation sign. No mixed irreducible factor can divide
such a coefficient. This contradiction proves full row rank
on P. The zero-row case is automatic.

The quotient kernel now lifts to an extra solution on X.
Section 2 bounds the entire kernel by delta+1. Its generic
tuple is a maximizer at most X and cannot be contained in P.
It must equal X. This completes the criterion. In particular
different roots of one quotient need only one output pattern.

## 4. Polynomial implementation

To optimize b under lower and upper bounds L <= U <= H,
take the block map from H/L to Y(H)/Y(L). Its ordinary
nullity plus b(L) is the optimum, by the same rank formula:
the image of U/L at a row is Y_i(U)/Y_i(L).
Unlisted line choices can still be merged without violating
the bounds. Run this calculation at z=2. By trying coordinate
upper bounds and taking intersections find the least maximizer
subject to a required listed line in a column, whenever the
global optimum is retained. Also find M without requirements.

These at most four times the number of columns, plus M,
suffice. Every optimal tuple is the sum of M and the least
maximizers for the individual line requirements it satisfies.
Thus every join-irreducible appears. For each candidate other
than M sum all strictly smaller candidates including M. If
the result is the candidate itself, discard it. Otherwise
the sum is its greatest strict predecessor.

Choose standard plane coordinates and the displayed generators
for lines. For the plane modulo a line use the determinant
against its generator as output coordinate, and use a standard
basis vector transverse to the line as input lift. A line
output uses one coordinate on which its generator is one.
All quotient entries are incidence variables times polynomials
of degree at most one with small integral coefficients.
For an l by l quotient write F=det B_X. Test whether

    deg F > ord_0 F + ord_1 F.                                   (3)

Here all three numbers can be computed without expanding F.
At zero use the given matrix; at one substitute z=1+t;
at infinity use t B_X(1/t), whose order is l minus deg F.
The following computes the order at t=0 over a finite field.

If the constant block matrix with its independent incidence
variables has full generic rank, stop. Otherwise Hirai–Iwamasa's
optimality witness gives input subspaces and row subspaces
containing their respective images with total input dimension
exceeding total row dimension by a positive number k. For
blocks smaller than two discard padding by projecting input
and output spaces and taking the actual image sums. Equivalently
apply the nullity formula with the padding nullity removed.
Use blockwise constant basis changes to make these spaces
coordinate spaces. Divide their input columns by t and multiply
their output rows by t. Entries remain polynomial since the
constant images were contained there. Each block still has
one independent variable. This reduces the determinant order
by k. Sum the reductions. The order is at most l for any
nonzero reduced determinant; if exceeded, ignore this prime.

For bit complexity repeat over sufficiently many small primes.
Each characteristic-zero degree or lowest-order coefficient
used above has a nonzero integer monomial coefficient of
O(l log(l+2)) bits by determinant expansion, including the two
substitutions. For instance its absolute value is at most
l! 8^l. Use primes with product above that bound and take
the minimum valid order separately for each calculation.
Reduction cannot lower an order, and some prime preserves
the selected coefficient. Degrees in intermediate entries
grow by at most one per scaling. Thus the algorithm has
polynomial bit complexity.

## 5. Reduction of the lists

Use the exposure representation and scan of
[threepins.md](threepins.md). In a genuine context, quotienting
by the other p-1 pairs gives a plane. Earlier failing pairs
touch zero or belong to at most four directions. A projectivity
takes three of them to the first three lines and the fourth
to the moving line. With fewer directions use any extension.
The quotient map is a legal solution for the resulting z.

For each candidate xy start with full domains. If no pattern
contains xy, reject this branch. If a pattern contains xy and
none of the earlier retained pairs, accept. Otherwise try
an earlier retained pair uv and impose one of six restrictions:
set one of u,v to zero or put both on one of the four lines.
Intersect with current domains. Keep only children whose
ordinary delta strictly decreases. Try all earlier pairs.

To justify pruning, follow a genuine map separating xy at
the first working candidate. If M separates xy, there is
an earlier pair separated in M, or we have already succeeded.
Choose a restriction killing this earlier pair while preserving
the genuine map. It decreases delta: otherwise the new domain
contains an old maximizer, hence contains M, contradicting
that the earlier pair can be separated on M.

If M does not separate xy, the genuine map must occur at
an extra-dimensional value with X different from M. Take
an earlier pair separated in that X and impose a restriction
killing it while preserving the genuine map. If delta stays
unchanged, the restriction contains M. The kernel on M at
this root has dimension delta because M is strictly smaller
than X. It cannot separate xy by regular specialization.
The new restriction cuts the larger kernel strictly while
containing the kernel on M, so leaves only the latter.
This contradicts preservation of the genuine map.

Depth is at most 2r. Each accepted wedge increases rank by
the separating alternating form as in the earlier note, so
there are at most binom(r,2) retained pairs. All calculations
can use a common algebraic closure and generic extensions.
This gives r^O(r) polynomial-factor time per list. When p=1
ordinary completion testing alone suffices.

For a larger class bound partition the bad directions into
groups of at most four and take d independent copies of the
test. One simple implementation assigns each earlier retained
pair a copy and one of the six restrictions, then tests xy
in each copy. At a successful leaf multiply the separating
forms. Their products distinguish the accepted wedges in
degree d, giving the claimed binomial bound and a computable
parameter factor without a power of the input size depending
on t.

## 6. Examples and checks

In the four-direction example at the end of threepins.md,
restrict each pair to its indexed line and leave u,v free.
The checker finds **two** additional patterns. Only one
separates the first two x columns. That one kills u,v, as
required. With a small integer specialization of the entries
it gives z=391/27.

One quotient can also encode arbitrarily many roots. Take
2q full rows and four groups of q columns on the four lines.
Only zero and the full domain are optimal. A nonempty choice
on one line pays 2q dimensions against at most q and a choice
on two or more pays 4q. In the four column groups specialize
the scalar matrix to

    [ I   0   I   I ]
    [ 0   I   I   J ],

where J is the companion matrix of T^q-2. Eliminating the
first two groups leaves w+Jv=0 and w+zv=0. The degree-q
determinant specializes up to sign to z^q-2. The generic
degree is at most q from the final group, so there are q
distinct noncollision roots generically, all with one pattern.

There is a precise obstacle to simply adding more variable
lines to the lattice search. In a genuine rank-two quotient
let T be its nonloops. Take m distinct complete parallel
classes, assign each its own line, allow the full plane
at all other nonloops and put zero elsewhere. The resulting
tuple has

    b = 4 - m.

Indeed the kernel on T has dimension two: the prescribed
context kills r-2 independent columns, and further loops
are already zero on that kernel. Every coordinate on T is
supported, so the Hall argument of Section 2 gives full
row rank on its incident rows N(T). Thus |T|-|N(T)|=2.
Removing any one complete class C leaves scalar nullity
one with full support on the remaining columns, since a
nonzero functional killing one direction kills no other.
Hence |T-C|-|N(T-C)|=1. Exactly |C|-1 rows see only C on T.
Compared with full planes on T, each line therefore costs
|C| input dimensions but saves |C|-1 output dimensions.
For m>4 this natural tuple is strictly below optimum, since
the zero tuple already scores zero.

Run `python fourpins.py` with NetworkX and SymPy. This is
a small-instance checker: it enumerates tuples and expands
the quotient determinants instead of implementing the polynomial
block rank and valuation routines. It includes positive ordinary
nullity, several active quotients, the quadratic example and
direct matching tests of the list reduction. The proofs are
not formalized. This result handles one moving cross-ratio.
Several coupled cross-ratios and the general deterministic
polynomial Exact Matching problem remain open here.
