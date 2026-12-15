# Unrestricted flat stars by symbolic linear matroid parity

The exit list in [fibers](fibers.md) can be removed. We use
two facts. In the parity search, a test involving a long
chain of blossoms can still depend on only a few entries of
the original representation. In the transfer calculation,
these few entries can be tested on a common formal branch
without specializing every matching minor.

## 1. Statement

Take h independent hubs, disjoint sites and outside vertices.
Each site has positives U and negatives V with |U|=|V|+1.
The blue U–V graph can match V leaving any one specified
positive free. Allow arbitrary blue edges from hubs to negatives,
arbitrary red edges within the positives of individual sites,
and an arbitrary blue exterior graph on positives and outside
vertices. As in [tokenstar](tokenstar.md), the decomposition
and edge roles are given.

**Theorem.** The full spectrum of attainable red counts,
with a perfect matching per count, can be found deterministically
in f(h) poly(N) time for input size N.

In particular we need no bound on hits per site, plan
compatibility, internal planarity or exceptional vertices.
The parameter function is very large. The result concerns
this decomposition. It does not settle deterministic
polynomial time for general Exact Matching.

We use the search procedure of Hamada and Iwata,
[A Shortest Augmenting Path Algorithm for Linear Matroid
Parity, v2](https://arxiv.org/html/2610.03030v2), abbreviated HI
below. We rely on their search correctness and order properties.
The bounded dependence argument in Section 3 uses the actual
order of that procedure. An arbitrary sequence of masked
pivots would need a separate argument.

## 2. A symbolic representation

As in [paritypool, Sections 2 and 6](paritypool.md), guess
a group T of t hubs for each intended site using r>0 red edges.
The number of exterior exits there must be x=1+t−2r.
Separate all sites receiving a hub by a binary projection on
their names, including those with zero reds. At most h−1 bits
are needed if h>0. Guess distinct projected names for the paid
groups. With no hubs the problem is ordinary matching.

For each candidate use a local plan of r disjoint red edges
(p_j,q_j) with endpoint set E. Recall why short lists suffice.
Fix a singleton matching, and from each other neighbor in U union T
of each negative draw an arc to its mate. The sources are T
and the free singleton. Linkability of the t+1 endpoints and
exits is equivalent to the local assignment by alternating paths.
Use the [cut-list profiles](sparebox.md#1-short-lists-of-cuts)
for t+1 demands. A projected pass implies a true pass and some
mask preserves every test for a true tuple. Thus one edge per
ordered profile pair and a guess of r such pairs suffice.
Use the same local list index per group, discarding candidates
without that entry. Only the intended payer needs a specific
index. There are f(h)(1+log N)^f(h) choices overall, absorbed
into parameter times polynomial time. For x=0,1 use the
ordinary graph construction of [tokenstar, Sections 3–4](tokenstar.md).
Outside the pools keep the blue graphs and remaining hubs.
Keep exterior edges throughout.

For x≥2 use [fibers, Sections 2–3](fibers.md#2-the-terminal-matrix).
Here are the coordinates, with signs made explicit. Let A be
the generic internal matrix on rows V and columns U, and D
the generic matrix from V to T. Choose u0 outside E. Set

    M = A with column u0 removed,
    y = M^(-1) A[:,u0],        R = M^(-1) D,
    z_u = R[u,:]/y[u] for u≠u0,       z_u0 = 0,
    G[j,:] = z_(p_j) − z_(q_j).

All permitted positions have distinct variables before row
normalization at a matching of M. Generic minor nonvanishing
is therefore exactly the ordinary support-matching test,
since the monomials are distinct. Normalizing the matched
entries to one does not change this. Discard a plan if no
choice of x exits works. Test by adding x dummy rows adjacent
to U outside E in the assignment on columns (U minus E) union T.

Section 4 partitions candidates into f(h) types. Choose one
type per group, rejecting empty pools. Over a common field
we arrange that G is identical in the pool and that each
site **individually** has its full generic parameter field
embedded. There is no assertion of independence between sites.
In particular every y coordinate is nonzero. G has rank r:
for a feasible set X of exits the t+1 rows (1,z_u), u in
E union X, are independent. Indeed these rows, over all u,
give the kernel coordinates of the assignment matrix with
T included, up to column scalings and signs. Explicitly a
kernel vector of [A,D] with hub part b and u0 entry a has
remaining entries −y a−R b. Restriction to E union X is
invertible by the feasible complementary minor. Subtract
the rows in each planned pair to obtain the rank assertion.

Use one private coordinate e_i per pool member and shared
coordinates

    W = field^T / rowspan(G)

within that group. Write brackets for images in W. Represent
a port u at i by e_i + [z_u]. Add a private unit d_j per duty,
paired with the vector of p_j at any candidate. Represent an
ordinary vertex by a private unit. Each allowed exterior or
ordinary edge offers the pair of its endpoint vectors.
Use separate parallel copies for separate options. Seek
a parity basis, meaning a set of pairs whose columns together
form a basis of the entire ambient space.

To verify the representation, take the column-name space with
positions for all pool positives and the t hubs. Quotient by
the rows of the stacked site matrices [A_i,D_i], using shared
hub columns, and the rows G in the hub positions. These
relations are independent by the M_i pivots and rank of G.
The remaining coordinates are one u0 per site and W. Each
u≠u0 becomes −y[u] e_i − [R[u,:]], giving exactly the
stated vectors up to separate nonzero scales.

A basis must cover the duties once and cannot use any port
twice. In each pool the selected port names extend the
relations to a basis, so the remaining square matrix on
unselected ports and all hubs is nonsingular. For a duty
j paid at i subtract from shared row j the
combination of the site's rows with coefficients

    (e_(p_j)^t/y[p_j] − e_(q_j)^t/y[q_j]) M^(-1).

This cancels every hub entry and leaves just the q_j
position with nonzero coefficient, since p_j has been used.
All these positions must be present and are distinct. Expand
at them. Nonsingularity supplies a matching on the remaining
support, found by ordinary matching. Add the indicated reds.
This works even for different payers in the same pool.

Conversely put all duties at the intended payer. After the
expansions every other candidate has an invertible singleton
block on its remaining positives. Expanding those columns
leaves the feasible payer minor. All these minors survive
by the individual field embeddings. This proves completeness.
In particular the argument makes no inference from the
support of a specialized matrix to its nonsingularity.

Across all groups the total shared dimension k is at most h.
Every column is now an ordinary unit or a slot unit plus k
entries. One such tail uses only its own observed row, the
plan endpoints and bounded-size linear algebra on G. Use the
same quotient pivots within a pool. To find them it suffices
to work on the common initial slice below.

## 3. Why long parity searches need few observations

Here is a separate oracle lemma. Consider paired columns
e_i+v with a slot unit e_i and an arbitrary k-coordinate
tail v. Suppose one can test polynomial identities in any
bounded number of tails up to any bounded degree, with bounds
depending on k. Then parity basis existence and recovery need
only polynomially many tests, each with number of tails and
degree bounded in k. The field can have positive characteristic.

Reject odd ambient dimension and check full row rank.
Take one representative per slot
and compute the rank of all within-slot differences by growing
a basis in the k tail coordinates. Reject a missing slot or
insufficient rank. In HI §2.2 start with the identity singletons.
After each augmentation discard the removed singletons and
recompute the fundamental matrix C from the new basis. Do not
carry the dummy lines or their arithmetic across searches.

### Sparse rows in a fundamental matrix

Choose one basis column per slot. There are k further basis
columns including any pure tail singletons. Mark as exceptional
the further columns and the representatives of slots containing
further columns. At most 2k rows of C are exceptional. All
other rows are 0/1 indicators for their own slots, so each
column has at most one 1 among them. Each individual exceptional
entry uses only O(k+1) original columns: subtract the appropriate
representatives, solve in the k-dimensional basis of differences
and pure tails, and restore the representative coefficients.
Cramer's rule gives degree bounded in k.

### Directions during one search

Run the direct single-augmentation procedure in HI §4.2,
Algorithms 2–5, without batching. The super singleton in
§4.3 is a proof device. Treat each root as its own block.
Only entries across distinct current
blossoms are needed. Grow looks for fresh lines and its
special test is on that fresh line. The upper-level scan
first checks distinct blossoms. When a pivot is required
its predecessor c is outside the new set H and its successor
g is inside. Blossoms only merge. Internal numerical entries
will never again be needed to test a crossing.

For crossing tests assign each row vertex a direction in the
original row index space and each column vertex a direction
in the original column index space. Initially they are units.
The current crossing entries are the bilinear evaluations
against C, up to nonzero row and column scales.

Indeed, in HI Blossom Step 2 with c a row, the update on
rows outside H and columns w inside H replaces the direction
of w by

    w − g (c^t C w)/(c^t C g).                                (3)

Here vertex names stand for their current directions. The
other crossing rectangle is unchanged. The new bud has the
old direction of g up to scale, and the tip and retired g
have no exterior neighbors, so set their directions to zero.
This follows directly by pivoting
the one new row and column in Step 2. For c a column take
the transpose. Independent rescalings cancel from the ratio
with the corresponding scaling of g. When Step 2 is skipped
there is no numerical update.

We detail the search-order point needed for (3). For an
ordinary pivot, **every** inside w with nonzero multiplier
is an unlabeled upper child of c immediately before the
pivot, and becomes labeled there. This is the argument in
the proof of HI Claim 4.19, applied before its conclusion
about a change of support. Indeed adjacency to c implies
by SO1 that the predecessor of the upper member of the
line is at most c. The ancestor property of Remark 4.7
and Lemma 4.13 give the reverse inequality. Thus the upper
member is a child of c across a maximal
blossom boundary. By the entry property (Lemma 4.5 and
Remark 4.7) it is the unique unlabeled vertex of that
blossom and hence active. Now SO2 excludes the lower member.
The upper member is labeled by the operation, with g retired. These
inferences use adjacency to c, even if no entry changes
zero status. In the special call inside Grow, the two
endpoints are fresh, so both directions are pure.
The lower member just labeled by Grow gets its one update
in that call.

Consequently each unlabeled endpoint is a unit direction
up to scale, possibly inherited through buds. Labeled active
directions never undergo a further nontrivial update as inside
vertices. A newly mixed direction uses just two pure names,
those of w and g, and the ratio in (3) depends on a **single**
earlier direction c. In particular each direction has a
chain of predecessors, not a branching expression.

### Counting the exceptional steps

In forward order along a chain, every mixing step strictly
increases the level from its producing predecessor c to its
surviving endpoint w. Indeed at search level j the predecessor
has level at most j, while the newly labeled non-tip has level
at least j+1 (HI Corollary 4.17). In the special Grow call
the surviving lower member just got level j+1. Levels are
unchanged by tip insertions (Corollary 4.9).

A pure name used as an input cannot be used as a pure input
again later in the same chain. The surviving w is now
labeled. The retired g can continue only through the new
unlabeled bud with predecessor c. Replacing a predecessor
by a tip in Step 3 preserves its level. If this bud is
retired in turn, its successor bud again inherits that
predecessor level. If it is labeled and survives it ceases
to be available as a pure input. Every later step in the
chain needs a predecessor of level at least that of w,
so cannot use the lineage of g. An initial pure labeled
predecessor also cannot be reused as an unlabeled input.

This argument is within a chain. Many unrelated branches
may use the same row. There are at most
2k row directions involving exceptional names along the
chain, counting also a possible initial pure row. Each
ratio update uses a two by two submatrix of C, or a single
row or column at the start. Only the steps incident with
one of those exceptional row directions use nonconstant
entries. Each row direction is incident with at most two
steps. All other updates are projective linear maps with
constant entries and can be composed as two by two matrices
over the ground field. In homogeneous coordinates the update
takes the two evaluations against g and w, with one sign
change. It does not require repeated clearing of rational
denominators.

It follows that a crossing test, using two chains and a
last bilinear evaluation, is a rational zero test involving
only O(k+1) entries of C that need computation. Its degree
after substitution and clearing denominators is bounded by
a function of k. Directions can be maintained or recomputed
with polynomial overhead. HI supplies the combinatorial
search and augmentation guarantees. Starting anew after
each augmentation takes polynomially many such searches.
This proves the oracle lemma.

## 4. A common field for all searches

In what follows, "bounded" means bounded by a computable
function of h, independently of N. Work over a prime field F
of sufficiently large bounded characteristic p. Use separate
indeterminates for different groups, even if their types agree.

### Two applications of coordinate slicing

Use the slice construction of [fibers, Sections 4–5](fibers.md#4-certificates-for-the-dimension-of-an-image)
with the same normalized parameters. We recall the guarantees
needed here. For a bounded tuple of measured entries of y,R,
or the bounded tuple G formed from endpoint entries, we can
freeze all but d raw input parameters to constants of F so
that the image closure is unchanged. Here d is the original
image dimension. We can also identify d algebraically
independent output coordinates. This takes f(h) poly(N) time
and retains the needed denominators generically. A slice
specifies the full raw vector as a function of d named
variables. It need not preserve unrelated minors.

To see the uniformity in this application:

* Each list has common denominator and numerators of bounded
  individual input degree B by replacement determinants.
  Include det M among the nonvanishing requirements. For raw
  measurements the only needed denominator is det M.
* For s independent coordinates and one dependent coordinate
  a relation of bounded degree L exists. Complete the s to
  a transcendence basis with raw inputs. Over these extra
  constants there are s inputs left. Use
  binom(L+s+1,s+1) > binom(BsL+s,s) after clearing denominators.
  The extra constants remain independent over all s+1 outputs,
  so comparison of coefficients descends a relation to F.
  The same argument works with an input appended as an output,
  increasing B if needed.
* Consequently bounded monomial independence tests and
  nonvanishing of denominators suffice. The bounded-terminal
  deletion and tree decomposition calculation in fibers uses
  [wallgate](wallgate.md) and [cuttensor](cuttensor.md).
  For the raw observations just mark all requested transfer
  rows, including plan rows. Their number is bounded. The
  required identities in measured entries have bounded
  degree in either application. Take p above the grid and
  differentiation bounds there. Testing the free positions
  by the decomposition calculation avoids N to the power d.

First apply this to G. Call the raw vector on this slice
A_i(X) at site i (the subscripted slice here denotes all
inputs, including hub inputs). Use as type the resulting
rational map g(X) to G and the chosen independent subtuple
Y with map Y0(X). Use a fixed ordering of live variables.
There are only boundedly many such descriptions, since all
free-variable degrees and p are bounded. They can be read
by interpolation of cleared polynomials on a bounded grid.
Equality of descriptions suffices. No canonical classification
of images is needed.

Take p also above the bounded relation degrees just discussed,
including those for Y0 with one live input on its slice.
The square Jacobian of Y0 is generically invertible. Indeed
each X_j satisfies a relation with Y0 of degree less than p.
Choose one of least positive degree in X_j among these
bounded relations. Its partial derivative in X_j is nonzero
at the generic point by minimality and independence of Y0.
Differentiating expresses dX_j in the span of dY0. Similarly
every other G coordinate satisfies a relation over Y with
nonvanishing derivative in that coordinate on the slice.
These latter identities hold on the whole site by dominance.
Empty tuples use the same conventions with determinant one.

### The simultaneous branch

For each group use d indeterminates b. Let K be F with
all these indeterminates adjoined as a rational function field.
At each site perturb all frozen inputs of A_i(b) by separate
formal variables Z_i and solve for the d live inputs so that

    Y_i = Y0(b),      live inputs at Z_i=0 equal b.

Here and below Y_i denotes the chosen entries of G evaluated
on the indicated site inputs. The solution exists uniquely
in K[[Z_i]] by the invertible Jacobian, solving one homogeneous
degree at a time. All plan denominators are units. The other
entries of G must equal g(b) in their corresponding positions
by the simple-root property above and the common constant
terms. Use the fraction field of the joint power series ring.

Individually the site inputs are algebraically independent
over F. They recover all the Z_i and the d independent entries
Y0(b), as many independent elements as there are inputs.
Thus even a required minor vanishing at the initial slice
is nonzero on this branch if generically nonzero. This is
the common representation promised in Section 2.

## 5. Restricting a query to one formal variable

Section 3 asks about boundedly many tails at once. For each
involved site i take H_i to be all the **raw measurements**
of y,R needed for these tails, including its plan rows.
Use also a site of each queried group if needed to supply G.
Clear the tail and quotient denominators before testing.
They are nonzero in the joint field, but some port denominators
may vanish at the center of the branch. We need a polynomial
identity in these H_i of bounded degree over K. The coefficients
arising here have bounded rational degree in b.

Apply the second slice calculation to H_i, of image dimension
d_i, obtaining a raw vector L_i(W_i) with d_i free inputs.
For each involved site use independent W_i. Use one common
scalar s and the raw vector

    (1−s) A_i(X_i) + s L_i(W_i).                              (4)

Solve Y_i=Y0(b) for X_i(s) with X_i(0)=b in K(W)[[s]],
where W collects the W_i. The Jacobian at zero is unchanged.
We claim **exactly the same polynomial identities** over K
hold among the H_i after this substitution.

First, the new branch specializes the simultaneous one.
On the originally frozen positions substitute the perturbations
from (4), all multiples of s. On the live positions uniqueness
forces the same actual inputs as in (4). Raw measurements
are regular at the center, so identities persist.

For the converse consider one site and its own group of
dimension d. Before solving, over F(s) its H_i still has
transcendence degree d_i. Specializing s to one gives the
dominant second slice. Any relation contradicting independence
there could first be cleared and divided by all common
factors s−1 in its coefficients. Similarly Y_i is independent
over F(s,W_i) by specializing to zero with free X_i.

After solving, the d entries X_i(s) are still independent
over F(s,W_i), since they recover Y0(b) over that field.
Thus H_i retains dimension d_i over F(s). Moreover X_i(s)
is algebraic over K(s,W_i) by the same dimension count.
As b of this group is algebraic over Y0(b), which is rational
in H_i, we obtain

    trdeg over K(s) of H_i = d_i − d.

Other groups' b variables are independent of this calculation.
The dimensions add over sites. Indeed all H_i are algebraic
over K(s,W), and after adjoining all H_i, adjoining W costs
at most the sum of |W_i|−(d_i−d) in transcendence degree,
by applying the one-site calculation separately. This gives
the required lower bound and subadditivity gives the upper.

Over K the original joint dimension is at most this same
sum, since each H_i already determines the d common outputs
of its group. The specialized dimension over K is at least
the dimension over K(s). The two prime ideals of relations
over K are therefore nested with equal dimension and coincide.
This avoids assuming that a fiber product is irreducible,
or that independently chosen roots in different queries
would be consistent.

## 6. A deterministic finite test

After (4), clear the raw measurement denominators in the
query numerator and also clear any scalar coefficient
denominators. Write the resulting polynomial **before**
solving as P(X,s,W,b). It has bounded degree in X,W,b
and degree at most C(h) N in s. Indeed each free slice
variable occurs in one raw position per site where used,
and a determinant has degree at most its order in s.
The same bounds hold for cleared coordinates of Y_i.
Here is why both the truncation order and the grid can
be chosen uniformly.

For each site separately and each X coordinate there,
take a polynomial relation of that coordinate with its
d outputs Y_i over F(s,W_i), using the monomial count
in Section 4 in the d live variables. Its degree is bounded.
The relation has positive degree in the chosen coordinate
by independence of Y_i. Its coefficients can be taken
polynomial of bounded W_i degree and O(f(h) N) degree in s:
use a nonzero dependence by minors in the bounded coefficient
matrix of cleared monomials in X_i. Substitute Y0(b) and
clear its denominators. The leading coefficient survives
by independence over F(s,W_i). This step uses no joint
elimination followed by a possibly singular diagonal
specialization.

Over K(s,W), make all these univariate equations monic.
Take the tensor product of their univariate quotient
algebras. It has bounded dimension. Evaluation at the actual
solved tuple gives a homomorphism into the Laurent series
field. Hence the characteristic polynomial of multiplication
by P annihilates its solved value. After clearing denominators
the coefficients have bounded degree in b,W and degree at
most C'(h) N in s. To check this, reduce the bounded powers
of each X coordinate using its own monic equation, then
take a determinant of bounded order. Only boundedly many
rational operations on coefficients are needed, treating
s symbolically. Repeated roots and extraneous combinations
of roots cause no problem.

Suppose the solved value is nonzero. Remove the largest
power of the output indeterminate dividing this annihilator.
The remaining equation still holds and has a nonzero
constant coefficient Q(s,b,W). Since all other terms are
multiples of the solved value, its order in s is at most
the degree bound on Q. Choose any nonzero s-coefficient
of Q and multiply it by the regularity factors at the
center (cleared Jacobians, anchor denominators and scalar
coefficient denominators in b). This
is a nonzero polynomial of bounded degree in b,W. For p
above this degree some prime-field assignment keeps it
nonzero. The cleared equation remains true there: coefficients
of the implicit series are obtained by division only by
center units and the fixed Jacobian determinant. Thus at
that assignment the value is still nonzero through order
C'(h) N. Conversely an identity remains zero at every
regular assignment.

All size bounds here are effective without knowing any
of the relations. Use the numbers of rows, coordinates,
monomials and matrix orders in the constructions as bounds.
For example use the number of monomials as the minor order
bound, the product of univariate degree bounds as the algebra
dimension bound, and add numerator and denominator degree
bounds at each rational operation using common denominators.
For s track the coefficient of N in its degree bound, for
the other variables track absolute degree bounds. These
counts use the tail bounds of Section 3 and do not depend
on p or the number of candidate sites. Choose p after these
bounds, also meeting Section 4.

Enumerate the bounded grid in b,W, skip irregular centers,
and solve the series through that order by linear recursion.
At each order use the residual with unknown new coefficient
set to zero and solve with the same Jacobian. Evaluate the
cleared polynomial, never dividing by an unobserved port
value at the center. Matrix inverses at invertible centers
and determinants over truncated series cost polynomial time
(use division-free determinants if necessary). The number
of calls is polynomial per branch and the degree of that
polynomial is absolute. This completes the theorem.

## Verification scope

[germparity.py](germparity.py) checks the quotient against
complementary determinants, the projective update against
explicit pivots, and a nonlinear formal branch with delayed
nonvanishing. The tests are finite. They do not implement
the full search or the tree decomposition algorithm. The
proof is on paper and has not been formalized.
