# Reducing the observed inverse to one brick and pruning its stars

Let G have a perfect matching, C its alternating Tutte matrix with
independent variables and T a set of t observed vertices (pins). Put

    R = C⁻¹,    X = R[:,T],    x_v = X[v,:],    H = R[T,T].

We want a raw slice as in [zerowire](zerowire.md): fix all but a
bounded number of edge variables while preserving generic
invertibility and the image closure of H. Use a sufficiently large
odd prime depending on t, prime-field constants and closures over
the algebraic closure. The geometric reductions work in
characteristic zero as well.

**Reduction.** There is a deterministic polynomial-time reduction
of the image problem to one ordinary graph B with a perfect
matching and s ≤ t distinct pins. The output can also be the
constant zero. In the nonzero case:

* Adding the algorithm's even clique (at least s+4 new
  vertices) adjacent outside the clique precisely to the
  pins gives a brick. The ordinary body alone need not
  be a brick.
* All rows of the ordinary inverse restricted to the s columns
  are nonzero and pairwise independent, including rows off the pins.
* Each nonpin has degree between 3 and s. Its neighbors' rows
  form a circuit, with the vertex's own row outside their span.
  At each pin the closed neighborhood has independent rows and
  the degree is at most s−1.

The original image is recovered by zero rows and columns, copying
pins and independent diagonal scalings, taking closure. A raw
slice on B lifts in deterministic f(t) poly(N) time to a raw
slice on G. No depth, degree or width hypothesis on G is needed.

We also give a rule for **adding** edges with deterministic lifting
and a polynomial-time sufficient test for the full alternating
image. For example the test always succeeds on a t-connected
t-factor-critical graph for even t. The [companion obstruction](brickdegree.md)
shows why high extendability alone needs care.

Combined with [zerowire](zerowire.md), solving the remaining
reduced inputs in parameterized time would suffice for a
deterministic parameterized algorithm for Exact Matching by the
maximum attainable red count. We do not bound the order of B
by s, or obtain that algorithm here.

## 1. Making all relevant edges allowed

A matching may leave any subset of pins uncovered and must
cover the other vertices. Add a clique U of even size at least
t+4, complete to the pins only. These partial matchings are
exactly the ordinary parts of perfect matchings of the enlarged
graph. Every uncovered pin takes a distinct helper and the
remaining helpers pair among themselves.

Delete edges in no perfect matching of the enlarged graph.
This preserves the full Pfaffian and each two-pin deletion
Pfaffian on the ordinary graph. Keep the connected component
of the helpers. Each other component has its own ordinary
perfect matching, contributes a common factor and can be set
to a unit matching. A pin with no remaining helper edge has
zero row in H. A pin that can be uncovered has every helper
edge by symmetry. It has nonzero row: in the union of a
covering matching and one exposing it, switch just its path
to expose it and one other pin. If there are no such pins,
the zero response is immediate.

## 2. One central piece

In a connected matching-covered graph a tight cut meets every
perfect matching once. Use tight-cut contraction, keeping
parallel edge names. We use the classical brick characterization
and tight-cut facts recalled by
[Zhang and Li, Section 2.1](https://arxiv.org/html/2612.07227v1#S2.SS1).
See [foldspan, Section 6](foldspan.md#6-solid-supports) for
finding a split by matching and connectivity tests.

No nontrivial tight cut separates helpers. If both shores
contain at least two helpers, in a perfect matching each side
has an internally matched helper. Exchange the partners of
two such helpers on opposite sides. The new edges exist
and would give three crossings. With just one helper on
one side it must itself take the crossing in every perfect
matching by the same argument. The other vertices on that
side could then have no allowed edges to the helper or to
the opposite side, contrary to connectedness.

Contract the shore away from U and continue only on the
helper side. Each new cut lifts to a tight cut by projection
of perfect matchings. The helper symmetry persists at the
level of simple adjacencies. This process ends at a brick:
the graph contains a triangle on helpers and has no
nontrivial tight cut. Its ordinary part is B before any
further pruning. There is a perfect matching of B by
projecting an original perfect matching together with
an internal helper pairing.

The vertices b of B represent disjoint odd blocks D_b,
including singletons. Each is crossed exactly once in every
extended matching. A surviving pin i in D_b maps to b, and
the distinct images are exactly the ordinary vertices still
adjacent to helpers. The brick here and below can be
simplified by dropping parallel copies.

## 3. The signed formula

Order the ordinary vertices by consecutive blocks. For v in D_b set

    g_b(v) = (−1)^(position in block − 1) Pf C[D_b minus v].

Write K for the ordinary skew matrix on the blocks whose
entry bc is the sum over interblock edges vw of

    g_b(v) C[v,w] g_c(w).

Every factor used by a surviving external edge or a surviving
pin is nonzero as a polynomial: a perfect matching using that
edge or helper attachment witnesses the internal matching.
For surviving pins i in b and j in c we have

    Pf C = Pf K,       H_ij = g_b(i) g_c(j) (K⁻¹)_bc.        (1)

Indeed add an independent formal skew matrix on the surviving
pins. Every perfect matching term using formal edges lifts,
after replacing them by helper attachments at their endpoints.
Thus each block has one exposed vertex even with the formal
edges. Move that vertex first in its block and pass all the
even remainders behind the exposed list. This gives exactly
the signs in g. Conversely any term in the contracted expansion
lifts by internal near matchings. Formal edges within one block
cannot occur. Comparing the constant and linear coefficients,
or differentiating the Pfaffian, proves (1).

For fixed generic internal data the entries of K on its
support are independent since their summands have disjoint
external variables. The pin multipliers in (1) can be made
independent too, modulo a common scale per block which
cancels. To see this, prescribe nonzero multipliers q_i and
a desired matrix K₀. Inside each block scale vertices i by
c_i=g_b(i)/q_i at surviving pins and by one elsewhere.
With d_b the product of these c's in the block, its new
g_b(v) is d_b g_b(v)/c_v. On one representative edge vw
per pair bc use weight

    (K₀)_bc c_v c_w / (g_b(v) g_c(w)),

and zero on the other copies. The effective K is now K₀
scaled on its two sides by the d's, giving exactly the
q-scaled copied response. This also works for singleton
blocks. It provides a rational lift without extracting roots.

## 4. Pairwise independence throughout the body

Use the generic matrix A on the simple central brick, with
ordinary block C now denoting the generic matrix of B and
T now its s distinct pins. The polynomial Pf A is irreducible.
It has degree one in the incidence grading at each vertex.
In a factorization each factor must be homogeneous in
each such grading by comparing extreme degrees. This
partitions the vertices between factors. Every edge occurs
since the graph is matching covered, so its endpoints
belong to the same factor. Connectedness proves the claim.

Suppose two different ordinary vertices i,j have dependent
rows x_i,x_j. Perturb C by adding a scalar times the elementary
skew pair ij, even if that edge was missing. Then H does
not change: the rank-two inverse update changes H by a
scalar multiple of x_i wedge x_j. This follows directly
by inverting the two-by-two update, since the old principal
inverse on i,j is alternating. Eliminating C from A shows
that Pf A / Pf C is unchanged as well, since the helper
couplings see only H. Comparing linear coefficients gives,
up to signs,

    Pf(A minus i,j) Pf C = Pf A Pf(C minus i,j).

The brick is bicritical, so the left side is nonzero.
Neither factor there has enough degree for divisibility
by Pf A. This contradiction proves pairwise independence.
There are at least two ordinary vertices in the nonzero case.

More generally, before the contractions in Section 2,
on the connected allowed component, independence of two
ordinary rows is equivalent to matchability after deleting
that pair in the helper graph. The argument above proves
one direction. If the pair deletion is impossible, the
edge perturbation leaves both Pfaffians unchanged:
any ordinary matching after the deletion could also
be completed inside U. Comparing coefficients with
exactly two pin-to-helper attachments in the Pfaffian
ratio now shows that every entry of H is unchanged.
Its derivative is the wedge, so the rows are dependent.

## 5. Changing a whole star

Fix v with x_v nonzero. Use R on rows consisting of v and
its neighbors, on columns T together with v, listed once.
Keep row v first and complete it to a row basis with neighbors.
**Keep just those neighbors on the star of v.** This preserves
the image and generic invertibility. Conversely a new edge vu
can be added if the corresponding augmented row of u is in
the current span.

Here is a proof over the field of variables off the star.
Use the polynomial vector

    P = (Pf C, (Pf C) H).

All coordinates are affine linear in the star by the
Pfaffian cofactor formula. The column for change in the
oriented entry C[v,u], after an invertible common output
transformation at the generic point, is

    (R_uv, x_v wedge x_u).

Indeed divide by Pf C and subtract H times the first
component from the remaining ones. Use the Pfaffian
derivative and dR=−R(dC)R. The linear map on augmented
rows has kernel exactly the line of row v. Thus the basis
test is exact for the coefficient span. This rank calculation
was made over the full field, but the coefficient columns
themselves use only off-star variables. Consequently every
discarded contribution is absorbed by linear substitution
on the kept weights over the off-star field. The same
calculation applies to an absent edge by evaluating its
coefficient at weight zero. No cancellation is inferred
from unsigned support.

All row tests are polynomial by Jacobi and
[Cunningham, Theorem 20](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22),
as in [slotpivot](slotpivot.md). Mixed minors use perfect
path-matchings. The criterion works in odd characteristic:
a path system with a matching of the rest has a unique
determinant term on that forest, and in the other direction
odd internal cycles cancel.

After any deletion return to Section 1. Repeat until
neither the ordinary graph nor its pins change and all
star tests are minimal. Each effective step removes a
vertex, edge or pin, so there are polynomially many.
At a nonpin the relation

    sum_u C[v,u] (x_u,R_uv) = (0,1)

shows that projection to T drops exactly one dimension.
Since the augmented closed neighborhood was independent,
its projected rows have just the displayed dependence
on the neighbors, with all coefficients nonzero there.
This proves the circuit and degree assertions, using
pairwise independence to exclude degree one or two.
At a pin the extra column is redundant and the degree
bound follows immediately. No polynomial identities
were lost along this sequence.

## 6. Lifting the reductions

We use the raw Jacobian argument of
[pinforest, Section 2](pinforest.md#2-returning-to-raw-edge-coordinates).
For the bounded tuple, in sufficiently large characteristic
the generic differential rank is the image dimension.
A dominant bounded raw slice admits a point of that rank
by bounded grid search. At a full-rank point in the
original variables retain just a basis of derivative
columns, freezing everything else. Cleared minors and
required determinants have bounded individual degrees
in each raw variable independent of graph order.

Reverse a deletion by setting deleted edges to zero.
For a block contraction take the slice on the distinct
pins and independent q variables in (1). The product
parametrization is dominant. Find a point attaining
the dimension of this copied response with all q nonzero
and K₀ invertible by the bounded grid. Lift by Section 3.
The chain rule shows full rank in the expanded graph.

For clarity, obtaining all the required nonzero g values
does not require a prime growing with graph size. Temporarily
use an extension of size greater than the number of required
factors and of degree O(log(N+2)) over the prime field.
It can be found by enumerating monic polynomials and testing
irreducibility, in parameterized polynomial time. Each g
has a unit matching witness. Merge the witnesses one
coordinate at a time: for each current point its own g is
nonzero, so at most one value of the current coordinate
is forbidden per point. After the lift take a nonzero raw
minor and descend the raw weights one at a time to the
prime field, keeping that minor and invertibility. At
most boundedly many prime values are excluded at each step
by the individual degree bound. Compress back to a raw
slice after each reversal. No extension tower is needed.

The optional addition rule can likewise be reversed.
Choose an independent list of old coefficient columns
spanning the enlarged star. At the enlarged slice point
we also want these columns independent. Find a witness
for this latter test using the augmented inverse minor
with row v and the chosen neighbors in the old graph.
A perfect path-matching gives a unit forest witness for
the complementary minor of C. Merge with a perfect
matching witness for invertibility, and also a witness
for a nonzero entry of x_v if needed. In general merging
a bounded number of bounded-individual-degree tests works
as above, excluding the union of their roots. Merge this
point with the enlarged full-rank point on off-star
variables only, retaining the coefficient rank at the
first and the rank and invertibility at the second.
The old coefficient matrix now spans the enlarged one
at the common off-star values since all larger minors
vanish identically. Absorb new weights by solving in
the old columns. The substitution is rational and regular
here by the chosen pivot minor, so the chain rule retains
the required rank. This proves lifting also for a
polynomial sequence of additions.

## 7. A constructive full-image test

Grow a list L of independent rows of X, initially empty.
Admit v when x_v increases its rank and

    rank X[L union N[v],:] = s,

where N[v] is the closed neighborhood. Stop successfully
at s−1 rows. Every alternating form annihilating all edge
wedges has x_v in its radical for each admitted v:
inductively v pairs to zero with all rows of the spanning
test. An alternating form with radical of codimension
at most one is zero. Thus the edge derivatives span the
full alternating space. Construct a point by merging
the bounded list of mixed-minor witnesses, including
independence of L and invertibility, and take a raw
Jacobian basis. This uses polynomially many operations
even as s grows, for prime size above the polynomial sum
of the individual test degrees. Failure is inconclusive.

For example suppose s is even, G is s-connected, and
deleting any s vertices leaves a perfect matching.
Then every s rows of X are independent. Given row set I
of size s, delete I intersect T and put k=|I minus T|.
On the remaining graph seek a perfect path-matching
between the two differences. For k=0 the claim follows
by hypothesis. For k positive the graph is k-connected
and k-factor-critical. By
[Cunningham, Theorem 17](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=20),
for each stable pair D₁,D₂ we need at most |Z|−k odd
components on their intersection, where Z is the complement
of their union. The intersection consists of whole
components off Z, and Z separates the two terminal sets.
Edges within either terminal set may be restored for
these assertions since no such edge enters the intersection
or joins opposite sides. Hence |Z|≥k by connectivity.
Delete k vertices of Z and use a perfect matching:
every odd component off Z needs a different remaining
vertex of Z. This proves the required inequality, and
Theorem 20 gives the minor. Minimum degree now ensures
the full-image test succeeds.

The connectivity assumption follows automatically if
the graph has at least s+2 vertices and is s-factor-critical.
If deleting fewer than s vertices disconnects it, choose
two vertices in different components. Extend the deletion
set to s−1 vertices avoiding both. Deleting either chosen
vertex last must leave even order in each original component,
impossible by parity. For odd s one can use the even case on
s+1 pins and project away the extra pin when the corresponding
stronger hypotheses hold.

[hinge.py](hinge.py) implements the graph reduction
`reduce_body(G,T)` and the tests `star` and `full_test`
for simple integer-labelled graphs. The reduction returns
the graph and the pin map, with None for zero rows. It
does not implement the numerical lift. Run with Python
3.10 or newer, NetworkX, assertions and the local modules.
The finite checks use explicit Pfaffian coefficients,
signed contractions and the [four-pin classification](fourpin.md)
before and after reduction. There is no proof-assistant
formalization.
