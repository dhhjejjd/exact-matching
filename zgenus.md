# Quadratic permutation signs and orientable Z2-genus

Let h(n) be the least number of products of binary linear forms in
the n by n permutation-matrix entries needed to express permutation
parity, allowing a free affine term. Equality is required only on
permutation matrices. This is the parameter of the [quadratic sign
test](signhit.md), optimized over **all** quadratic representatives.

**Theorem.** For n >= 3,

    h(n) = g_0(K_{n,n}) = n^2/4 + O(n),

where g_0 is the minimum orientable genus allowing a drawing in which
each pair of independent edges crosses evenly. This is not an assertion
that g_0 equals ordinary genus. The key step is an algebraic description
of the quadratics that vanish on permutations. We also transfer the
lower bound to an actual midpoint slice on subcubic bipartite graphs.

## 1. Quadratic identities on permutation matrices

Use Boolean polynomials over F2, so squares reduce to linear terms.
The polar form of a quadratic Q is

    R(u,v) = Q(u+v) + Q(u) + Q(v) + Q(0).

It is alternating. Its matrix off the diagonal lists the mixed
coefficients. A product of two linear forms has polar rank at most
two. Conversely an alternating matrix of rank 2h is a sum of h
symmetrized outer products by symplectic elimination. Thus the minimum
number of products is half the minimum polar rank.

Write H for the affine space with every row and column sum one over
F2, and Z for its direction space. A conflict is a product of entries
in distinct cells of the same row or the same column.

**Lemma.** On H, every quadratic vanishing on permutation matrices is
a sum of conflicts.

Number rows and columns from zero. For nonzero i,j let C_ij be the
rectangle on rows 0,i and columns 0,j. These rectangles form a basis
of Z, dual to reading the nonzero-by-nonzero submatrix. Permutations
affinely span H since each C_ij is a difference of two permutations.

Let Q vanish on all permutations and use this basis to write its
restricted polar form in blocks

    R_ik(j,l) = R(C_ij,C_kl).

For i distinct from k and j distinct from l we have

    R_ik(j,l) + R_ik(l,j) = 0.

Indeed, freeze a bijection outside rows 0,i,k and columns 0,j,l.
Sum the six vanishing values on the remaining permutations. In the
four free cells the six points are the four unit vectors and the two
opposite-corner pairs. All other free cells are fixed. Only the two
displayed mixed coefficients survive. Thus every off-diagonal block
is symmetric, and R_ik = R_ki.

For distinct nonzero i,r,k and distinct nonzero j,l,t we also have

    R(C_ij + C_rj, C_kl + C_kt) = 0.

The first swap uses rows i,r and columns 0,j. The other uses rows
0,k and columns l,t. They can be made independently in a permutation.
Summing the four Q values gives the identity. It says that in the
block R_ik + R_rk each row is constant off the diagonal. Symmetry
makes that constant global. Since unordered row pairs are connected
by changes of one index, every off-diagonal block agrees off its
diagonal with a common symmetric matrix B up to a blockwise constant.
For n=3 there is just one unordered row pair, so the conclusion
already holds.

Now subtract conflicts in the following order, tracking just the
restricted polar form:

1. Products x_(0,j) x_(0,l), j<l nonzero, realize the common
   off-diagonal pattern B in every block. On H the linear part of
   x_(0,j) is the sum down free column j.
2. Products x_(i,0) x_(k,0) realize an all-ones block at i,k and
   its transpose, independently for each unordered row pair.
3. Products x_(i,j) x_(k,j) clear the remaining diagonal entries
   of off-diagonal blocks individually.
4. Products x_(i,j) x_(i,l) clear each alternating diagonal block.

The remainder on H is affine and vanishes on a spanning set, hence
is zero. This proves the lemma.

## 2. Passing to drawings

We use [Fulek and Kyncl, arXiv:1903.08637, Corollary 10](https://arxiv.org/pdf/1903.08637#page=8).
In their formulation 2g_0 is the least rank of an alternating edge
matrix agreeing on independent pairs with the crossing parities of
some plane drawing. Adjacent entries need not agree.

In a convex chord drawing with the shores consecutive, the crossing
quadratic counts permutation parity up to a constant (reverse one
shore to count inversions). Moving to any plane drawing changes
this quadratic on perfect matchings only by an affine term. Here
are details of the drawing changes used in both directions.

Place corresponding vertices at the same points by a homeomorphism.
Replacing an edge e by another arc changes its crossing parity with
an independent edge uv by the sum of the mod-two winding numbers at
u and v of the closed walk formed by the two arcs. This follows by
following uv through the regions of the walk. Thus the change on
independent pairs is a sum of edge versus vertex-star toggles.
On a perfect matching the product of an edge indicator and a star
sum is just the edge indicator. Terms involving adjacent edges do
not matter. Conversely one can realize a toggle for e and a vertex
not incident to e by running a thin finger from e around that vertex
and back: other crossings along the route occur twice. The route
can approach the vertex in the complement of the single arc e.
Toggles at endpoints have no independent entries.

Accordingly any representing alternating matrix in Corollary 10
gives a parity formula of half its rank after an affine correction.
This proves h(n) <= g_0.

Conversely take any parity formula with polar matrix P. Subtract the
chord quadratic and adjust the constant. The lemma implies that after
subtracting conflict polars, the difference of the matrices vanishes
on Z times Z. An alternating form vanishing there is a sum of

    s u^T + u s^T,

where s is a vertex-star vector and u an edge unit vector. Indeed,
extend a basis of the annihilator of Z to a dual basis. Each nonzero
wedge has at least one factor in the annihilator, which is spanned
by the row and column sums. Expand the other factor in coordinates.
Conflict polars only affect adjacent entries. The toggle construction
therefore gives a drawing represented by P **itself**, without adding
rank. Corollary 10 gives g_0 <= rank(P)/2.

Finally [Fulek and Kyncl, Theorem 1 and the preceding genus formula](https://arxiv.org/pdf/1903.08637#page=2)
give the lower bound (n-2)^2/4 - (n-3)/2 and the ordinary genus
upper bound ceil((n-2)^2/4), proving the asymptotic formula.

## 3. A midpoint slice with linear product complexity

Let q=n+1. Use n left and n right alternating cycles of length 2q,
numbered locally from zero. Forward edges starting at even positions
are blue, the others red. Pair position zero of left cycle i with
position zero of right cycle i. For each i,j from 0 to n-1 set
a = 1 + ((i+j) mod n). Link position 2a+1 on the left cycle i
to position 2(q-a)+1 on the right cycle j. All links are blue.

This connected bipartite graph has N=4n(n+1) vertices and maximum
degree three. Reverse local bipartitions on the right. Its red edges
form a perfect matching, and each blue cycle edge has exactly one
link end, so the blue graph consists of four-vertex paths. The
unique extreme matchings have counts 0 and N/2.

Take all zero-position links and the odd links of any permutation.
Removing ports 0 and 2a+1 forces a unique completion with a reds.
Each matched pair contributes q reds, for total N/4. Every link
occurs in such a lift. Other midpoint solutions do not affect the
argument.

Each lifted edge indicator is affine in the permutation cells:
an internal edge is selected according to a subset of choices at
one row or column. The Pfaffian sign exponent pulls back to
permutation parity plus an affine form. To see it, remove the fixed
pairs first, at constant sign cost. In each remaining block of 2q-1
vertices move the external endpoint to the front. Its move and all
local pairing signs depend on one incidence choice. Moving these
endpoints past the other blocks' 2q-2 internal vertices has even
parity. The endpoint pairing now contributes the permutation sign
up to a constant. Fixed edge signings add only linear terms.

It follows that any quadratic certificate valid even just on the
midpoint matchings needs at least h(n) products, hence at least
N/16 - O(sqrt(N)). This allows arbitrary quadratic changes known
to vanish on the target. The bound is on certificate size. It does
not rule out algorithms exploiting the realized patterns, tolerating
cancellations or bypassing quadratic signs entirely.

## Checks

[zgenus.py](zgenus.py) independently compares the conflict span with
the kernel dimension of the full degree-two evaluation map on
permutations for n=2 through 8. It checks the graph construction,
all lifted permutations, and the affine sign correction by binary
rank for n=2 through 6. These finite checks do not verify the cited
topological results and are not a proof-assistant formalization.
