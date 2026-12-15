# Signed Pfaffian support at bounded subspace branch-width

Let A_i be rational alternating matrices of order n, with independent
commuting variables x_i and colors c_i in {0,1}. Set

    A = sum_i x_i A_i,    W_i = im A_i,    W_S = sum_{i in S} W_i.
    B_S = W_S intersect W_complement(S).

Given a binary tree on the variables let b be the largest dimension
of B_S over subtrees. No rank bound on an individual A_i is required.

**Theorem.** In deterministic 2^{O(b)} poly(input) bit time we can
find all pairs (d,r) such that some principal Pfaffian of order 2d
contains a nonzero monomial of red degree r, together with one
exponent vector per pair. Red degree means sum of exponents on
variables of color one. Cancellations are collected for each
monomial before testing it.

The cut value is dim W_S + dim W_complement(S) - dim W_all.
This is symmetric, integer, submodular by the dimension formula,
and zero on the empty set. Its oracle uses rational elimination.
Thus [Korhonen and Oum, arXiv:2601.04756v2](https://arxiv.org/abs/2601.04756v2)
give a decomposition search in 2^{O(b^2)} poly(input) time,
where b is now the optimum. Subdivide an edge to root the tree.
Instances with at most one variable are immediate. The implementation
takes a supplied tree or a balanced tree in input order and does
not implement that external search algorithm.

## Applications

* For a rectangular linear pencil sum x_i M_i use alternating blocks
  [0,M_i;-M_i^T,0]. The largest d returned is the generic rank of
  the pencil, since the alternating lift doubles rank and a skew
  matrix of rank 2d has a nonsingular principal submatrix of order
  2d by skew elimination. The cut value adds the intersection
  dimensions for column spaces and for row spaces separately.
  This includes matrices with variables repeated in arbitrary cells.
* For each graph edge uv use its own variable and the elementary
  alternating matrix on u,v. A top-degree monomial records a
  perfect matching uniquely. Its sign cannot cancel against another
  matching. The output for 2d=n gives every attainable red count
  and an edge set for each. Here the cut value simply counts vertices
  incident to both edge sets, the familiar graph branch-width cut.
  This specialization alone gives no width reduction for general
  Exact Matching. Grouping multiple edges under one variable may
  change the answer, as the test below illustrates.

## Coefficients and interior coordinates

Write w_i for the bivector with upper triangular coordinates A_i.
It lies in the exterior square of W_i by skew elimination. Form

    F_S = product_{i in S} exp(x_i w_i)

in the exterior algebra. The exponential is finite and even elements
commute. Expanding the exterior power divided by d! gives the
principal Pfaffians in degree 2d: each partition into pairs contributes
the permutation sign of its reordered basis vectors, with the d!
orders of pairs equal. Thus we need exactly the nonzero coefficient
vectors of F_all up to their degrees and one witness.

Choose W_S = E_S direct sum B_S. For each monomial coefficient
expand in the exterior basis on the interior E_S, leaving a vector
on the boundary for each interior subset. Call this vector a slice.
Keep a basis of the span of the slices for each triple

    (total variable degree d, red degree r, boundary exterior degree h).

Keep actual slices with their monomial labels, using echelon forms
only for independence tests. Changing the ambient basis preserves
nonvanishing of a coefficient vector. At the root the boundary is
zero and a nonzero scalar slice certifies exactly what is required.

## Joining children

For children L,R of S put H=B_L+B_R. Then

    W_S = E_L direct sum E_R direct sum H,   B_S contained in H.

Indeed W_L intersect W_R lies in both child boundaries. If a left
plus a right vector lies in the outside span, each is in the span
of the other side and the outside, hence in its child boundary.
Choose H = B_S direct sum T and take E_S = E_L plus E_R plus T.

Map child slices to the exterior algebra of H, wedge them, then
take every slice on T. Add the degrees d,r and group by the new
boundary degree. This is exact because a parent monomial determines
both child monomials, and its interior subset determines both child
interior subsets and the T subset. Moving interior coordinates
past boundary coordinates changes at most an overall sign for that
slice. In contrast, terms inside the wedge must retain their relative
signs. Each resulting vector is an actual parent slice up to sign.
Conversely bilinearity and linear slicing show that retained bases
span all such outputs. This proves the invariant and permits tracing
a witness by concatenating child labels. The computation uses only
dim H <= 2b for these exterior products.

## Large leaves

Choose a basis of W_i beginning with a basis of B_i. In these
coordinates the bivector matrix C is nonsingular unless W_i is
zero. Indeed for basis matrix W and left inverse L take C=L A_i L^T,
so W C W^T=A_i. Reduce C to disjoint unit pairs by a basis change
preserving the initial boundary span. Among remaining indices take
the largest p and the largest q with C[p,q] nonzero. Put

    u = C[:,q]/C[p,q],   v = -C[:,p].

Subtract u v^T - v u^T, clearing p and q. The vectors u,v have
last nonzero coordinates p,q respectively. Repeating gives a
triangular basis and w_i is the sum of the resulting disjoint
wedges. This also handles zero space by taking no pairs.

In the exponential each pair contributes one plus x_i times its
wedge. An interior subset specifies exactly which crossing pairs
are used and which entirely internal pairs are used, or gives zero
if an internal pair is split. Only the number of selected internal
pairs matters up to sign. Enumerate that number and subsets of
crossing pairs. For the entirely boundary pairs keep the **sum**
of all products of each given size, obtained by multiplying their
factors. Wedge with the selected crossing endpoints. This enumerates
all possible slices up to sign in 2^{O(b)} poly(n) time even when
the interior is large.

## Bit bounds and checks

Boundary and subtree bases can be computed directly from original
columns by rational elimination. The leaf elimination remainders
are Schur complements on pivot pairs, hence ratios of minors.
For new interior vectors choose a subset of the child boundary
bases extending the directly computed parent boundary basis.
This avoids iterating arbitrary changes of basis down the tree.
All frame entries then have polynomial bit length. Each retained
slice is an actual exterior coefficient in such a frame. Clearing
a common denominator in the frame coordinates bounds its bit length
polynomially by the determinant expansion, since the degree is
O(n) and the logarithm of the term count is polynomial. Echelon
tests of dimension at most 2^b use at most 2^{O(b)} poly(input)
bits by minor bounds. There are polynomially many degree triples
and at most 2^b retained vectors per triple. This gives the stated
bit complexity.

Run `python cutwedge.py` with Python 3.10+ and SymPy. The independent
reference recursively expands principal Pfaffians with signed
integer coefficients on 160 seeded examples, checking the returned
monomials as well as the degrees. A four-vertex example has perfect
matchings with red counts 0 and 2. Tying all four edge variables
with a common color makes its top Pfaffian vanish. Further checks
compare with direct edge subsets on 32 graphs and test a rectangular
pencil. These checks are finite, without proof-assistant verification.
