# Exact matching through a totally unimodular projection

The [small modular lift](ears.md) allows more than two interacting
scales. We first give an integral projection criterion on arbitrary
graphs, then construct the projection for a bipartite promise.
The reduction to an explicit integer program is independent of the
choice of IP algorithm.

**Runtime dependency.** For the logarithmic-dimensional polynomial
time conclusion we use Theorem 1.1 of
[Aggarwal and Morolia, Hexagon 2612.01866v1](https://hexagonmath.org/pdf/2612.01866v1#page=3)
([record](https://hexagonmath.org/2612.01866v1), December 14, 2026).
It states deterministic time 2^O(h) poly(input length) for integer
programming in h variables. This is a recent preprint result taken
as an input here, without an independent audit of its proof.
For fixed h one can instead use classical fixed-dimensional IP.

## Projection criterion

Let P be a nonempty perfect matching polytope, w the red count, and
T a rational affine map to h coordinates. Assume T is integral at
one matching, and the columns

    T(M) - T(N)   for adjacent perfect matchings M,N

form a totally unimodular (TU) matrix, meaning every square minor
is 0 or ±1. These are actual differences, not just parallel directions.
Assume w=c+g·T on the vertices with known rational c,g. In particular
all vertex images are integral by connectivity. We only need T,c,g,
not the list of columns. For related discrete convexity background
see [Danilov and Koshevoy](https://arxiv.org/abs/math/0304291).

**Integral fibers.** Put Q=T(P). Every integral point y of Q is the
image of a matching. In fact every vertex x of the fiber over y is
integral. In the minimal face F of P containing x, the linear part of
T is injective on the direction space. Otherwise x, being relatively
interior, admits a small displacement both ways in the fiber.
Take a vertex v of F and independent edge differences spanning that
space. Their images have full column rank and hence a square full-rank
minor of determinant ±1. Solving for x-v in this basis uses the
integral right side y-T(v), so the coefficients are integers.
Thus x is integral, hence a matching. Dimension zero is immediate.

**Explicit description.** For every u in {-1,0,1}^h compute

    u·y <= max_M u·T(M)

by ordinary weighted matching. Together these inequalities describe
Q exactly. Indeed, directions of any face of Q are spanned by images
of edge differences from its inverse face in P, by connectedness of
the latter's vertex graph. Choose a basis of directions of Q from
these images and complete to a square basis by standard unit columns.
The determinant is ±1 and the inverse has ternary entries by cofactors,
since adjoining unit columns preserves TU. The inverse rows dual to
the added columns yield the affine hull equations, using both signs.
For a relative facet take a basis of its directions first, extend by
one image direction outside its span and complete by units. The row
dual to that extra image direction gives, up to sign, the desired
relative supporting inequality. This also covers lower-dimensional Q.

It follows that adding g·y=k-c and requiring integral y gives an
exact IP with h variables and at most 3^h+2 inequalities. There is
no signed coefficient evaluation. For witness recovery fix an
integral solution y and try deleting edges one at a time, accepting
deletions that retain a nonempty polytope with y in its image.
The same inequalities recomputed on the smaller graph test this:
deletions give faces, so the same proof applies. The surviving
minimal support is a matching. The resulting deterministic bound
using the cited theorem is 2^O(h) times a polynomial in input length.

## Hidden signed digits on bipartite graphs

On a bipartite graph of order 2r suppose there are positive integer
scales g_1,...,g_h where every ratio g_(i+1)/g_i is an integer at
least seven. For every oriented single alternating cycle flip, suppose
the change of red count is

    sum_i g_i v_i,    v_i in {-1,0,1},

and the resulting digit columns v are TU. Digits are unique since
each scale exceeds twice the sum of all previous scales. Neither
scales nor columns need be given.

A concrete sufficient case is when every absolute nonzero change
is the sum of a consecutive interval of scales. Such signed interval
columns are TU: in any square submatrix first negate negative columns,
then subtract each preceding row from its successor simultaneously.
Each column has at most one +1 and one -1. Expand on a sparse column
or, if all have two entries, use the zero row sum across rows to
obtain determinant zero.

**Construction.** Fix a reference matching A. For j<h use the
lifting theorem in ears.md with modulus g_(j+1) and bound
D_j=g_1+...+g_j. Indeed 6D_j < g_(j+1) by the geometric sum.
All higher digits vanish modulo this modulus and the lower part is
in [-D_j,D_j]. Normalize the lifted matching cost L_j to vanish at A.
Its change is exactly the lower part on every flip. Set L_0=0 and
L_h=w-w(A). Then

    T_j = (L_j - L_(j-1))/g_j

has the required digit changes. This is an affine map computable
with polynomial bit lengths. Apply the projection criterion.

**Blind enumeration.** Remove unused trailing scales. The highest
remaining scale occurs in some flip, so its size minus the sum of
all smaller scales is at most r. Thus g_h <= 2r and h=O(log(r+1)).
Handle constant w directly. Enumerate all possible first scales and
successive integer ratios under this cap. There are O(r²) lists:
the sum over all lists of 1/g_h² is bounded by

    (sum_{j>=1} j^(-2)) / (1 - sum_{j>=7} j^(-2)).

Use the constructive ear routine, skipping a list if any required
representative fails the bound. On an incorrect list a projection
may fail the hypotheses. Run the same finite tests, discarding any
trial that fails to return a verified matching of the requested
count. The computed coefficients still have polynomial bit length
by the ear recursion. One valid list suffices for completeness.
This proves the promised polynomial bound using the cited IP result.

For example the scales 1,7,49,... may all interact: between two
terminals use internally disjoint odd paths, with odd-position red
counts equal to zero and the successive prefix sums of the scales.
For a positive count s use length 2s+1 and mark s odd positions.
Use one blue edge for zero. Each matching selects the odd positions
on exactly one path and even positions elsewhere. Every pair differs
by one cycle, so all interval gains occur, with logarithmically many
scales. Triangles link them into a single class in [factor.md](factor.md).

## Scope

[tufiber.py](tufiber.py) uses [ears.py](ears.py) on small weighted
bipartite instances. It compares ternary inequalities and interval
difference coordinates against direct enumeration, including a
product with different matchings at one projected point. It does
not implement the cited IP algorithm or formally verify the proof.
The projection lemma itself applies to nonbipartite graphs, but the
automatic construction here uses bipartiteness. Arbitrary red-count
changes need not have the promised digit representation. No general
polynomial algorithm follows.
