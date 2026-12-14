# Factoring exact matching by triangular faces

Consider a simple graph on 2r vertices with a perfect matching.
Write w for red count. Partition the possible positive absolute
single-cycle changes 1,...,r into classes. We require just this:

* On each triangular two-face of the perfect matching polytope with
  heights a < b < c, all of b-a, c-b and c-a belong to one class.

The partition need not be finest. For class i choose a positive
common divisor s_i of its gains. Use arbitrary minimum and maximum
matchings A,B. Suppose each single flip at A or B of class i has
absolute change at most D s_i, for an integer D >= 1.

**Theorem.** Given this partition, scales and bound, deterministic
decision and witness recovery take N^O(D²) time for input size N.
The number of classes is unrestricted. We need neither the list
of faces nor a recognition algorithm for the promise.

In particular, if every rainbow triangle has span at most D, put
1 through D in one class of scale one and every larger gain in
its own class with scale equal to the gain. This works without any
bound on the largest cycle gain. It extends the no-rainbow case
in [faces.md](faces.md). The conclusion also allows large rainbow
triangles, for example isolated groups of changes {s,2s} with
different scales and no triangle mixing groups.

## Exact Cartesian product, with a constructive splice

Orient a polytope edge from M to N. Write t=w(N)-w(M).
Assign label zero if t=0 and otherwise (t/s_i)e_i in the class
of |t|, using separate coordinate vectors. As in [faces.md](faces.md),
edges are single-cycle changes and two-faces are triangles or
parallelograms. Labels sum to zero around each triangle by the
hypothesis, and on each parallelogram by opposite-side cancellation.
The closed-walk argument there gives a path-independent potential X
on matchings, normalized to X(A)=0. Compute X(M) by summing over
the cycles of A symmetric-difference M. In particular

    w(M) = w(A) + sum_i s_i X_i(M).

In any face, any w-minimum minimizes every coordinate: the changes
on its disjoint difference cycles to another vertex are nonnegative,
as each can be taken separately within the face. The dual statement
holds at a maximum. All w-minimizers of the face thus agree in X.

For **any** two matchings M,N, flip at M precisely the cycles of
their difference whose nonzero changes belong to a specified set
of classes. The new matching has N's coordinates in these classes
and M's elsewhere. Each component contributes the same label
regardless of the other flips. This works inside any face containing
both matchings. Thus the attainable vectors on every face are the
Cartesian product of their one-coordinate projections. No assertion
of a product decomposition of the graph or of the fibers is needed.

It suffices to list each coordinate spectrum with witnesses, use
subset-sum style DP taking one scaled value from each spectrum,
then splice the selected matchings one coordinate at a time.
The total range is at most r. This is about support, so signs of
matching terms in the Pfaffian are immaterial.

## Endpoint search for a coordinate

Fix f=X_i. We do not assume f is linear in edge indicators.
Suppose some edges of A have already been forced. To find all f
values within h units above zero, enumerate up to 2h additional
forced edges and minimize the **original w** for each feasible
prescription. Record f on each returned matching. Reverse at B
for the upper endpoint with initial pins from B.

Here is the reason this works even for a very large scale s_i.
Given a witness of value u <= h, splice it into A keeping only
class i. Call the result M. It obeys the initial pins and has
all other coordinates zero. In every further restriction by edges
of M, every w-minimizer has all other coordinates zero by coordinate
monotonicity and global nonnegativity. Its weight is therefore
w(A)+s_i v with 0 <= v <= u.

If v < u we can pin at most two more edges of M to exclude the
entire current minimum face. This uses the forcing argument of
[El Maalouly, Haslebacher, Taubner and Wulf, Theorem 9](https://arxiv.org/abs/2506.22619).
Indeed by the perfect matching polytope description, a defining
inequality tight throughout the minimum face is slack at M.
Nonnegativity gives a single edge of M absent throughout the face.
An odd cut tight at one crossing gives two crossing edges of M
since M crosses it at least three times. Degree equations and
the existing pins cannot separate. Either choice strictly increases
v and retains M. At most u stages suffice. At the upper end use B
instead and keep all other coordinates at their maxima.

## Interior search

We detail the transfer of the bounded-change argument of
[extrema.md](extrema.md) and [integer.md](integer.md), which builds
on the [bounded-change approach of fermionoid](https://github.com/fermionoid/deterministic-exact-matching/blob/f4415710f37af6d8bd70701f72655bafcb6008f6/research/bounded-change.md).
The essential point is that f is additive on each difference cube,
though not assumed to be a linear objective globally.

Write H=f(B). Use the endpoint search within 320D² of either end.
Otherwise take the positive f-gains on A versus B and prune them
by Section 3 of integer.md, obtaining modulus d <= D and retained
multiples of d. If target u is attainable, among matchings with
f congruent to u modulo d minimize lexicographically

    number of edges outside A union B, f, number of edges outside A.

For this representative Y, at most d-1 difference cycles against A
remain: among d, a nonempty subset has total change zero modulo d,
and resetting those toward A improves the tuple. Thus f(Y) <= (d-1)D.
Every intact retained cycle uses the A side by the same comparison.
Against B at most d-1 difference cycles contain a Y edge outside
the union, by improving the first objective.

The broken A versus B cycles have total f-gain at most 2(d-1)D.
Indeed telescope f along A to Y to B. On intact cycles the two
legs together contribute precisely their original gain. Every
remaining difference cycle on the second leg contains an outside
edge, since a cycle internal to the union must be a whole component.
The first leg and these remaining second-leg terms are each bounded
by (d-1)D. This replaces the restriction of a linear weight to a
vertex subset in extrema.md.

Guess the broken retained cycles, at most floor(2(d-1)D/d) of them.
Pin the A sides of all other retained cycles. For the correct guess
the lower endpoint search with h=(d-1)D recovers the value f(Y),
possibly on a different matching. The pinned cycles can still be
flipped independently with unchanged f-gains. The arithmetic in
Sections 2-3 of integer.md now applies verbatim: the intact retained
mass is at least H-208D² and the scaled multiset satisfies the
nonmultiple condition there. Consequently u-f(Y) is a subset sum
of the available gains. Test this by DP for each returned value.
All guesses and endpoint searches fit N^O(D²). This proves the claim.

## Checks and limits

[factor.py](factor.py) uses [faces.py](faces.py) for direct matching
enumeration. It conservatively joins classes on all pairwise adjacent
triples of distinct heights. It checks the full coordinate product,
pairwise splicing and endpoint pin steps, including mixed products
with rainbow triples. These finite tests do not implement the large
interior search or constitute formal verification.

The partition with a single class is always legal but its normalized
bound may grow with r. The proof does not give bounded scales for
arbitrary graphs, nor an efficient way to identify the finest valid
partition. Unrestricted deterministic polynomial time remains open here.
