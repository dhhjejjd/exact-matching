# A fixed-target barrier for affine integrality tests

Consider the complete bipartite graph with n vertices on each shore,
red off the diagonal and blue on the diagonal. Write P for the
doubly stochastic matrices, w for off-diagonal mass, k=n/2 and Q
for the convex hull of permutations moving exactly k indices.

Let T be any h real affine forms on the matrix entries, required
to take integer values on the target permutations only. Add a list
of linear inequalities in the original entries valid for Q. Ask
whether Q equals the convex hull of the points satisfying

    x in P,   w(x)=k,   T(x) in Z^h,   all listed inequalities.

**Theorem.** Let n=12s for even s and h+1 <= s/10. Equality
requires at least

    binom(2s,s) / sum_{j=0}^{s/2} binom(2s,j)

listed inequalities, exponential in n. In particular a polynomial
number of original-space cuts requires linearly many affine
integrality tests. Even the target is fixed before choosing T.

This rules out extending the integral-fiber guarantee in
[tufiber.md](tufiber.md) to all instances in logarithmic dimension,
even with such cuts. It does not rule out a decision algorithm
that only needs one witness, adaptive branching, or a formulation
with freely chosen auxiliary variables. In fact this particular
decision instance is easy. For a different model,
[Jia, Svensson and Yuan](https://arxiv.org/abs/2211.09106)
prove an exponential linear extension complexity bound for exact
bipartite matching. We do not claim a lower bound for arbitrary
mixed-integer extensions.

## Normalizing forms integral only on the target

For one form T write its value on a permutation pi as T(I) plus
the sum of arc costs c(i,pi(i)), subtracting each diagonal coefficient
from its row so c(i,i)=0. Work modulo one. For each l in {2,3,6}
every permutation moving l indices has the same cost sum f_l modulo
one. Indeed for any two choices, outside the union of their supports
there is room to move k-l indices by a common cycle, since
n-2l >= k-l >= 2. Both extended permutations have integral value.

Using three disjoint transpositions or two disjoint 3-cycles gives

    3 f_2 = f_6 = 2 f_3  (mod 1).

Thus alpha=f_3-f_2 satisfies 2 alpha=f_2 and 3 alpha=f_3 modulo one.
Subtract alpha from every off-diagonal cost. All directed cycles
of lengths two and three now sum to zero modulo one. The remaining
arc costs are vertex potential differences modulo one: take the
potentials from arcs out of a fixed root and use digons and triangles.
Subtract the potential differences to get integer arc costs z.
The constant T(I)+alpha k is integral by evaluation on any target
permutation. By affinity, on the whole slice of P we therefore have

    T(x) = integer constant + sum z(i,j) x(i,j).

Do this separately for each form.

## A common invisible cycle

Reserve s/2 indices. On their complete digraph label each arc by
the h integer costs reduced modulo two and one extra bit equal to
one. By the binary zero-sum cycle bound n(F_2^d) <= 5d of
[Christoph, Knierim, Martinsson and Steiner](https://arxiv.org/abs/2407.07644),
there is a simple directed cycle C of even length l <= s/2 whose
integer cost sums are all even. Replacing fixed points by C changes
every normalized cost by an even integer. We will always evaluate
the original forms on the midpoint, which lies on the target slice.

## Exponentially many fractional vertices

Outside the reserved indices allocate 2s disjoint triples. On each
triple fix a low permutation moving two indices and a high one
moving three. On still unused indices fix a common cycle moving
s-l/2 indices. There is room, and all remaining indices are fixed.

For an s-subset S of the triples choose high exactly on S. This
gives 5s moves on the triples. Combine this assignment and the
common cycle with either fixed points or C in the reserved set.
The resulting permutations have counts k-l/2 and k+l/2. Their
midpoint x_S satisfies all the integrality tests by the normalization
and parity argument.

The two permutations differ by one cycle. Their union supports
only these two permutations, so the segment is an edge of P and
its midpoint a vertex of the slice. Neither endpoint is a target.
Consequently x_S lies outside Q.

Choose a family of s-subsets with pairwise symmetric difference
size at least s/2. Greedily taking a set and discarding nearby sets
gives at least the displayed bound, by bounding each discarded
ball in the full binary cube. The numerator is at least
4^s/(2s+1), whereas the denominator is at most
2^(2s H_2(1/4)) by the binary entropy bound, with H_2(1/4)<1.

## One valid inequality removes at most one

For distinct chosen S,U put D=S symmetric-difference U. The average
of x_S and x_U belongs to Q. To see this, construct two permutations
retaining the common choices on triples outside D. On D give the
first permutation exactly (|D|+l)/2 high choices and the second
the complementary ones. This is possible since |D| >= s/2 >= l
and both numbers are even. The first permutation has s+l/2 high
triples and takes fixed points on the reserved set. The second
has s-l/2 high triples and takes C. Both use the common cycle and
have weight k. Their average is the desired matrix entry by entry.

A linear inequality valid on Q cannot strictly exclude both points,
since it would exclude their average. Each point must be removed
for the proposed convex hull to equal Q. This proves the bound.

[midcuts.py](midcuts.py) checks the arithmetic with rational forms,
short zero-sum cycles and sampled codes, including equality of the
full incidence matrices after averaging. It does not prove the
cited zero-sum theorem or formalize the general argument.
