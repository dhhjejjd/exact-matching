# Target Pfaffian coefficients with moving subspaces

Consider a 2n by 2n alternating matrix

    A(x,y) = sum_i x_i A_i(y)

with independent commuting x_i and rational polynomial entries of
degree at most D in y. A single x_i may contribute to many different
powers of y. We use dense encoding, or count D in the running time.

For a set S of variables let W_S be the sum of the images of its
matrices **over Q(y)**. Given a binary tree on the variables, let
b be the maximum dimension of W_S intersect W_out across its cuts.
The outside is the complementary set of variables.

**Theorem.** In deterministic 2^{O(b)} poly(input,D) bit time we can
find all k for which [y^k] Pf A is a nonzero polynomial in x.
For each such k we give an assignment in {0,...,n} to every x_i
witnessing nonvanishing. Neither leaf rank nor the dimension swept
out by moving subspaces over Q is bounded.

This extends the top-degree test of [cutwedge.md](cutwedge.md).
A color per variable no longer suffices. For instance two disjoint
alternating blocks of order two with upper entries x_1(1+y) and
x_2(1-y) give zero coefficient at y despite two contributions.
As another example take bivectors (a+y c) wedge b and a wedge d
for a basis a,b,c,d. Their image planes are complementary over
Q(y), although their constant and linear coefficient spaces
overlap over Q. The total span drops at zero. Direct sums of these
examples can make the discrepancy arbitrarily large on the cut
separating the two types of plane.

## Samples and cuts

Take the nD+1 integers from zero through nD. If the total image
span at a sample is deficient, the full Pfaffian is zero there
for every assignment. Set that sample aside and restore a zero
when interpolating. At every remaining sample t,

    dim(W_S(t) intersect W_out(t))
      = dim W_S(t) + dim W_out(t) - 2n
      <= dim W_S + dim W_out - 2n.

Here W_S(t) uses images of the evaluated matrices. The inequality
holds because a specialized rank cannot exceed the generic one.
If no samples remain, interpolation already proves vanishing.
No common choice of bases or generic pivot pattern is needed.

In fact the algorithm pays only for the maximum sampled cut value.
We make no claim that the maximum of several cut functions is
submodular. For the generic width, the dimension sum minus total
dimension is symmetric and submodular, with a polynomial value
oracle: compute ranks by maximizing over 2nD+1 samples, using the
degree bound on minors. Hence the decomposition search of
[Korhonen and Oum, v2](https://arxiv.org/abs/2601.04756v2) applies
in 2^{O(b^2)} poly(input,D) time if a tree is not supplied.

## Testing a partial assignment

Fix a node S and a remaining sample t. Use U=W_S(t), V=W_out(t),
B=U intersect V. Extend a basis of B to a basis of V by a list F.
Write omega(M) for the bivector with upper triangular coordinates
of M. For a partial assignment a put M=sum_{i in S} a_i A_i(t).
The exponential exp(omega(M)) belongs to the exterior algebra
of U. We test it by wedging with the list F and any subset of
the boundary basis, then reading the coefficient of the ambient
volume element in the original coordinate order.

These tests determine the pairing against the entire exterior
algebra of V. Indeed a basis wedge omitting any member of F cannot
supply all directions of the quotient by U. Its pairing is zero.
There are at most 2^b remaining tests. For a test list C of length
q the answer is zero for odd q. For even q it is

    (-1)^(q(q-1)/2) Pf [ M   C ]
                       [ -C' 0 ].

To see this, append q auxiliary coordinates. Each must occur once,
forcing all cross factors C_j wedge f_j. Collecting the auxiliary
vectors at the end gives the displayed sign. The implementation
drops this fixed sign per coordinate. At the root C is empty, so
the actual Pfaffian is recovered without any basis correction.

Concatenate the tests over **all samples** into a single rational
vector for a. Take spans over Q with the same multipliers at every
sample. Independent basis choices for each sample would generally
lose cancellations during interpolation.

## Bottom-up algorithm

At a leaf test all values 0 through n and retain actual assignments
whose vectors form a basis. At a join take the Cartesian product
of the two retained lists, recompute the parent vectors directly
from those assignments, and retain a basis again.

For correctness consider a linear relation on the left child
vectors. At each sample it annihilates every outside test. Fix a
right assignment and a parent test. The exponential on the right
wedged with the parent test lies in the outside algebra for the
left child. Since even elements commute, the exponential of the
sum factors, so the relation holds for this parent coordinate too.
The same argument applies to the other child. Consequently the
retained products span all grid assignments inductively, even
when the coordinate lists vary between samples.

At the root restore the zero samples and interpolate each retained
vector in y. Extracting any coefficient is a linear functional.
It survives on some assignment exactly when it survives on a
retained one. Degree in each x_i is at most n, so the grid detects
every nonzero coefficient polynomial by univariate interpolation
in each variable. A retained tuple certifies an evaluation, not
necessarily a single surviving monomial.

Each list has length at most (nD+1)2^b. Each candidate uses at
most that many Pfaffians of order at most 4n. Rational bases have
polynomial bit length by minor bounds on the input spans. The
bordered Pfaffians also have polynomial bit length by denominator
clearing and the signed expansion. Recomputing from actual grid
assignments avoids any recursive coefficient growth. Rational
elimination on the lists therefore fits the stated bit bound.

## Scope and verification

With one variable per graph edge, use the edge bivector times y
for red and times one for blue. To recover a matching, test polynomial nonvanishing
under each proposed deletion by rerunning the algorithm. This
preserves width since each side's image span can only shrink.
A minimal surviving edge set is a perfect matching. The direct
graph representation still has ordinary graph branch-width.
For arbitrary grouped variables the method tests the actual
signed polynomial, without asserting that grouping preserves
the original matching question. General Exact Matching remains
unresolved by this approach.

Run `python cuteval.py` beside cutwedge.py with SymPy. The code uses
a supplied or balanced tree and returns evaluation witnesses and
the sampled width. It does not implement decomposition search or
graph self-reduction. A signed recursive expansion checks all
degrees and returned assignments in 60 seeded instances and the
two width-zero examples. These are finite checks, not a formalization.
