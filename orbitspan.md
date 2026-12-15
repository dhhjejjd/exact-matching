# Exact coefficient rank after the first plateau

Let G be a simple red-blue graph on 2n vertices with a perfect
matching. Give the edges independent variables over the rationals
with function field K. In its skew Tutte matrix A(z) multiply
each red variable by z. For arbitrary vertex lists without
repetitions X,Y let B(z) be the X by Y block of the inverse.
Consider the ranks

    r = rank B(1),
    h = rank of the horizontal concatenation of all coefficients
        in z of D(z) = Pf(A(z)) B(z),
    e = h-r.

Ranks are over K. A basis of the latter rows gives simultaneous
exact-count representatives for all odd deletion contexts in Y
by [coeffrows.md](coeffrows.md). Unlike [ratios.md](ratios.md),
we impose no diagonal motion hypothesis.

**Result.** At most e+2 dyadic evaluations suffice to find h and
a row basis, without knowing e. For a supplied tree decomposition
of width t, the entire computation takes deterministic time

    2^O((t+1)(e+2)) poly(input length).

Evaluations here retain the generic edge variables. Testing ranks
of the resulting blocks is the computational issue. We give a
signed two-copy calculation on the decomposition. This result
concerns coefficient rank. It does not yield a polynomial algorithm
for unrestricted Exact Matching, and bounded-treewidth matching
support itself can already be handled by elementary dynamic
programming.

## 1. Semilinear growth

Write W for the column space of B(1). Let sigma be the automorphism
of K doubling each red variable and fixing the other variables.
For j>=0 put

    W_j = W + sigma W + ... + sigma^j W.

These are the column spans of the blocks B(1),B(2),...,B(2^j)
taken together. Every full Pfaffian at these points is nonzero
by automorphism. Multiplying individual blocks by their Pfaffians
therefore does not change the span. The union of W_j equals the
column span of the coefficient matrices: one inclusion is by
evaluation and the other by Vandermonde interpolation, since
the powers z^k evaluate to (2^k)^j with distinct bases 2^k.
The entries of D are signed deletion Pfaffians of degree at most
n-1. Thus n blocks suffice even without a plateau. One may use
any upper bound on the number of possible degrees instead, such
as one plus the smaller color class size.

If W_j=W_{j-1} for j>=1, then sigma W_{j-1} is contained in
W_{j-1}. No future block increases rank. More precisely, the
successive dimension gains are nonincreasing: sigma induces a
semilinear surjection from W_{j-1}/W_{j-2} to W_j/W_{j-1},
with W_{-1}=0. Thus before a first plateau at most e strict
increases occur after the initial block. A path on 2n vertices
numbered from zero, with edges (2i,2i+1) red and the rest blue,
X all even vertices and Y={2n-1}, has r=1,h=n. The successive
degrees of the unique two-vertex deletions are 0,...,n-1, so n
blocks can be needed.

The span argument also holds for integer costs of either sign
with finitely many degrees. The bit complexity below is for
red counts. Evaluating 2 to a binary-encoded cost need not
have polynomial bit length.

## 2. The rank oracle needed

Start with an invertible r-minor on rows I and columns C from
the [ordinary mixed-minor algorithm](slotpivot.md). In each
block only columns in C are needed, by applying sigma. Hold
a nonsingular minor of the columns accepted so far. To insert
one more column try adjoining each remaining row. By elimination
some extension succeeds exactly when this column is independent.
A rejected column stays dependent. Stop on a plateau, on reaching
all rows, or after the degree bound. The final rows are independent
on the coefficient matrices and have cardinality h.

For any queried square minor let J be the distinct exponents j
in its columns and k=|J|. Form the bordered matrix

    [ diag_{j in J} A(2^j)     P ]
    [          Q               0 ].

The column of P for (y,j) is the unit vector at y in block j.
The row of Q for x has a one at x in every block. The Schur
complement is minus the queried matrix. Thus generic nonvanishing
of this determinant tests the minor. All copies of a given edge
share **one** indeterminate. Assigning fresh variables per block
would change the problem.

## 3. Signed coefficient norm

Denote this determinant by F. Test whether

    sum_alpha ([edge monomial alpha] F)^2

is positive. This sum is over edge-variable exponents, with
dyadic numbers treated as scalar coefficients. Use two copies
of the determinant expansion. For each original edge process
all its entries in the two copies together: choose any subset
of the two orientations in each block of each copy, requiring
equal total uses of this edge in the two copies. The multiplier
is the product of the signed entry scalars, including the
skew signs. Treat border entries independently in the copies
without any equality constraint on their choices. Require each
row and each column to be used exactly once per copy.

Here are details for the permutation signs. Give all row and
column slots a fixed total order in each copy. An entry contributes
the wedge of its row slot followed by its column slot. Multiply
in a separate exterior algebra per copy, taking an ordinary
tensor product between copies. Overlaps give zero. For disjoint
masks U,V the sign when appending V in sorted order is minus one
to the number of pairs u>v with u in U, v in V. Entry factors
commute since they have degree two. A complete term is the
permutation sign times a fixed order sign, as seen by reordering
to all rows followed by their matched columns. The fixed sign
cancels between copies. Hence the sum is precisely the norm,
including cancellations among permutations with identical edge
monomials.

On a rooted binary tree decomposition assign each original edge
group to a bag containing both ends. Attach every block row and
column at vertex v, and its border slots, to bags containing v.
Assign border entries at such a bag. Keep two masks of occupied
slots of bag vertices and sum signed weights for each state.
Before forgetting a vertex require all its slots occupied.
At a join multiply compatible disjoint-mask states with the
wedge sign just described. For computing signs include also
the slots of forgotten vertices: these are all occupied and
their identities are fixed by the subtree. This accounts for
inversions across subtrees even when no forgotten slot is stored
in the state. The empty root receives the norm.

There are O(k) slots per vertex, at most 2^O(k) choices per
edge group and 2^O(k(t+1)) state pairs per join. Stored integers
have polynomial bit length by bounding partial sums by the
number of entry subsets times the maximum dyadic product.
This proves the time bound since k<=e+2. A vertex ordering
gives the analogous bound using the maximum number of vertices
still incident to future edges after a prefix, plus one.

## 4. Scope of the implementation

[orbitspan.py](orbitspan.py) uses the ordering version, retaining
completed slots in the masks for signs. It uses
[slotpivot.py](slotpivot.py) for the initial basis. The reference
code has a 150,000-state guard per intermediate table; exceeding
it raises an exception, never a rank decision. Dense examples
can already be expensive at six vertices. It does not implement
tree joins.

Tests compare three bordered norms with explicit symbolic
determinants, including a zero produced by cancellation. They
also compare the extracted ranks and rows with symbolic deletion
Pfaffians on 60 small inputs, and check the sharp path family.
A square 0-1-2-3-0 with tail 3-4-5, red edge 2-3 and all other
edges blue, has X={0,2,4}, Y={5}. The first two deletions have
only cost zero, while deleting 4 and 5 permits zero and one.
The marked line therefore fails diagonal motion, but its
coefficient rank is two and the algorithm retains 0 and 4.
Making 4-5 red leaves these deletion costs unchanged and permits
a further block to exercise the plateau stop. These are finite
regressions, not machine-checked proofs.

