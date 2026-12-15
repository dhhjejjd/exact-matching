# Deterministic deletion representatives by column containment

Use the setting of [coeffrows.md](coeffrows.md). G is a simple
graph with a perfect matching. For every odd subset Z of Y one
may delete Z together with one x in X outside Z. We want a
single subset of X preserving every possible remaining matching
cost, for all Z simultaneously. X and Y may overlap.

Here is a deterministic polynomial test giving **exact coefficient
rank and a basis**, even when every useful pivot column has
multiple costs in its entries. The test is sufficient. If it
fails, a relaxed version still gives a spanning set, sometimes
as large as X. The proof permits binary integer costs, including
negative ones, without enumerating degrees. The code tests red
counts.

## Ordinary data and the test

Let A be the generic skew Tutte matrix with independent edge
variables over the rationals, K their function field and B=A^{-1}.
All ranks in the test are ordinary K-ranks at unmarked edges,
available by [the mixed-minor algorithm](slotpivot.md) using
[Cunningham, Theorem 20](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22).
Choose a column set S containing Y. Initially take S=Y.

* Say u is covered if B[X,u] lies in the column span of B[X,S].
* Say v is active if B[v,Y] is nonzero.
* Ignore an edge uv if B[X union Y,{u,v}] has rank at most one.

On every other edge uv impose

    a_u + a_v = w(uv)

if u is uncovered and v active, or conversely. Solve for rational
vertex potentials by elimination. If feasible, partition X into
groups X_i of equal potential. In each group select an ordinary
row basis on S. Their union preserves all the requested costs.
Moreover **when S=Y**, its cardinality

    sum_i rank B[X_i,Y]

equals the rank over K of the concatenated coefficient matrices
of the marked deletion Pfaffians on X by Y. This is minimal
for spanning those coefficient rows. Support alone may need fewer
names. With one group and S=Y the ordinary rank itself suffices.

## Proof by rescaling

Let d clear the denominators of a. Mark each edge variable by
multiplication by t^(d w(uv)). This only dilates the cost axis.
Write P for the diagonal matrix of t^(d a_v). The marked Tutte
matrix is P A' P, where A' marks only by the residual exponents
d(w(uv)-a_u-a_v). All these substitutions are invertible variable
scalings over the rational function field with t adjoined.

First, changing any ignored variable cannot change the inverse
block on X by Y. Indeed the derivative of the inverse with
respect to that variable, restricted to this block, is up to sign

    B[X,u] B[v,Y] - B[X,v] B[u,Y].

It vanishes by skew symmetry and the rank-one test. In characteristic
zero a rational function with zero derivative in one variable is
independent of it. This identity holds with all other variables
still indeterminate, so it survives their rescaling. Thus in
computing the inverse block of A' we can leave all ignored
variables unchanged.

Now write the resulting matrix as A+E and its inverse as B'.
From B'=B-B E B' we get

    col B'[X,Y] contained in col B[X,S] over K(t).

Indeed each nonzero E_uv contributes a multiple of B[X,u] B'[v,Y].
If v is inactive its row remains zero under variable scaling.
Otherwise u must be covered by the potential equations. For
S=Y containment is equality by invariance of rank under scaling.

Multiply the inverse of P A' P by its Pfaffian to get the signed
deletion matrix D(t). On our block, right scaling and the common
nonzero scalar leave the column space unchanged. Thus it lies in

    P_X^{-1} col B[X,S],

with equality for S=Y. We need row dependencies **constant in t**.
A vector with entries in K annihilates this last space if and only
if its restriction to each X_i annihilates B[X_i,S]: the groups
have distinct Laurent monomials and coefficients in K. The selected
bases therefore span the coefficient rows of D(t) over K, and
are independent in the equality case. As in coeffrows.md, expand
the inverse Pfaffian on (x,Z) along x and apply the complementary
Pfaffian identity. The same constant dependencies transfer to
all odd contexts, including zero for repeated indices. Distinct
matching monomials give nonzero coefficients exactly at attainable
costs. No numerical Tutte evaluation is used.

## Relaxation and complexity

If S=Y fails, one can anchor a_x=0 throughout X. Start by adding
to S each endpoint u of a nonzero-cost edge uv with v active.
The all-zero solution works. Try removing each added column once,
keeping a removal if the anchored system is feasible after
recomputing coverage. Select the ordinary basis on the resulting
S. This heuristic does not minimize its rank. Any supplied S with
a feasible system works, also without anchors.

In particular take any proposed potentials with h values on X.
Suppose at most k edges violate the required equations for Y.
Add both endpoints of those edges as columns. Coverage only grows,
and all the violations disappear. This gives a deterministic
bound of h(r+2k) names, r the ordinary rank, even for arbitrary
binary-encoded integer costs. One can also run the test separately
on parts of X with different column enlargements. All steps take
polynomially many ordinary rank calls and polynomial-bit arithmetic.
There is no guarantee of strict compression or of a witness
matching for a requested cost from these tests alone.

## A connected separation

Take two complete bipartite blocks with p and q vertices per side,
p>=2, q>=4. Number each side from zero. Add two cross edges,
each from left zero of one block to right zero of the other.
Only the diagonal edges of the second block are red. All edges
are supported: crossing uses both links and leaves two smaller
complete blocks. Take X the first left side and Y the entire
second block.

The inverse block X by Y has rank one. Indeed inverse entries
on the same shore vanish. For x in X and y on the second right
side, deleting x,y forces the link from second left zero to
first right zero and forbids the opposite link by shore balance.
The remaining two determinants factor by block, with signs
separable in the deleted row and column by cofactor expansion.
Equivalently the cross block of the inverse bipartite matrix has
rank one by block inversion. Each such deletion admits multiple
costs: on the second block after deleting left zero and right y
one can avoid all diagonals or keep a common diagonal. For
avoidance the forbidden pairs are a matching on sides of size
at least three. Thus the rigid pivot test in coeffrows.md fails.

Every red edge has both ends in Y, hence covered. Zero potentials
solve the new system and just one name works for all odd contexts.
The [sharp cycle](coeffrows.md) still requires every name. In
that case the coefficient rank is n, even though the ordinary
rank is one.

## Checks

[motion.py](motion.py) implements the test and relaxation with
[slotpivot.py](slotpivot.py). For small inputs it independently
enumerates costs by subset recursion for every odd context and
compares sizes with a sampled coefficient rank from
[coeffrows.py](coeffrows.py). Sampling is only a regression check.
Tests include overlapping sets, two-block graphs, a triangle
attached to K4 and the sharp cycles. These are finite checks,
not a formal verification.

