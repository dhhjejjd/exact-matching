# From ordinary mixed minors to all deletion counts

Let G have 2n vertices, a perfect matching, and red and blue edges.
Take any sets X,Y of vertices, possibly overlapping. For each odd
set Z contained in Y we may delete Z and one more vertex x in X
outside Z. We want to keep a subset of X realizing **every**
attainable red count on the remainder, simultaneously for all Z.

The ordinary rank r below is that of the X by Y block of the
inverse generic Tutte matrix. Choose any column basis C by the
[polynomial mixed-minor oracle](slotpivot.md), using
[Cunningham, Theorem 20](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22).
For c in C let S_c be the union over x in X other than c of the
red counts after deleting x,c.

**Representative theorem.** A single subset of X of size at most

    sum over c in C of |S_c| <= n r

suffices. The underlying coefficient rank is independent of the
chosen pivot columns. A polynomial-time randomized algorithm
extracts representatives using just those columns. There is a
deterministic polynomial algorithm under a checkable condition
on the pivot pairs alone, given below. Already for r=1 all n
names can be necessary. Thus ordinary pivot rank alone cannot
bound representative size independently of graph order.

## The field matters

Give each edge its own variable over the rationals, and let K
be their rational function field. Form the skew Tutte matrix A(z)
multiplying red entries by z. Write

    D(z) = Pf(A(z)) A(z)^{-1}.

Its entries are signed two-vertex deletion Pfaffians by Pfaffian
cofactor expansion, of degree at most n-1 in z. Zero diagonals
handle repeated names. The pivot columns at z=1 still form a
basis on X over K(z): scaling independent red variables by z is
an automorphism over Q(z) with inverse scaling by 1/z.
The scalar Pfaffian is nonzero by the perfect matching assumption.

Concatenate all coefficient matrices of D[X,C] side by side.
Take a row basis over **K**, not K(z), with names U. Its size
has the stated bound since column c has at most |S_c| nonzero
coefficient columns. Every row x on C is a K-linear combination
of the chosen rows as a polynomial identity. Because C spans
all columns on X over K(z), the same coefficients work on all Y.
In particular the concatenated matrix for Y has the very same
row dependencies. This proves basis independence. Each S_c can
also be replaced in the bound by its enclosing integer interval,
whose endpoints follow by ordinary weighted matching.
To minimize the sum of those interval lengths, process columns
in increasing length order, retaining independent ones by the
ordinary mixed-minor oracle. This is minimum-weight matroid basis
greedy, with unsupported columns treated as loops.

Fix any ordered odd list of distinct vertices Z in Y. Expand
the Pfaffian of A(z)^{-1} on the list (x,Z) along the first row.
All its cofactors are independent of x. The same row identity
therefore holds for these Pfaffians and still holds after
multiplication by Pf(A(z)). By the Pfaffian complement identity
these are signed deletion Pfaffians, interpreted as zero on
repetition. Equivalently, the complement identity follows by
putting the deleted indices first and eliminating the complementary
skew block by congruence, using the Pfaffian of an inverse.
One can first work with a fully generic skew matrix where that
block is invertible, then clear denominators and specialize.

The coefficients of the row identity are independent of z, so
it survives extraction at **each** power. Every distinct matching
of the remaining graph contributes a different edge monomial.
Thus a given coefficient is nonzero exactly for an attained count.
If nonzero for x it is nonzero for some name in U outside Z.
The reverse implication follows from U being a subset of X.

One may survive up to f further forbidden names by taking f+1
successive bases, removing each before the next. If the original
witness is not already retained, one whole basis avoids the
forbidden names and originally spanned its row. Use the same
coefficient columns throughout.

## Extracting rows

**Randomized.** Evaluate the same edge variables at random integers
from 1 through H, independently per edge. At z=1,...,n concatenate
the X by C blocks of the numerical inverses. Stop with a failed
sample if any matrix is singular. At each point the missing
Pfaffian factor merely rescales a block, and Vandermonde
interpolation is an invertible column operation. A row basis of
this numerical matrix is a true basis if the coefficient rank
has survived. Indeed any nonzero numerical minor of the evaluated
polynomial coefficient matrix was generically nonzero.

For coefficient rank h, one fixed nonzero h-minor has total
edge-variable degree at most h(n-1). Each of the n full
Pfaffians has degree n. The polynomial zero bound gives failure
probability at most (n²+|X|(n-1))/H, including singular samples.
Numerical rank loss need not be detected. It can lose counts
but retaining actual vertices cannot create spurious ones.
Exact rational linear algebra suffices with polynomial bit lengths
for polynomial-bit samples. This is no derandomization of general
coefficient testing.

**Deterministic.** For each pivot pair x,c test whether the
remainder has a perfect matching. If so compare the minimum and
maximum red counts. Require equality in every such test. We can
find such a pivot basis whenever one exists: test all columns of
Y, discard any failing even once, and check whether the remaining
columns still have rank r. Use skew symmetry to run the ordinary
row algorithm with the roles of X and Y exchanged. Partition
X into cells in which, for each c, all defined counts agree.
Undefined entries are wildcards. A greedy compatible partition
suffices. With h cells take an ordinary row basis on C within
each cell, retaining at most h r names. Within a cell, each
column of D(z) on C is its value at one times a fixed power of z
(or is zero). Thus each ordinary basis supplies exactly the
z-independent dependencies needed above. No rigidity is required
for nonpivot pairs or larger deletion sets. On failing the test
this algorithm returns undecided. Singletons always suffice as
cells when the test passes but need not compress anything.

## A sharp family

On a cycle numbered 0 through 2n-1, n>=2, make (2i,2i+1)
red and the other edges blue. Take X the even vertices and Y
the singleton {2n-1}. Deleting 2i and 2n-1 leaves two even paths,
allowing empty paths, with unique total count i. The first path
uses i red edges and the other only blue. Thus r=1 and every
one of n names is indispensable. The graph is matching covered
and has just one nonzero absolute flip size. The bounded summaries
in [stream.md](stream.md) preserve costs for one fixed graph,
not across varying deletions of that graph.

## Checks and scope

[coeffrows.py](coeffrows.py) implements both methods, using
[slotpivot.py](slotpivot.py) only for ordinary pivots. Exact
subset recursion independently checks all odd contexts on 120
small graphs and the sharp cycles. Fixed seeds are for regression,
not a proof of success for every specialization. The theorem
preserves support, not multiplicities. It does not give the
remaining matching at a requested count without an additional
search. No proof-assistant verification is claimed.

