# An exact rank formula for paired rows

We give polynomially checkable **upper** rank certificates for the
whole two-layer transfer model of [strands.md](strands.md), including
internal arcs, arbitrary slot restrictions and overlapping cycles.
The formula also gives an algorithm parameterized by slot components
under a no-coloop promise. Finding optimal certificates without a
promise remains an optimization problem.

## 1. Model and formula

A matrix has n columns. Rows come in pairs. For each pair i take a
list of ordered column pairs (a_k,b_k). Its k-th independent variable
occurs at a_k in the low row and b_k in the high row. Either address
may be absent. Add occurrences that land in the same cell. Different
lists use disjoint variables. An unpaired row can be padded by zero.
Rank is over the rational function field over Q.

Choose a column subset S. Call an occurrence active if its address
is in S. Let r count rows with at least one active occurrence.
Choose a subset P of pairs for which the active index lists on
the two sides agree and are nonempty. In each chosen pair fix one
active index o. For each other active index k put

    u_ik = e_(a_k) - e_(a_o)
    v_ik = e_(b_k) - e_(b_o) - u_ik.

Let D be the rational span of all these v vectors, d its dimension.
Require a choice of one u per pair in P that is linearly independent
modulo D. We call such (S,P) admissible. Empty P always works.

**Theorem.** The exact rank is

    min   n - |S| + r - |P| + d
    over admissible (S,P).

A certificate gives S, P and the chosen indices. Verification uses
only rational linear algebra. For fixed S,P the choice can also be
found by ordinary matroid intersection between the pair partition
and independence modulo D. This is the independent transversal
criterion of Rado. We use the standard
[matroid intersection algorithm](https://math.mit.edu/~goemans/18433S11/matroid-intersect-notes.pdf).
The two proofs below explain why both the quotient and the
transversal are needed.

## 2. Every certificate gives an upper bound

We first construct nonzero coordinates z_j on S over an extension
of the coefficient field such that

    z^v = 1   for every displayed relation vector v,
    sum_k x_ik z_(a_k) = 0   for each i in P,

where the sums use active indices only and powers are Laurent
monomials. To see existence, write z_j = exp(y_j) over the reals
near y=0. Impose a basis of the d linear equations D y = 0.
At y=0 specialize each selected low equation to coefficients +1
at the chosen k, -1 at o, and zero elsewhere. Its gradient is the
chosen u. The d+|P| gradients are independent. By the implicit
function theorem, solving in those pivot coordinates of y works
for all coefficient tuples in an open neighborhood. Such a
neighborhood contains an algebraically independent real tuple:
the countably many nonzero rational polynomials have zero sets of
measure zero. This realizes the rational function field faithfully.
No numerical choice is needed by the verifier.

Restrict to S and scale column j by z_j. For pair i in P the ratios
z_(b_k)/z_(a_k) are constant over active indices. Divide its high
row by this ratio and subtract the low row. The resulting row is

    sum_k x_ik z_(a_k) (e_(b_k) - e_(a_k)).

The scalar weights sum to zero. Subtracting the reference difference
inside every summand thus puts the row in D extended to the working
field. These |P| rows cost at most d dimensions together. Count the
other active rows individually and restore the n-|S| omitted columns.
This proves the upper bound, with no assumption on other rows.

## 3. A tight certificate from the generic kernel

Let X denote all N independent coefficients and h the right nullity.
Take z to be a linear combination of a kernel basis over Q(X) with
h new algebraically independent coefficients. Its transcendence
degree over Q(X) is h, since the coefficients can be recovered by
a left inverse of the basis matrix. Let S be its support.

Over Q(z), the row equations Mz=0 are linear constraints on X.
Within each pair two nonzero equations are dependent precisely
when their active index sets coincide and z_(b_k)/z_(a_k) is
constant there. Take all such pairs as P. Because coefficient
sets are disjoint between pairs, there are r-|P| independent
constraints. Consequently

    N + h = trdeg_Q Q(X,z) <= trdeg_Q Q(z) + N - r + |P|.

The relations z^v=1 imply trdeg_Q Q(z) <= |S|-d. Indeed select a
nonsingular d-column minor of an integer relation basis. Integer
combinations using the adjugate express a nonzero power of each
pivot coordinate in terms of the remaining coordinates. Thus

    n - h >= n - |S| + r - |P| + d.

It remains to verify admissibility. For a subset J of P take all
low ratios z^u from its pairs. Their transcendence degree is at
least |J|: dividing each corresponding low equation by its
reference coordinate solves for a different reference coefficient
using only these ratios and the other N-|J| coefficients.
Their transcendence degree is at most the dimension of the span
of these u modulo D. Choose a basis modulo D and clear denominators
to express powers of all other ratios through basis ratios.
Hence every J satisfies Rado's criterion, proving admissibility.
This finishes the formula, including h=0 by taking S empty.

For example take three low rows on successive edges of a triangle
and copy them into the high rows on three entirely new columns.
The full choice of pairs has d=2 and |P|=3, yet the matrix is two
copies of an invertible generic matrix. The low differences span
only two dimensions. Dropping the transversal test would give a
false upper bound.

## 4. A parameterized search under a promise

Join the two addresses of every variable in an undirected graph
on columns, using a common pinned vertex for absent addresses.
Let c be the number of components avoiding that vertex. Suppose
that whenever the columns are dependent, deleting any one row
preserves rank. Then rank takes 2^c times polynomial time.

Indeed, if the right kernel is nonzero, there is a left kernel
vector l with every coordinate nonzero. Each coordinate is possible
by the deletion promise and a finite union of proper subspaces
cannot cover a vector space over an infinite field. Differentiate
Mz=0 with respect to each variable, holding the new kernel
coefficients fixed, and multiply by l on the left. This gives

    l_low z_a + l_high z_b = 0,

with missing coordinates zero. Thus S is a union of unpinned
components and every active pair is proportional. Enumerate these
unions and take all active pairs, skipping inadmissible choices.
This includes the tight certificate above. For independent columns
S empty suffices. The algorithm does not verify the promise.

## 5. Application to internal transfer

Use the expanded network of [onebalance.md](onebalance.md) with
one row per node copy, one column per slot and per nonexit node
copy. Put incoming arc weights at the tail columns, with a diagonal
for each nonexit copy. A physical weight occurs at most once per
layer in the same head pair. Diagonals can be independent physical
variables shared across copies. Divide each nonexit column by
its diagonal and absorb this into its outgoing variables. This
is an invertible change of variables even when just one copy is
a nonexit, because the other tail column is absent. Negating arc
variables is harmless. Eliminating the triangular nonexit block
leaves the slot-to-exit path sums up to sign. Subtract the number
of nonexit copies from the formula to get transfer rank.

Thus a rank upper bound for the compressed network has a short
certificate even with unrestricted balance dimension. A lower
bound can be certified by a nonzero specialized minor: a nonzero
minor of order k has degree at most k and cannot vanish on the
whole grid {0,...,k} in every coefficient by interpolation.
Together these give NP and coNP membership for the rank threshold
problem here, without asserting a deterministic polynomial search.

The proof applies to the stated paired occurrences. It does not
supply a reduction of arbitrary Exact Matching to this model or
a general polynomial algorithm for it.

## Verification

Run `python torickernel.py` with slotforest.py and slotpivot.py
available. The reference test expands signed minors independently
over the integers. It covers a cancelling rectangle, the doubled
triangle and 1,500 seeded rectangular examples including missing
addresses and sums. The promise algorithm is checked where the
promise holds by direct deletion tests. A small internal network
also checks the rank offset. The general search enumerates subsets
of columns and pairs. These are finite checks, not formal proofs.
