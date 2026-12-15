# Certificates for the static rank of arbitrary mixed blocks

Let A(z) be the generic skew Tutte matrix of a simple graph G on N
vertices with a perfect matching, scaling the independent variables
of red edges by z. Let K be the rational function field in the edge
variables over the rationals. For arbitrary vertex sets X,Y put

    B = A(z)^{-1},      r = rank over K(z) of B[X,Y].

We seek h, the rank over **K** of its rows viewed as rational vector
functions. This is exactly the horizontal coefficient rank in
[pencil.md](pencil.md), by clearing the common Pfaffian denominator.
It measures constant row relations, unlike [Hankel rank](hankel.md).

**Result.** There are deterministic polynomial algorithms giving
independent rows and upper bounds for h. They use weighted even
factors and ordinary matching. A coincident pair gives an exact
row basis. In particular they settle the two projections separated
in [axes.md §3](axes.md) and the alternating-cycle family of
[hankel.md](hankel.md), without requiring deletion eligibility.
There is no guarantee of coincidence in general.

## Chart and optimization

Choose an invertible r by r minor on rows I and columns J. This uses
[ordinary mixed minor tests](slotpivot.md), by extending one row
and one column at a time. Stop with h=0 if r=0. Retaining J
preserves every constant row relation because it spans the columns
over K(z). Right multiplication by B[I,J]^{-1} preserves them too.
The resulting matrix L has identity rows I. Write

    M(U) = det A(z)[V minus J, V minus U]       (|U|=r).

By Jacobi and Cramer, for outside rows S and equally many pivot
indices D in I,

    det L[S,D] = ± M((I minus D) union S) / M(I).             (1)

Signs only reflect ordering. The same ratios give all maximal minors
of L, using the identity rows.

The minimum and maximum z-degrees of M(U) are the extreme red
arc counts in even factors of the bidirected graph using exactly
tails V minus J and heads V minus U. An even factor has in- and
outdegrees at most one and no odd directed cycle. As proved in
[pencil.md §3](pencil.md), the undirected edge multiset fixes the
path orientations. Odd cycles cancel by reversal and even cycles
reinforce. Different multisets give different edge monomials.
This argument also works for any auxiliary integer edge cost
and for the empty determinant. Infeasibility means zero.

We may vary U within X by requiring all heads outside X, and
force omissions by removing incoming arcs. Delete all arcs out
of J. Pay a bonus for each required incidence covered, larger
than twice N times the largest absolute residual arc cost.
A shortfall detects infeasibility. Any added head charges sum
equally on a cycle and its reverse. Thus all optimizations are
odd-cycle symmetric and admit the
[weighted even-factor algorithm of Takazawa](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf).
Weights have polynomial bit length. If a nonnegative objective
on arcs is needed, increase the required-tail bonus, since all
remaining tails are required.

## Two upper bounds

Let a,b be the extreme degrees across all nonzero M(U) for U
contained in X. Then

    h <= r + b - a.                                         (2)

Indeed the moving column space has polynomial Plücker coordinates
±M(U) divided by z^a of degree at most b-a. Its constant span
(the smallest K-space containing the generic plane after scalar
extension) has dimension h by annihilators. Here is the elementary
degree argument. If h>r, some regular K-fiber contains a K-line
not contained in the generic plane. Otherwise all regular fibers
coincide with the generic plane, forcing h=r. There are infinitely
many regular specializations since K is infinite. Project away
that line. Generic rank stays r and the constant span loses one
dimension, since the regular fiber lies in that span. Applying
the exterior power of the projection to the polynomial coordinates
gives a nonzero vector vanishing at the chosen parameter. Divide
by its linear factor. Each step thus costs at least one degree,
proving (2).

For a second bound, let P be the integer interval of degrees
between the extrema of M(I), and Q(x,i) the corresponding interval
for replacing i by x, empty if impossible. Build a bipartite graph
from outside rows x to slots (i,d). When Q(x,i) is nonempty allow

    d in (P union Q(x,i)) minus {min P}.

Then h is at most r plus the maximum matching size. To see this,
subtract the constant values L[x,:](1) using the identity rows.
Evaluation at 1 is legal by independence of edge variables. The
remaining rows vanish at 1, so their span intersects the pivot
span trivially. Multiply them by M(I), preserving rank. In each
column the coefficients sum to zero, so one degree in P can be
dropped. The resulting coefficient matrix is supported on the
stated graph. A nonzero minor needs a matching. We use only this
direction, since cancellations could invalidate the converse.

**Isotropic improvement.** When B[J,J]=0 we can replace every
M(U) above by the Pfaffian after deleting J and U, taking zero
when they intersect. Indeed the Pfaffian on the concatenated
indices J,U of B equals the mixed determinant up to sign since
all J indices must pair across. Apply Pfaffian complementation
as in [ratios.md](ratios.md). This cancels a common full Pfaffian.
The zero-block test uses pair deletions. To optimize over U,
delete J and add r independent dummy vertices with blue edges
to X minus J. Their matched neighbors are precisely U. Use
ordinary weighted perfect matching. This covers every r=1 chart.

## Two lower certificates

**Leading rows.** Shift column i of L by multiplying by z^p_i
for arbitrary integers p_i. Group nonzero rows according to
the minimum order j of their entries at zero. Orders follow
from (1) for single replacements. Choose independent leading
vectors within each group, keeping all pivot rows first. Their
union is independent over K by inspecting the lowest order in
a proposed constant relation.

Here are the details of the test within group j. Pivot rows there
use columns F={i : p_i=j}. For outside rows S in this group their
leading vectors extend those pivots independently exactly when

    min_D [ord M((I minus D) union S) + sum_{i in D} p_i]
        = ord M(I) + j |S|,

where D ranges over |S| pivots outside F. Indeed each determinant
has order at least j|S| after normalization, with equality precisely
for a nonzero leading minor. To optimize, allow omitted heads only
in I union S, force omissions S union F and charge p_i on used
heads in I. Those used heads are exactly D. This gives a greedy
basis test with no enumeration of D.

**Independent edge perturbation.** Keep z free and substitute
x_e times u^(3^k) for the edge variable x_e of index k starting
at zero. This embeds K into K(u), and coefficient rank is preserved
by substitution and field extension. In every nonzero M the
lowest u-order selects a unique undirected multiset, since edge
multiplicities are at most two. Its leading coefficient is a
nonzero element of K times z to the selected red count. Extract
that count by minimizing (N+1) times the auxiliary cost plus red
count and subtracting (N+1) times the optimum auxiliary cost.
The large powers are encoded as integers, never expanded.

For each outside row take its unique least u-order entry i
in L, ignoring zero rows. Different replacement sets cannot
tie without extra shifts, since the multiset degrees minus the
fixed tail indicators determine the head set. Optional column
shifts by powers of u are allowed if tied rows are skipped.
Label the row by (i, delta), where delta is the selected red
count in the numerator minus that in the denominator. Pivot i
has label (i,0). Keep one row per distinct label. These rows are
independent over K: after rescaling by their own u-orders they
specialize to distinct coordinate monomials in z up to nonzero
constants. Equivalently clear the common denominator first and
use a nonzero leading coefficient minor. This is one simultaneous
perturbation, not a separate edge order for each row.

## Checks and limits

On the alternating 2n-cycle take one input and its two neighbors
as rows. The deletion Pfaffians have degrees 0 and n-1 and each
is a single monomial. The leading test and slot bound give 2 even
though the minimum scalar Hankel rank is n.

For the six-vertex pair in axes.md take X={0,3,4,5}, Y={0}.
The isotropic width bounds are 2 and 3. The unshifted red leading
test keeps only rows 3,4 in both. Ordering edges lexicographically
by endpoints, the auxiliary test keeps 3,5 in the first and
3,4,5 in the second. Thus the certificates close both gaps.

These tests can still miss common factors. For example take an
all-blue complete graph on four vertices and, disjointly, an
alternating four-cycle. Use a singleton input and the other three
rows in the complete component. Every nonzero deletion Pfaffian
is a scalar times the same cycle Pfaffian. The true h is one,
while both displayed upper bounds (even after the isotropic
improvement) give three. Removing irrelevant components fixes
this example. No general exact algorithm follows.

[plucker.py](plucker.py) tests the bounds and returned row sets
against independent signed deletion Pfaffians in [pencil.py](pencil.py).
It uses small integer vertex labels starting at zero. Its practical
cutting-plane solver checks rational certificates and may fail
on large numerical inputs. It does not implement the theoretical
polynomial runtime. These are finite checks, not formal verification.
General deterministic polynomial-time Exact Matching remains open here.
