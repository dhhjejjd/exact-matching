# A rectangle lower bound for positive Pfaffian filters

A **strict filter** on a set of perfect matchings is a real linear
combination of signed Pfaffian term signs which is positive on each
matching in the set. Each summand uses one fixed signing of the edges.
The coefficients can have either sign, and the resulting positive
values need not agree. A filter for a target slice suffices for the
[positive support test](signhit.md).

We give a lower bound even with this freedom. In particular, for
the complete bipartite graph with n vertices on each side, the usual
Pfaffian number is at least

    binom(2t,t) / 2^t,       t = floor(n/2).

This is Omega(2^(n/2) / sqrt(n)). The same bound holds for the
complete graph on 2n vertices. For comparison, [Pant and Singh,
v3, Theorems 1.3 and 1.4](https://arxiv.org/html/2605.21077v3#S4.SS3)
give (8/3)^floor(n/3) for these two families, up to rounding.
The exponential base here is larger since 2^3 > (8/3)^2.
Their genus-dependent result is a separate statement. We use
two-row restrictions rather than evaluations on signed 3 by 3
blocks. No priority claim is intended.

## A binary code from two rows

Let T_n be the minimum number of terms in a strict filter on all
permutations of n columns. With the two shores ordered consecutively,
each term up to an overall sign is

    f_S(p) = sign(p) product_i S[i,p(i)],      S[i,j] in {+1,-1}.

In particular any representation of the formal permanent as a linear
combination of such signed determinants is a strict filter by comparing
each monomial. Restriction to a spanning bipartite subgraph gives the
claim for complete graphs. T_n is nondecreasing by fixing one assignment.

Suppose there are k terms. Encode column a by the k signs S[1,a] S[2,a],
one per term. **Any two column words have distance at least T_(n-2).**
To see this, fix columns a,b for the first two rows in either order.
For every assignment of the remaining rows sum the two filter values.
The sum is strictly positive. In each term the first two rows factor
out as the determinant of their two-column submatrix, up to an overall
sign depending only on column order. This determinant is nonzero
exactly at word positions where a and b differ. The surviving terms
therefore give a strict filter on all remaining assignments.

Each coordinate separates at most floor(n^2/4) unordered pairs. Hence

    T_n >= ceil( binom(n,2) T_(n-2) / floor(n^2/4) ).

For n=2t the factors are (2j-1)/j for j=1,...,t. Their product
gives the displayed bound using T_0=1. For odd n use monotonicity.

For a slightly stronger integer recurrence take any lower bound d
on T_(n-2). If d is odd, append a parity bit to each word so all
distances become even and at least d+1. Thus with a = d mod 2,

    T_n >= ceil( binom(n,2) (d+a) / floor(n^2/4) ) - a.

One can start at T_3 >= 3. Each term on the six permutations has
sign product -1 since every matrix entry occurs twice. With two
terms the one with larger absolute coefficient would need to be
positive everywhere after scaling, and a tie would require both to
be positive everywhere. Neither is possible.

The unrounded bound also applies to a fixed list of signings meant
to hit every nonempty restriction to disjoint 2 by 2 blocks. Fix
the row pairs and assign the remaining columns to them two at a time.
At each step some column pair leaves at most floor(n^2/4)/binom(n,2)
of the current terms alive, using n for the remaining order. Once
a minor vanishes the corresponding block determinant stays zero.
This argument requires one list valid across the restrictions.

## Consequence for quadratic changes of sign

For a sign formula with h products of affine parity forms, expanding
each factor (-1)^(ab) exactly uses

    (1 + (-1)^a + (-1)^b - (-1)^(a+b)) / 2.

The sum of absolute coefficients in the expansion is at most 2^h.
If the formula agrees with the permutation sign on all permutations,
multiply by that sign and sum over permutations. Each character then
sums to a sign-matrix determinant of absolute value at most n^(n/2)
by Hadamard's inequality. Consequently

    2^h >= n! / n^(n/2).

Thus h is Omega(n log n) on this domain, including after arbitrary
changes that vanish on all the relevant matchings. For a fixed red
target one may color entire rows red to realize this domain. Such
inputs are easy for decision. The next construction avoids making
every matching a target.

## A genuine midpoint slice with bounded cycle length

For any t >= 1 use t copies of a 3 by 3 complete bipartite graph
as an index set. Replace each of their 6t vertices by an alternating
8-cycle with local vertices 0,...,7. Edges starting at even positions
are blue and the others are red. Add only blue links as follows.

* Within a copy, for each left index i and right index j in {0,1,2},
  put a = 1 + ((i+j) mod 3). Link position 2a+1 on the left cycle
  to position 2(4-a)+1 on the right cycle.
* Pair position 0 on each left cycle with position 0 on the right
  cycle of the same index in the next copy, cyclically.

The graph is connected, bipartite (reverse local colors on the
right shore), and subcubic. The red edges form a perfect matching.
Each blue cycle edge meets exactly one link end, so the blue graph
consists entirely of paths on four vertices. The unique all-blue
and all-red matchings have counts 0 and 24t. Every link is used by
some matching below, so every edge is allowed.

Choose one permutation independently per copy. Use all position-zero
links and exactly the odd links of the chosen permutations. Deleting
ports 0 and 2a+1 leaves two even paths with a unique completion
of a red edges. Thus each paired choice contributes four reds and
all 6^t choices give midpoint count 12t. Other midpoint matchings
are immaterial.

On these choices, every signed Pfaffian term factors, up to a
constant, as a product of t signed permutation terms. To verify this,
first remove the fixed position-zero pairs, which changes the sign
by a constant. Order the remaining seven-vertex blocks by copy and
shore. Within each block move its one odd-link endpoint to the front.
The sign of that move and the signs of the three internal pairs
depend only on the selected incidence. Moving an endpoint past the
six internal vertices of another block has even parity. The remaining
endpoint pairing contributes the permutation signs, up to fixed
ordering signs. The local factors can be absorbed into the entries
of the sign matrices.

For each copy choose two distinct permutations uniformly as an
unordered pair. A signed permutation term has an odd number of
negative entries among its six values. At least five of the fifteen
pairs have opposite signs, so its sum on a random pair survives
with probability at most 2/3. Summing a global term over the product
of the chosen pairs factors into the local sums. For fewer than
(3/2)^t terms the expected number surviving is below one. Some
product kills all terms, contradicting strict positivity there.
Hence the strict-filter size is exponential even on this midpoint
family. The same restriction in the Hadamard argument gives
2^h >= (6/4)^t, since a 3 by 3 sign determinant is divisible by
four and has magnitude at most 3^(3/2).

In fact h >= t here. On the lifted product of permutations every
edge indicator is constant or depends on just one local permutation.
Each variable edge is selected according to the choice of a single
incidence at one index (or a subset of the three possible incidences).
Consequently these indicators are affine functions of the local
permutation matrices over F2. Pull back the quadratic formula. Its
polar form has rank at most 2h. The spaces spanned by differences of
permutations in distinct copies are mutually orthogonal for this
form: take the mixed second difference on any two local changes,
using the sign factorization. On each local difference space the
form has rank at least two. Otherwise the formula would be affine
on the local affine span, impossible since the six permutation
matrices XOR to zero but the six local sign bits sum to one modulo
two. Adding the ranks on this direct sum gives the claim.

## Scope and verification

These bounds concern pointwise strict filters and exact sign formulas.
A decision procedure that permits cancellations and only needs a
nonzero total on a given instance need not supply either. In particular
this is not a lower bound for general Exact Matching.

[rectangle.py](rectangle.py) tests the two-row identity on normalized
sign matrices through order four, the coordinate cut bound through
order thirteen, and the midpoint construction for t=1,...,4. It checks
all listed permutation choices using actual pairing signs for four
sampled edge orientations per graph. The code also evaluates the
rounded recurrence. These are finite checks, not formal verification.
