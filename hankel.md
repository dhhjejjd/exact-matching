# Mixed Hankel ranks and a change of denominator

Use the notation and hypotheses of [pencil.md](pencil.md). In particular
G is simple on N=2n vertices, has a perfect matching, and each edge
has its own independent variable over the rationals. Work over their
function field K. Put A=A0+A1 (blue plus red), T=A^{-1}A1,
L=tA-A1 and J=Pf(L)L^{-1}. Coordinate columns are denoted by E.
For arbitrary vertex sets X,Y consider

    H = L^{-1}[X,Y],    H_a = J[X,Y] / (t^a (t-1)^(n-a)),   0 <= a <= n.

For a strictly proper matrix F write F=sum_{i>=0} F_i t^(-1-i)
at infinity and d(F)=rank over K of the block Hankel matrix
(F_{i+j})_{i,j>=0}.

**Theorem.** All these d values are deterministically computable
in polynomial time, with no restriction on the deleted rows.
For the horizontal coefficient rank h of D(z)[X,Y] from pencil.md,

    h(X,Y) <= min(d(H), d(H_0), ..., d(H_n)).

Changing denominator matters. On the two colorings in
[axes.md §3](axes.md), even the entire table of d(H) over all X,Y
is identical, but the minimum above detects the displayed separation.

## What the ranks measure

All matrices here are strictly proper since J has degree at most n-1.
The first block row alone has rank h in every case. Indeed, its
constant left annihilators are exactly those annihilating the rational
matrix identically. Scalar factors do not affect these relations,
and J=t^(n-1) D(1-1/t) is an invertible change of polynomial basis.
This proves the upper bound.

Write W_S for the span of T^i A^{-1} E_S for i>=0. The blocks
of H at infinity are E_X^T T^i A^{-1} E_Y. Since T^T A=A T,
d(H) is the rank of the A-pairing of W_X with W_Y (the matrix
in the indicated generators is minus the Hankel matrix). Thus

    d(H) - (dim W_X - |X|) <= h(X,Y) <= d(H).

Indeed passing to the first block row drops at most that many
independent left generators. The dimension is h(V,X), computed
in pencil.md. Equality h=d follows when the initial left
generators already span W_X.

## Pole calculation

For any such F, take a common denominator g. The image of
K[t]^Y under multiplication by F modulo polynomial outputs has
K-dimension d(F). Taking the negative Laurent coefficients
embeds this quotient of rational outputs into sequences, and
the images of monomial inputs are exactly the Hankel columns.
Smith reduction of gF over K[t] preserves the dimension because
unimodular changes preserve polynomial inputs and outputs. A
nonzero diagonal entry b contributes deg(g/gcd(g,b)), by the
kernel of multiplication by b/g modulo polynomials.

Consequently sum over irreducible primes P the degree of P times
the largest pole order of any square minor of F, including the
empty minor. Indeed this maximum is unchanged by unimodular
operations by Cauchy-Binet in both directions. On the diagonal it
is the sum of positive parts of ord_P(g)-ord_P(b).

For c=0,1 let b_c be the minimum number of blue, respectively
red, edges in a perfect matching. This is ord at t=c of Pf(L).
For any integer j define q_c(j) as the minimum of

    number of arcs of color c + j (N - number of arcs)

over even factors of the bidirected G requiring every tail outside
Y and every head outside X. Paths and even cycles including digons
are allowed, with indegree and outdegree each at most one.
Set B_c(j)=2 b_c - q_c(j). Then

    d(H_a) = B_0(b_0-a) + B_1(b_1-(n-a)).

In fact a size k inverse minor with rows I in X and columns Q
in Y is up to sign det L[V-Q,V-I] / det L by Jacobi. The numerator
has valuation equal to minimum color cost among even factors
missing exactly tails Q and heads I, with infinity for infeasibility.
For each undirected edge multiset, paths have forced orientations,
odd cycle reversals cancel and even ones reinforce, as in
[pencil.md §3](pencil.md). Distinct multisets cannot cancel because
the edge variables are independent. Here k is the number of missing
arcs relative to N. Multiplying H by Pf(L) divided by the chosen
denominator adds k times its scalar valuation to the valuation of
each minor. This gives the two stated penalties. No other poles
remain. For H itself the endpoint contributions are B_c(0).
More generally B_c(j) for j>=0 sums the positive parts of the
local pole indices minus j, by the same Smith calculation.
Successive differences recover their positive multiplicities.

Maximize the sum over arcs of j minus color cost plus a bonus
N(|j|+1)+1 for each required incidence covered. The bonus dominates
the entire possible spread in the remaining objective, and a doubled
perfect matching covers all requirements. Cycle reversal preserves
both sums, so [Takazawa's weighted even-factor algorithm](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf)
applies. Only penalties of magnitude at most N are needed.

## Remaining poles of H

Use the component factorization proved in [pencil.md §4](pencil.md).
Each connected component C of perfect-matching-supported edges
with positive spread s_C (maximum minus minimum red count there)
gives one nonendpoint prime of degree s_C. At that prime H has
at most simple poles. The reduction of J is skew of rank two.
Its ij entry is nonzero exactly when G-i-j has a perfect matching
and C disappears as a supported component after deletion. Call
this an exposing pair. Add to B_0(0)+B_1(0) for each such C

* 2 s_C if X and Y each contain an exposing pair,
* s_C otherwise if some exposing pair crosses from X to Y,
* zero otherwise.

Indeed the number of unit pole indices is the rank of J[X,Y]
modulo the prime. Write the reduced J as U S U^T with U having
two columns and S invertible alternating of size two. Both
restrictions of U have rank two exactly in the first case.
Otherwise a nonzero entry detects rank one. This completes the
algorithm using only ordinary matching and weighted even factors.

## Separation and limits

In axes.md both colorings have a red and a blue perfect matching,
and all edges are supported in one connected component. Thus
there is just one cubic nonendpoint prime and no endpoint poles.
Exposure is color independent, so all d(H) agree. This concerns
degrees and multiplicities, not equality of the prime polynomials.

Take X={0,3,4,5}, Y={0}. In the first coloring D[X,Y] has degree
one, so J[X,Y] is divisible by t and H_n has only two possible
nonzero Laurent blocks. With one input this gives d(H_n)<=2.
The static ranks proved in axes.md are 2 and 3, respectively,
and d(H)=3 in both cases. Hence the minima are exactly 2 and 3.

The gap can grow linearly. On a 2n-cycle (n>=3) with alternating
colors take Y a singleton and X its two neighbors. The two
deletion Pfaffians are monomials of degrees zero and n-1 in z.
Thus h=2, but d(H)=n by the single degree-n component and
d(H_a)=n for every a since J has entries proportional to t^(n-1)
and (t-1)^(n-1) with no common endpoint zero. In fact any
scalar rescaling making this column strictly proper has Hankel
rank at least n. In reduced form the multiplier of J must have
denominator degree at least n, and no prime cancels in both rows.
Missing intermediate degrees are invisible to this minimization.

[hankel.py](hankel.py) compares the formula to signed complementary
determinants and polynomial gcds, including both signs of the
penalty. It uses the rationally checked cutting-plane routine
in [pencil.py](pencil.py), not a polynomial runtime implementation
of Takazawa's algorithm. These are finite checks, not formalization.
Neither arbitrary static rank nor deterministic polynomial-time
Exact Matching is settled here.
