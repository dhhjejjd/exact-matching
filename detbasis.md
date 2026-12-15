# Deterministic bases for deletion coefficients

Let G be a simple red-blue graph on N=2n vertices admitting a perfect
matching. Mark the red entries of its generic alternating Tutte matrix
by z, writing A(z)=A₀+zA₁, A=A(1). For X,Y arbitrary sets of vertices
take the coefficient matrices of

    D(z)[X,Y] = Pf(A(z)) A(z)⁻¹[X,Y]

side by side. Their joint row rank h(X,Y) is taken over K, the
rational function field over Q in the independent edge variables.
A vertex is eligible for Y if its edges into V minus Y use at most
one color.

**Theorem.** For any polynomial list of queries in which each
U=V minus X has at most one ineligible vertex, one can deterministically
find a **single** assignment of the edge variables in a prime field
that realizes all their generic ranks, in polynomial time. Thus one
can return actual generic row bases. This replaces the Las Vegas
step of [pencil §5](pencil.md#5-extracting-representatives-and-implementation-limits)
and includes the extra omission of [axes](axes.md).

**One forbidden name.** If S consists of eligible vertices and
X=V minus S, a deterministic set of at most 2h(X,Y) names in X
suffices to preserve all attainable red counts after deleting any
odd subset of Y and one more name from X, even if one name in X is
forbidden as the extra deletion. The set is chosen before the odd
subset or the forbidden name is known.

The distinction between finding a basis and testing a prescribed
exchange matters: [gaprank](gaprank.md) reduces general Exact
Matching to the latter, with just one input column.

## 1. Realizing one eligible query

First let every member of U be eligible. We use the proof of
[pencil](pencil.md), now keeping track of scalars. In that proof
h(X,Y)=N−|U|−deg g, where g is the gcd of maximal minors of

    [ L(t) | E_Y | A E_U ],       L(t)=tA−A₁,

and E denotes coordinate columns. The module calculation works
also after specialization with Pf(A) nonzero. After eliminating the
unit columns, take rows V minus Y of L and divide each column u
in U by t−λ_u, where λ_u is its common color bit on those rows.
A zero column stays zero.

### Two endpoint tests

For c=0,1 take an optimal even factor in the digraph of
[pencil §1](pencil.md#1-the-formula), covering every tail outside Y
and charging arcs of color c unless their head lies in U.
Eligibility makes the discounts invariant under cycle reversal,
so the weighted odd-cycle-symmetric algorithm of
[Takazawa (2005)](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf)
applies. Replace every longer even cycle by digons on a cheaper
alternating side. The covered heads are unchanged and the total
discount is fixed on them, so optimality persists.

Take the determinant on the resulting head set in the reduced
matrix. Retain the coefficient of (t−c) to the power of the optimum
charge. This polynomial has individual edge degree at most two.
To witness nonvanishing give the chosen edges value one and all
others zero. On each directed path the orientations are forced
by its ends, and each isolated digon has only one permutation.
Equivalently the row-column bipartite graph on these forest edges
has no alternating cycle. The coefficient is ±1. Lower coefficients
of every maximal minor vanish identically by the signed expansion
in pencil §3, hence remain zero in every characteristic under
consideration. These two tests therefore keep both endpoint orders.

### Other roots

Use [rootsafe](rootsafe.md) on G and every matchable G−i−j with
at least one of i,j in Y. Keep the endpoint, simplicity and pairwise
separation tests for the distinct supported factors, as well as
nonzero scalar tests. Add Pf(A) nonzero, witnessed by a unit perfect
matching. Merge with the preceding endpoint tests by the coordinate
rule of [poleflag](poleflag.md): each test initially has its own
good point. Make the points agree in one coordinate at a time.
The sum of individual degrees bounds the number of forbidden values
at every step. For rootsafe one can start the whole group at its
common good point. All degrees, interpolation lengths and numbers
of tests are polynomial. Choose an odd prime larger than all grid
and characteristic bounds, increasing it for the later merges too.

Over the algebraic closure the map z=(t−1)/t carries nonzero finite
roots other than z=1 to the nonendpoint roots. Pf(A) excludes z=1
for the full graph. Each supported component C of G of spread s
therefore contributes s distinct simple Pfaffian roots, disjoint
from those of other components. At each such root the two nonunit
Smith factors of L both have order one: the determinant has order
two and alternating matrices have even rank. The reduced cofactor
matrix Pf(L)L⁻¹ has rank two. Its entries meeting Y vanish precisely
for the same pairs as in the generic calculation at C: an impossible
deletion gives zero, and a possible deletion vanishes exactly when
the same supported factor C survives. This uses separation for the
deletion graphs as well as for G.

The columns A E_U are redundant locally modulo L and E_Y since
t−λ_u is a unit. The length removed by E_Y is the rank of the
cofactor columns on Y. It is two if the Y by Y block is nonzero,
one if only the full columns are nonzero, and zero otherwise, by
the rank-two alternating form. Thus the local length at each root
agrees with the generic length for C. Summing over the s roots
and adding the two endpoint orders preserves deg g. There are no
other primes since g divides det L. This proves the eligible case.

## 2. Realizing closures and the additional row

Write T=A⁻¹A₁. Let f(S) be the dimension of the invariant span
generated by A⁻¹E_Y and E_S under T. Use powers 0 through N−1.
For arbitrary S, [axes §1](axes.md#1-a-single-call-on-a-larger-graph)
realizes f(S) as an eligible rank on a split graph plus |S|.
Apply Section 1 to that graph. A split vertex u has two color
halves and a center. By diagonal congruence scale the halves so
that the two entries in the center column are −1,1 in that order.
Both original spokes are nonzero. This rescaling preserves the
rank since each deletion row and column just picks up nonzero
constant factors.

Now take the resulting old-edge scalars on the original graph.
Order each split triple consecutively as half zero, half one,
center. Its unused half pairs with its center. The adjacent pair
has sign plus and weight one when half zero is used externally.
When half one is used, the pair skips one position and the sign
cancels its weight −1. Hence the full Pfaffian contracts to the
original one, including for vertices of Y. In particular Pf(A)
is nonzero. The elimination of axes §1 now uses row multipliers
(1,1) at every surviving split pair, with the same old-edge scalars
in both orientations. Thus its identity holds numerically and
gives a point realizing f(S) in the original variables.

These points can be merged. At each point a full-rank witness minor
of the Krylov columns is nonzero. Multiplying columns by appropriate
powers of det A replaces each inverse by its adjugate, giving
individual degree at most N³ for any such minor. Include Pf(A)
nonzero. During merging simply require the computed rank to stay
at least the desired value: a single current witness minor bounds
the bad values. A larger numerical rank is impossible, since all
larger minors vanish as integral polynomial identities after
clearing denominators.

For eligible S the initial span of the full input orbit and E_S
is already invariant. For U=S plus one vertex d the projected rank is

    f(S) + min(1, f(U)−f(S)) − |U|.

Indeed e_d is already in the invariant space exactly when its
whole orbit is. This proof also holds at our common point for
the two closures. If the generic increase is zero it suffices
to realize f(S), by the numerical upper bound on f(U).
Finally merge all the query witnesses, allowing different Y,
using their projected Krylov minors or directly the deletion
coefficient minors. Nonvanishing over the prime field certifies
nonvanishing over K. Elimination thus returns actual generic bases,
without claiming to preserve every independent subset.

## 3. One forbidden name

Realize X and all X minus one name simultaneously. Take a numerical
basis B. For each b in B whose deletion does not lower rank, retain
one extra name completing B minus b, found by linear algebra. If
deletion lowers rank, B minus b already spans the remainder. A name
outside B cannot damage B. Thus in all cases the surviving retained
names contain a generic basis of the allowed rows, using at most
2|B| names in total.

For each odd Z contained in Y expand the inverse Pfaffian on (x,Z)
along x and apply the Pfaffian complement identity, as in
[coeffrows](coeffrows.md). Every row relation transfers with the
same z-independent scalars, with repetitions giving zero. At each
count a nonzero signed deletion coefficient therefore survives in
some retained row. Distinct matching monomials certify feasibility
over K. No assumption that every feasible coefficient survives the
numerical substitution is needed.

## 4. Allowing more mixed omissions by recoloring

For a fixed query, edges internal to Y may be recolored freely.
Indeed the column space of A(z)⁻¹[:,Y] over K(z) is the kernel of
A(z)[V minus Y,V]. Only the latter rows matter for constant left
relations after projection. More generally seek integer p_v with
p_x=0 on X and replace each color outside Y by

    w'_{uv} = w_{uv}+p_u+p_v in {0,1}     (at least one end outside Y).

The kernel changes by inverse diagonal scaling with entries z^(−p_v),
which is the identity on X. Thus the generic row dependencies
are unchanged. This also holds numerically when Pf(A) survives,
since the matrix at z=1 is unchanged. Related potential scalings
appear in [motion](motion.md).

Require eligibility after this change at each omitted u except
possibly one chosen exemption. For neighbors v,w outside Y this
imposes p_v−p_w = w_uw−w_uv. It suffices to search |p_v|≤2N.
On the graph ignoring edges internal to Y, absolute values change
by at most one along an edge. In a component meeting X start at a
zero. In a bipartite component disjoint from X shift the two shores
oppositely to make one root zero. In any remaining component an
odd cycle bounds twice the absolute value at one of its vertices
by its length, by alternating the edge sums. All these shifts keep
the edge sums and the eligibility equations.

Encode thresholds p_v≥j with monotonicity and boundary clauses.
For an upper sum bound p_i+p_j≤c forbid p_i≥t and p_j≥c−t+1
together for every t. Lower sums follow by negating the variables.
Encode differences by threshold implications in both directions.
This gives polynomial 2-SAT, trying each exemption if needed.
For example on K₆ let all edges at 0 and the triangle 345 be red
and all others blue. Take Y={3}, U={0,1,2}. Both 1 and 2 were
mixed. Taking p₀=−1 and all others zero makes U eligible. The
retained nonzero deletion rows (4 and 5) are proportional to z
in the original graph, giving rank one.

## Checks and limitations

[detbasis.py](detbasis.py) implements the construction and compares
the projected bases and repairs against symbolic signed deletion
ranks. It also compares threshold feasibility with bounded exhaustive
search on all 64 colorings of K₄ for one query. The small endpoint
backend enumerates paths. It prunes edges while preserving the
optimum, leaving a forest by the cheaper-digon argument. Replace
this backend by weighted even-factor optimization for the polynomial
time guarantee. The code uses a fixed prime with grid checks for
the tests. These finite checks are not proof-assistant verification.
Neither general projected rank nor deterministic polynomial-time
Exact Matching is obtained here.
