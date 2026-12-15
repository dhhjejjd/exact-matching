# A deterministic coefficient-rank formula with all rows

Let G=(V,E) be a simple graph on N=2n vertices with a perfect
matching. Give each edge its own independent variable over the
rationals. Write K for the resulting function field. Split the
generic skew Tutte matrix A into blue and red parts A0,A1 and put

    A(z) = A0 + z A1,       D(z) = Pf(A(z)) A(z)^{-1}.

The entries of D are signed deletion Pfaffians. For X,Y contained
in V, let h(X,Y) be the rank over K of the horizontal concatenation
of all coefficient matrices of D(z)[X,Y].

**Theorem.** For every Y, h(V,Y) is computable deterministically
in polynomial time. More generally the same holds for X=V minus
U if, for each u in U, all edges from u into V minus Y have the
same color (an empty set is allowed). There is no treewidth,
rank increment or diagonal motion assumption.

This computes a number. An exact coefficient row basis can then
be obtained by a Las Vegas algorithm. A deterministic thinning
rule is given below. Neither conclusion provides an arbitrary
mixed-block rank oracle or decides general Exact Matching.

The method uses the reachability matrix of a linear system.
For context on structural controllability of matrix pencils see
[Murota](https://doi.org/10.1137/0325053). Here entries are
shared between skew partners and between pencil coefficients.
We give the reduction explicitly and make no priority claim.

## 1. The formula

Call the connected components of the graph of edges belonging
to some perfect matching the supported components. Compute them
by testing endpoint deletions. For each such component C of G
let s_C be its maximum minus minimum red count over its perfect
matchings. These extrema use ordinary weighted matching.

Say a pair of distinct vertices i,j exposes C if G-i-j has a
perfect matching and C is no longer a supported component of
G-i-j, comparing components by vertex sets. Define p_C as

* 2 if an exposing pair has both members in Y,
* 1 if some exposing pair meets Y but none lies in Y,
* 0 otherwise.

Form the digraph with arcs i to j for every adjacent pair with
i outside Y. An even factor is a vertex-disjoint collection of
directed paths and even directed cycles, including digons.
Require one outgoing arc from every vertex outside Y. For color
c in {0,1}, charge one for an arc of color c and zero otherwise,
waiving the charge if the **head** lies in U. Write d_c for
the minimum total charge. Then

    h(V minus U,Y) = N - |U| - d_0 - d_1 - sum_C (2-p_C) s_C.

A feasible factor exists by directing a perfect matching both
ways and retaining only tails outside Y. To compute d_c maximize
the sum of N+1 minus the charge over a maximum weight even factor.
The bonus prioritizes cardinality. Every cycle is internal to
V minus Y, with all reverse arcs present. On reversal the base
color sum is unchanged, as is the discount: at each head in U
both possible entering edges have the same color by hypothesis.
Thus the weighted digraph is odd-cycle symmetric and we may use
[Takazawa's polynomial weighted even-factor algorithm](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf).
All other tests in the formula require only polynomially many
ordinary matching optimizations.

## 2. From coefficient rank to a polynomial module

Let E_S denote the coordinate columns indexed by S. Write

    L(t) = t A - A1,    T = A^{-1} A1,    F = A^{-1} E_Y.

The full coefficient column space W over K is the span of
T^j F for j>=0. Indeed constant row annihilators of D(z) E_Y
are unaffected by dropping the common nonzero Pfaffian, changing
z to (t-1)/t and dividing by t. The resulting matrix is

    L(t)^{-1} E_Y = (t I - T)^{-1} F.

Its Laurent expansion at infinity has successive coefficients
T^j F. Annihilating all of them is equivalent to annihilating
the rational matrix. This proves the span identity.

The requested rank is dim(W+span E_U) minus |U| by projection.
The enlarged space is T-invariant: choose lambda_u equal to
the common color bit outside Y (arbitrary if empty). Then
A1 e_u - lambda_u A e_u is supported in Y, hence
T e_u - lambda_u e_u belongs to W.

Let g be the monic gcd of all full-row minors of

    [ L(t) | E_Y | A E_U ].

Its degree is N minus the dimension of the enlarged space.
To see this, multiply on the left by A^{-1}. In the quotient
of K[t]^N by the columns of tI-T every polynomial vector has
a unique constant representative, by replacing t v by T v.
Uniqueness follows from the leading term of (tI-T) times any
nonzero polynomial vector. Factoring out the remaining columns
and all their polynomial multiples removes precisely the
T-invariant span of F and E_U. Smith normal form over K[t]
identifies the resulting dimension over K with deg g, since
L has full generic rank.

## 3. The two endpoints

Eliminate the unit columns E_Y and their pivot rows. On rows
R=V minus Y the column L[:,u] for u in U equals
(t-lambda_u) times the added column A[:,u]. Remove this redundant
multiple and use the added column instead. This leaves a matrix
with rows R and columns V obtained from L[R,V] by dividing
those columns by t-lambda_u. Zero columns stay zero. These
operations preserve the maximal-minor ideal.

Expand any square maximal minor. A term chooses one arc at
each tail in R and uses every selected head once. Its edge
monomial remembers the underlying undirected multiset. Path
orientations are forced by the tails and selected heads. Reversing
a cycle of length l leaves the permutation sign unchanged and
multiplies the skew entry product by (-1)^l. The scalar column
divisions are common to all terms of the minor. Thus odd cycles
cancel, even cycles reinforce, and a digon has just one orientation
as an arc set. No other terms share a monomial. In particular
a support permutation alone would not give the valuation.

The surviving terms have orders at t=0 and t=1 equal to their
blue and red charges respectively. Distinct edge monomials
cannot cancel their leading coefficients. Minimizing over head
sets gives ord_0(g)=d_0 and ord_1(g)=d_1, including the empty
row case with determinant one.

## 4. All other factors

The full Pfaffian factors over supported components into distinct
irreducibles in the edge variables, up to sign. As in
[ratios.md](ratios.md), factorization follows by matching support.
Each variable belongs to at most one factor by multiaffinity.
Homogeneity of degree one at every vertex puts its incident
supported variables in the same factor, so connectivity proves
irreducibility. This also applies after deleting a pair.

Localize the polynomial ring in t and the edge variables by
inverting t and t-1. Scaling blue variables by t and red variables
by t-1 is an automorphism there. Thus the component factors
remain distinct primes there. For a component on 2m vertices
of minimum and maximum counts a,b, remove powers t^(m-b)
and (t-1)^a. The remaining factor has degree b-a in t:
the coefficient of degree m before removal is the ordinary
nonzero component Pfaffian and the two endpoint orders are
exact by distinct monomials. On passing to K[t], precisely the
positive-spread factors survive away from the endpoints. Indeed
a remaining prime of positive t-degree with neither endpoint
factor cannot divide a nonzero polynomial in edge variables
alone. Localization therefore neither kills nor identifies
these primes.

Fix a surviving prime P of component C. Work locally at P.
The extra columns A E_U are redundant there modulo E_Y and
L since t-lambda_u is a unit. The determinant of L has order
two at P, being the square of the Pfaffian. Modulo P the
corank is positive and even by skew symmetry, hence exactly
two. The two nonunit Smith factors thus each have order one.
The local cokernel of L is a two-dimensional vector space over
K[t]/(P).

The matrix J=Pf(L)L^{-1} reduced modulo P has rank two by
these same Smith orders. It kills the image of L and induces
an injection of that cokernel. Adjoining E_Y consequently
reduces the local length by rank J[:,Y] modulo P. For a skew
rank-two matrix this rank is two iff J[Y,Y] is nonzero: write
the matrix as u v^T - v u^T up to a scalar, and test the
two-row determinants at indices in Y. Otherwise the rank is
one or zero according as J[:,Y] is nonzero or zero.

By the Pfaffian cofactor identity J_ij before reduction is a
signed Pfaffian on deleting i,j. For i distinct from j it is
nonzero modulo P precisely when that pair exposes C. Indeed
the same localization argument detects exactly the common
supported component factors, with identical vertex sets giving
identical induced matching polynomials. Hence the removed
length is p_C. This prime contributes (2-p_C)s_C to deg g.
No other primes are possible since g divides det L. Together
with Section 3 this proves the formula.

## 5. Extracting representatives and implementation limits

For eligible X use the [sampled row method](coeffrows.md) on
X,Y and accept only when its returned size equals the independently
computed h. The selected rows are generically independent: at
distinct nonzero evaluation points the inverse blocks are
rescaled deletion blocks, and a nonzero specialized minor proves
generic independence. A singular specialization or smaller rank
means retry. With independent samples and the probability bound
there, the expected number of trials is constant. The accepted
rows span, so they preserve every attainable count under the
odd deletion contexts of coeffrows.md. This is zero-error
randomized extraction, not deterministic extraction in general.

Deterministically one may greedily remove eligible rows whenever
the formula shows no rank drop. Each retained eligible row is
then essential in the final set, since deletion of other rows
cannot restore a lost dependency. In particular this gives a
basis if all rows are eligible.

[pencil.py](pencil.py) includes a small memoized path enumeration
for the endpoints. After the paths, each even cycle can be replaced
by digons on its cheaper alternating side: total head discount
is fixed and doubled cheaper base cost is at most the cycle cost.
The faster backend uses the [Kiraly-Makai linear program as stated
by Takazawa, Theorem 2.1](https://www.keisu.t.u-tokyo.ac.jp/data/2005/METR05-17.pdf#page=5).
It reconstructs rational primal and dual values from a numerical
solver, checks constraints and equality of objectives exactly,
and separates odd sets with a Gomory-Hu tree. Give undirected
edges the summed arc values and connect each vertex to a dummy
by its slack to degree two. A set S excluding the dummy has cut
capacity 2|S|-2x(arcs internal to S). Thus an odd cut of capacity
below two violates the LP. It suffices to check odd fundamental
cuts of the tree: root it at the dummy, express a violating set
as the symmetric difference of subtrees at its boundary edges,
and take an odd one. Its fundamental cut capacity is at most
that of the violating cut by the tree property.

Cut generation is not claimed to have Takazawa's worst-case time
bound. Failed rational reconstruction falls back to enumeration.
The code tests 120 small graphs against independent symbolic
Pfaffian coefficient ranks, 40 additional restricted projections,
endpoint charges against path enumeration, cycle pole examples,
and thinning and certified extraction on small cycles. The
proof is not machine formalized.

