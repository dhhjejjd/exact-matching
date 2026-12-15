# Disjoint four-cycles already encode the entire observed inverse

Consider [starweb](starweb.md) in the following very restricted
case. The pins induce a complete graph minus vertex-disjoint
four-cycles covering the pins. Every pin has just **one** neighbor
in the interior. All entries of the Schur matrix above the diagonal
are supported. Every local dependence has size two. Over the
field of interior weights each cycle has a single cross-product
equation. Which equations survive when those weights vary?

**Theorem.** Finding a dominant raw slice of the observed inverse
on this class is equivalent, under deterministic parameterized
reductions, to the same problem on arbitrary graphs with a perfect
matching. From t original pins one needs at most 4 binom(t,2)
new pins. The reduction preserves the exact codimension in
the supported coordinates. Thus a parameterized solution for
this class would suffice for the maximum-cost parameter in
Exact Matching via [zerowire](zerowire.md).

This is a reduction, not a lower bound on algorithms. We work
with independent edge variables over an odd prime field, image
closures over its algebraic closure, and keep the large-prime
convention of zerowire for slice algorithms. The geometric
argument also works in characteristic zero.

## 1. A common normalization

Let C be the ordinary generic skew Tutte matrix, R=C⁻¹, and
H=R[T,T] on the old pins T. Select any m nonzero coordinates
H_ij in fixed orientations. For the theorem take all supported
coordinates. They are detected by a perfect matching after
deleting the pair. The empty case just needs a unit matching.
Distinguish the selected coordinate projection from the full
observed block when fewer entries are used.

Choose a perfect matching with mate map μ. Add just four
vertices L,R₀,a,b to the interior. In this order after the old
vertices take the oriented weights

    old → L : y supported on μ(T),
    L → R₀ : ℓ,      R₀ → a : p,      R₀ → b : q,      a → b : c.

Write U for the inverse of the new interior and u=R y. Solving
the four extra rows gives

    U[old,old] = R,
    U_ia = −q u_i/(ℓc),     U_ib = p u_i/(ℓc),     U_ab = −1/c.

The determinant of the interior is det C times ℓ²c². The values
u_T are free over the old field: R[T,μ(T)] is nonsingular by
specialization to the matching. The common normalization is
essential since independent unrelated scalings on the two
ends of each selected entry could erase the equations.

## 2. A cycle per selected coordinate

For ij introduce four fresh pins 1,2,3,4 in this block, with
private couplings from interior vertices i,j,a,b respectively.
Use every direct edge on the new pins except the four edges
12,23,34,14 in each block. Let K be the Schur matrix on
all new pins. Both the interior and the whole graph have
perfect matchings: inside each pin block the two diagonals
are present. The new observed inverse is K⁻¹.

On a missing direct pair the Schur entry is the corresponding
U entry times both coupling weights, in block order. Hence

    ρ_ij = K12 K34 / (K23 K14) = λ H_ij/(u_i u_j),
    λ = c ℓ²/(p q).                                            (1)

The tuple of ratios has exactly the original selected image
closure. The right side is the selected inverse after a
diagonal congruence of C and common scaling. Conversely take
u_T all ones and the four displayed scalar weights all one.

On the nonzero chart replace K12 by ρ in every block. Given
the interior, the other three cycle entries vary freely on
a torus: their edges form a tree and one solves for the
coupling weights along it. Every direct entry is independently
free by translation. Thus in these coordinates the joint
closure on the chart is the old ratio image on its nonzero
chart, times a torus of dimension 3m and an affine space of
dimension binom(4m,2)−4m. Intersecting with det K nonzero
does not change dimension. The new inverse itself has
full support. For one block use the complementary pair
entries of K. For multiple blocks, deleting two pins
in different blocks leaves three in each, which can be
matched across. If both deletions hit the same block,
match its remaining two across to a second block leaving
a direct diagonal there. Use the direct diagonals in
all untouched blocks. The resulting monomials on direct
entries cannot cancel. This proves the codimension claim.
The pair of cycle entries at each pin has coefficient rank
one over the other weights, while all direct entries have
private variables. These are exactly the four-cycle candidates
of starweb, and all their conditional equations hold.

## 3. Recovering an actual raw restriction

A raw slice leaves a bounded number of original edge variables
free and fixes all others to prime-field constants. Before the
construction, prune the stars of active old pins one after
another by [hinge, Section 5](hinge.md#5-changing-a-whole-star).
Keep the original labels, with no contractions. A pin is active
here if incident to some selected coordinate. Its observed
row is nonzero throughout because each pruning preserves the
whole image. Its degree after pruning is at most t−1. One
can choose the matching for Section 1 after this step.

Given a dominant raw slice of the new observed inverse,
retain in the old graph

* every free old edge from that slice, and
* all edges of the pruned graph touching an active old pin.

Set all other old weights as on the given slice, with pruned
edges zero. This adds at most t(t−1) free edges. To check
dominance, invert the new observation and form (1). The open
conditions needed are met by dominance. In particular
invertibility of the observed inverse forces the interior
invertible by Jacobi. Nonzero cycle entries then imply
p,q and all required u_i are nonzero.

Over the algebraic closure replace C by D C D, with
D_i=u_i/√λ on the active pins and one elsewhere. Its selected
inverse is exactly (1), and only retained variables are
changed. The restriction therefore contains a dense set
of the desired values and remains generically invertible.
The square root occurs only in the proof. No extension
constants are needed in the output. Conversely the new
problem is itself an instance of the general problem.

## 4. Exponential degree despite quadratic conditional equations

Take the doubling family of
[longrelation, Sections 1–2](longrelation.md#2-doubling-the-exponents).
Select only the m=12n coordinates on its colored cycles.
Their single primitive binomial relation has degree

    d = 8(2ⁿ−1).

Write z_e for its signed exponents, all nonzero. Substituting
(1) and clearing the separate denominators gives a binomial
G(K) of degree 4d. In each block the two terms use opposite
pairs of cycle edges to the power |z_e|. No variable is shared
between the terms. The ideal on the nonzero chart is generated
by this polynomial by Section 2. Saturating by the cycle
variables changes nothing by coprimality, so G generates
the entire ideal in K. Every pin has degree |z_e| there.

In the actual new observed inverse Z=K⁻¹ the irreducible
degree is exactly

    4d (2m−1).

Indeed replace each K_ij by its signed complementary
Pfaffian cofactor in Z, leaving the common denominator
Pf Z cleared. The resulting homogeneous polynomial generates
the ideal after inverting Pf Z. There is no factor Pf Z.
At corank two the cofactor matrix ranges up to scale over
decomposable alternating forms: start with one zero pair
and standard nonzero pairs, then change basis. Distinct
pair determinants on two generic vectors are nonassociate
irreducibles, so the two products do not cancel there.
The saturation argument of [brickdegree](brickdegree.md)
now applies. At every pin the resulting degree is
4d−|z_e|, which is positive. Every proper pin projection
is therefore full, and all square submatrices have generic
alternating rank since the degree exceeds 4m.

In particular an algorithm that simply freezes all interior
weights and treats the many individual cross equations as
absolute can miss almost every available ratio dimension.

[cyclelift.py](cyclelift.py) checks the block formulas,
including inversion and the four-cycle candidates. See
[poleflag](poleflag.md) for a positive algorithm using the
factor exponents of joint ratios. Neither note gives a
general polynomial-time algorithm for Exact Matching or a
proof-assistant formalization.
