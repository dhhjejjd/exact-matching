# A lattice identity for matching fibers in arbitrary dimension

Fix a general graph with perfect matching polytope P. Let Z be an
affine map to h coordinates, integral at the matchings. Suppose
the matrix of its changes on single alternating cycle flips is
totally unimodular (TU). The number h is unrestricted. The input
map is rational, and the TU property is a promise.

For a prescribed integer vector t in Z(P), let F be the inverse
face of the smallest face of Z(P) containing t. For a family of
matchings write L for the integer lattice of differences of its
incidence vectors. Subscripts F and t refer to the matchings on
that face and in the fiber Z=t. Use Z' for the linear part.

**Lattice theorem.**

    L_t = L_F intersect ker Z'.

In addition, an extra integral affine statistic s can be prescribed
exactly in deterministic polynomial time for fixed D if its change
on each minimal zero-sum group of disjoint flips is bounded by D.
Individual changes of s need not be bounded. For D=2 we obtain an
exact face lattice test. These statements use ordinary matching
optimization and linear programming, without an integer programming
runtime assumption.

## Regrouping the original flips

Every prefix of the Z rows still has TU changes. By the
[integral fiber argument](tufiber.md), fixing any prefix to its
target on F gives an integral section. This holds also on subfaces.

Take two matchings of one such section. Their disjoint difference
cycles may be flipped independently within F: the cube lies on F
since its opposite corners do. Group the cycles into minimal
nonempty sets summing to zero in the fixed rows. For a group C
of size l the prefix columns have rank l-1 and their unique
dependence up to scale is the all-ones vector. Indeed choose a
minimal support nonnegative dependence within the remaining
columns, which exists since their sum vanishes. Its nullspace on
that support is one-dimensional, as otherwise a perturbation could
zero a coefficient while retaining nonnegativity. Its signed
maximal minors on l-1 independent rows are all ±1 in magnitude
and have common sign after cofactor signs. Thus the dependence
can be taken to be all ones. Remove this group and repeat.
This also proves the assertion for any minimal zero-sum group.
A single zero column is allowed. One can find groups in polynomial
time by LP with nonnegative coefficients summing to one, shrinking
support greedily.

Expanding a minor with the next row appended shows that the
next-coordinate change of each group is 0 or ±1. At **each**
prefix start over from the original flips of the pair under
consideration. No TU claim about a matrix of previously grouped
moves is needed.

## Propagation and the lattice

Suppose an integer linear statistic f on incidence vectors is
constant modulo q on the fiber, for any q >= 2. We show that on F

    f(M) = c + sum_j b_j Z_j(M)  (mod q)

for integers c and b_j. Remove the fixed coordinates in reverse
order. At one step the statistic, corrected by previously removed
rows, is constant c on the row r=t_j inside the preceding section.

If r is constant there, continue. Otherwise matchings exist strictly
on both sides. Indeed the fiber contains a point in the relative
interior of F since t is in the relative interior of its image
(the standard relative-interior property of linear maps). This
point stays relatively interior in each section, and each section
is integral. Unit group changes give matchings at t_j±1.

Join any upper matching to any lower matching by the groups above.
Orient the group cube from its minimum row corner. Some groups
raise r by one and the others do not change r. The prescribed row
is an internal cardinality layer of the raising groups. Constancy
on that layer makes all inactive changes of the corrected statistic
zero modulo q. Swapping one selected group for another makes every
raising change equal modulo q. Thus both endpoints satisfy the same
law c+b(r-t_j). Fix an endpoint at t_j-1 to determine b while
varying all upper endpoints. Then fix one at t_j+1 with that same
slope and vary the lower endpoints. Subtract b r to finish this
step. This proves propagation for any modulus, not only parity.

Now if an integer vector v is outside L_t, Smith normal form gives
an integer linear f annihilating L_t modulo some q but nonzero on v
modulo q. Use a violated invariant factor, or a modulus larger than
the absolute nonzero free coordinate. The formula just proved makes
f vanish modulo q on L_F intersect ker Z'. This proves the hard
inclusion. The other inclusion is immediate.

## One additional statistic

Assume s is integral on matchings. Apply the grouping to all h
rows. A sufficient condition for the bound D is that all minors
using the extra s row and any subset of Z rows on the original
flip columns have magnitude at most D, by the same expansion.
For full row rank h of the Z changes it suffices to bound the
(h+1)-row determinants: extend l-1 independent group columns to
a basis of Z changes and sum the group into its remaining column.
Expansion there gives the group change times a determinant ±1.

For D=2, a pair (t,k) is attainable exactly if it belongs to the
projected polytope (Z,s)(P) and to the affine integer lattice
generated by (Z,s) of the matchings on F. Indeed the range in the
fiber has attained endpoints by integrality. Between these endpoints
the independent group changes have sizes at most two. If they
include a unit, their subset sums fill the interval after reversing
negative choices. Otherwise they fill the endpoint parity. If the
fiber also has a witness of the other parity, compare it to each
endpoint to fill the entire interval. The lattice identity says
precisely that the differences of last coordinates predicted at
fixed t by the face lattice are generated by actual differences
in that fiber. This proves sufficiency, including singleton ranges.
See [biparity.md](biparity.md) for the two-dimensional case.

## Direct recovery for fixed D

Optimization on the prescribed fiber, also with forced edges, is
polynomial by the integral section property and standard perfect
matching separation (nonnegativity, degrees and odd cuts). Optimize
to a vertex, breaking ties lexicographically. Reject an empty section.
Let A,B be minimum and maximum for s there, of values a,b.

Within distance u of either end all attainable values are found
by enumerating at most 2u additional pinned edges and optimizing.
For example retain a witness Y above the current minimum. The
optimal face in the pinned section has a defining inequality
tight there but slack at Y. All non-equality constraints come
from the original matching description. Pin one witness edge
at a tight zero or two crossing witness edges at a tight odd cut.
The minimum rises by at least one, without exceeding s(Y).
This transfers the endpoint argument of
[El Maalouly et al., Theorem 9](https://arxiv.org/abs/2506.22619).

Use the LCM descent of the
[bounded-change note](https://github.com/fermionoid/deterministic-exact-matching/blob/f4415710f37af6d8bd70701f72655bafcb6008f6/research/bounded-change.md)
as in [bypass.md](bypass.md). Put

    L = lcm(1,...,D),   H = sum_{i=1}^D (L-i).

Reject k outside [a,b]. If k-a+L <= H use lower endpoint search.
Otherwise use upper endpoint search with u=(L-1)D. If k occurs,
the largest attainable value congruent to k modulo L lies within
u of b. To see this take such a maximizer closest to B in edge
distance. If there are L or more groups towards B, two prefix
sums agree modulo L. Switching the intervening groups improves
the objective or the tie break, impossible.

Take any returned M of value at least k in that residue, releasing
all pins. From A to M the independent groups have gains in [0,D].
While the total exceeds k-a it is at least k-a+L > H. Some
positive gain i occurs at least L/i times. Undo that many groups,
subtracting L, and repeat on the remaining list. This recovers
the requested witness. The runtime is N^O(1+DL) for input size N,
with no h in the exponent. For D=2 the upper search takes at most
four pins.

[rootrow.py](rootrow.py) checks transfer-ring instances with large
individual charges, arbitrary parity shifts, and exact target
recovery. It also checks the kernel lattice by Hermite normal form
for a cographic K3,3 matrix on nine switches. Run with SymPy and
[faces.py](faces.py). Enumeration replaces the LP and circuit routines in
these finite tests. There is no proof-assistant formalization.
The result requires a specified vector t. Searching over many
possible vectors encoding a scalar red count, or dispensing with
TU on the base rows, remains a separate problem.
