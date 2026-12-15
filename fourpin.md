# The 77 images of a four-pin Tutte inverse

Here a pin means one observed **vertex**. We observe all
six entries above the diagonal on four pins. For a graph
with a perfect matching let C be its alternating Tutte
matrix with independent edge variables. Put

    H = (C⁻¹)[T,T],    T = (1,2,3,4).

**Theorem.** On arbitrary graphs the image closure of H
is determined by its support and seven matching tests
below. There are exactly 77 labeled images. Each can be
realized as an additive Schur correction using at most
one auxiliary matched pair. A raw coordinate slice with
as many live edges as the dimension of the image can be
found deterministically in polynomial time.

The field is of sufficiently large odd prime characteristic.
We discuss images over its algebraic closure and construct
slices with prime-field constants. The arguments about
identities work also in characteristic zero.

The purpose is the inverse problem of [zerowire](zerowire.md).
The conclusion concerns generic signed responses.
For the related problem of preserving matchability at
terminals see [Eppstein and Vazirani](https://arxiv.org/abs/1802.00084).
A graph of independently weighted supported entries
alone can give a false answer, as in
[pinforest, Section 6](pinforest.md#6-larger-adhesions-and-a-four-pin-obstruction).
Section 5 below gives the corresponding four-pin tree
composition. The companion [longrelation](longrelation.md)
shows why using all quartets does not resolve the
arbitrary-terminal case.

## 1. The seven tests

Allow either parity of the graph order here, without
requiring a perfect matching. Order the four pins first.
Write p(S) for the Pfaffian after deleting S, and use
the four complementary deletion classes S modulo
S ↔ T minus S of the required parity. Use representatives

    even:  ∅, 12, 13, 14
    odd:   1,  2,  3,  4.

Let P be the four products p(S)p(T minus S) multiplied
in order by the signs +,−,+,−. Their sum is zero by
the four-term Pfaffian identity. For a direct verification
start with a full generic skew matrix and pivot out an
even set of nonterminals, leaving four vertices in the
even case and five in the odd case. Divide by the common
squared pivot Pfaffian. The even identity is the order
four expansion. For one remaining nonterminal x the odd
one is the alternating sum of the entries ix times the
Pfaffians omitting i, zero by expansion. Specialize the
polynomial identity to the given graph afterwards.

Each monomial of P has coefficient vector a nonzero
multiple of a difference of two coordinate units.
Indeed two matchings in a product make a pair of
paths pairing the four pins, together with doubled
edges and alternating even cycles. The two paths can
be switched separately. Up to exchanging the matchings
this gives exactly two deletion classes. For a fixed
class the path colors are fixed after choosing which
matching is first. Each nondoubled cycle gives two
choices with equal product sign, since interchanging
the matching edges on it interchanges the two internal
Pfaffian signs. One may order its vertices first in
both factors to check this. Hence the two coefficients
are nonzero in odd characteristic and are opposite by
the identity.

Make a graph on the four classes, joining the pairs
so obtained. Its incidence space is exactly the span
of the coefficient vectors. It consists of the vectors
whose sum on each component is zero. We can compute
this space and a basis of actual evaluations.

* Each singleton cut is crossed just when both deletion
  graphs of that class have a perfect matching.
* A partition A,B of T into two pairs cuts the classes
  by parity of |S intersect A|. This gives the three
  different balanced cuts, in both parities. Switching
  one path changes the parity exactly if the path
  goes between A and B, in which case both paths do.
  The cut is therefore crossed just when there are
  two vertex-disjoint A-to-B paths with a perfect
  matching on the rest.

The latter is perfect path-matching, with free pairing.
See [Cunningham, Theorems 18 and 20 and the reduction
on pp. 536–537](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22)
and [Babenko, Algorithm 1](https://arxiv.org/pdf/1004.2115#page=4).
There is no test by unsigned determinant support here.

For every successful test take its paths and a matching
of the remainder. In the singleton case obtain these
from the two matchings. Give just these forest edges
unit weights. Only the two path classes survive, each
with a unique matching in each factor. These evaluation
vectors span the whole incidence space: the graph of
the returned edges crosses every cut crossed by the
original graph. Its components are therefore the same.
Write r for this vector space dimension, at most three.

## 2. The projective image fills its span

We construct a point where P and its first derivatives
span dimension r, with P nonzero if r is positive.
In particular for positive r the projective image is
dense in the projectivization of this space. A basis
of values and derivatives gives differential rank
r−1 after passing to a nonzero coordinate chart.

Here is a useful way of combining points. Given a
bounded list of polynomial nonvanishing conditions
at separate points, make any desired subset of the
variables agree among the points, one variable at a
time. Each condition is nonzero for its own current
value. Avoid the union of its roots and those of the
other conditions in that variable. A field larger than
the sum of the individual degrees suffices. Other
variables can stay private. In this proof P has
individual degree at most two and the minors in the
tests have bounded size.

For r=0,1 the claim follows from Section 1. Otherwise
choose a pin v. In each product exactly one factor
matches v, so

    P = sum_{e incident to v} x_e P_e,

with P_e independent of the entire star. A branch e
retains just that edge of the star, with weight one.
Compute its span by Section 1. These spans sum to the
whole space.

If e joins two pins the branch has rank at most one:
the endpoints must be in the same matching, leaving
at most two coordinates, with zero sum. Otherwise,
for e=vu delete v and put u in its place as a pin.
The deletion bit at the new pin is the reverse of
the old one. Expansion at v identifies the branch
vector with the new vector up to a fixed permutation
and coordinate signs. This smaller graph has the
opposite parity. Thus if any branch has rank r,
recurse on just that branch and restore the fixed
star weights.

Suppose all branch ranks are smaller.

* If all are at most one, choose r independent directions
  from their spans. Make their coefficient vectors
  simultaneously nonzero by the point combination above
  off the star. Set the chosen star weights to one and
  the rest to zero. The star derivatives give those
  independent directions.
* Otherwise r=3 and one branch e has rank two.
  Recurse there to get P_e and a derivative spanning
  its plane. Take a fixed linear functional vanishing
  on that plane but not on the entire space. There is
  an evaluation from Section 1 where that functional
  on P is nonzero. Combine off-star coordinates of the
  two points, retaining a nonzero two-row minor in the
  first and this nonzero value in the second. At the
  common off-star values some P_f lies outside the
  plane. Return to the first star setting with only e
  present. The derivative in f gives the third direction.

Only one smaller graph is recursed into per step.
The other branches need just polynomial matching tests.
Pfaffians and derivatives are polynomial-time evaluations,
including at singular points by interpolation in one
entry. This proves the claim constructively.

## 3. From products to the inverse

Return to even order with a perfect matching. A supported
pair ij means the graph minus i,j has a perfect matching.
Write m for the number of supported pairs and s for
the number of supported **opposite pairs of edges**,
among 12|34, 13|24, 14|23. Up to a common scalar and
overall sign, the vector from Section 1 is

    (−Pf H, A, B, D),
    A=H12 H34,    B=−H13 H24,    D=H14 H23.

This is the complementary Pfaffian formula, or follows
by skew elimination and polynomial continuation. On
the open set where C is invertible the common scalar
is nonzero. If s=0 the vector vanishes.

Diagonal rescaling at the terminals gives arbitrary
vertex scalings on H. In logarithmic coordinates
on the supported entries, the annihilator of these
directions consists of edge labels with zero incident
sums. Extend by zero on missing edges. The four
equations in odd characteristic say that opposite
labels agree and their three values sum to zero.
Hence the scaling rank is m−max(s−1,0), and on this
torus the differential of the projective opposite
products has exactly this kernel. The product ratios
are independent coordinates on the quotient: choose
one edge variable in each supported pair and solve
for the other from its product. Consequently

    dim image H = m − max(s−1,0) + max(r−1,0).                  (1)

Indeed the expression is an upper bound by Section 1.
For the lower bound combine the point from Section 2
with separate nonvanishing witnesses for the full
Pfaffian and every supported pair cofactor. Retain
a nonzero minor of the value-and-derivative matrix
if r>0. This gives full product differential rank
on the open set, in addition to the scaling directions.
One can now choose a basis of raw edge derivatives
of H and freeze all other entries. By the dimension
argument of [pinforest, Section 2](pinforest.md#2-returning-to-raw-edge-coordinates)
this gives the desired raw slice. A rank-zero image
only needs a point of invertibility.

## 4. Exactly 77 labeled images

The following list is of closures. In each case a
correction is added on the four pins by eliminating
private vertices. To realize such a correction as
an inverse observation, use four leaves matched to
four copies of the pins, carrying the correction on
the copies. The observed inverse on the leaves gives
the correction up to diagonal scaling, by the block
formula in pinforest.

* **Free.** Every supported entry varies independently.
  Use just these edges. There are 64 supports.
* **One cross determinant.** For a partition into two
  pairs, all four cross entries are supported and
  their two-by-two determinant vanishes. Either or
  both within-pair entries can be present independently.
  Use one private matched pair. Join the first two
  pins to one end and the other two to the other end,
  adding the supported within-pair edges. Elimination
  gives the outer product of two independent vectors
  up to scale. There are 3·4=12 choices.
* **Full support and zero Pfaffian.** Join all four
  pins to both ends of one private matched pair.
  Elimination gives an arbitrary wedge of two vectors,
  dense in the alternating rank-at-most-two cone.
  This gives one further image.

To check exhaustion, discard the zero coordinates
among −Pf H,A,B,D. If the Pfaffian is present and
the remaining classes are connected the dimension
is m. If the Pfaffian is absent and all three products
are present we get the last case. Two present products
with no Pfaffian give a cross determinant. When all
four coordinates are present but disconnected the
components must be two pairs, giving again one cross
determinant. There is no isolated nonzero coordinate.
The all-zero product case is free by (1). In each
constrained case (1) gives dimension m−1, equal to
the dimension of the stated irreducible model. Thus
there are no hidden additional equations. The models
are distinct by support or by their different equations.

## 5. Composition at adhesion four

In the tree procedure of [pinforest, Sections 4–7](pinforest.md#4-turning-a-tree-of-bags-into-matched-pieces)
one can now use arbitrary adhesion at most four without
a limit on the number of children with dependent pin
entries. Form the augmented bag graph using the models
of Section 4 for the child corrections, with private
matching edges included. The structural assumption on
fixed strong components applies to **this** augmented
graph. This gives the same parameterized conclusion
for Exact Matching with that modified assumption.
The connector scalings do not change a child's image
closure by the diagonal action.

Here are details of the lifting step when corrections
are dependent. Removing the boundedly many marked
models deletes only whole private matched pairs and
some edges touching the marked pins. Thus the hereditary
argument in pinforest still applies. As there, find
a full-rank numerical point on the graph with the
unmarked models and the marked subtrees. Ensure all
private pivot weights are nonzero, changing them one
at a time while retaining a raw minor and invertibility.

Replace the unmarked models one at a time. Fix the
values of all other raw variables, but include their
derivatives when computing the current output rank.
After eliminating this model the measured tuple is a
rational function of those other variables and the
correction Z. Generically the derivative columns from
the model span the tangent space of its image at Z.
The same holds for the child's bounded slice with
its connectors by dominance, the bounded individual
degree argument in pinforest Section 2, and smoothness
on a dense open of the listed models. More explicitly
the nonfree equations are one determinant or one
Pfaffian, with nonzero gradient at generic points.
Hence at generic Z the combined rank is the rank
obtained using the other derivative columns together
with the differential on this same tangent space.

The current rank is attained generically as the model
variables vary with the others fixed, because a minor
is nonzero at the current point. It therefore survives
generically with the actual child slice as well. Use
a bounded grid on its live entries and connector
weights to retain the rank and invertibility, taking
a fresh minor if necessary. The derivative tests have
bounded individual degree by the raw inverse formula.
This finishes the replacements and the raw coordinate
compression. All other steps of pinforest are unchanged.

## 6. Reproduction

[fourpin.py](fourpin.py) implements the four-label
algorithm, using [slotpivot.py](slotpivot.py) for
even factors and [skewsite.py](skewsite.py) for field
arithmetic. Run with Python 3.10 or later, assertions
and NetworkX. The function `slice_four(G,T)` returns the
dimension, a weight point, the free edges, the supported
pairs and a signed product basis. The executable checks
all 77 models and additional small graphs. It does not
implement the complete tree algorithm or a general
Exact Matching solver. There is no proof-assistant
formalization.
