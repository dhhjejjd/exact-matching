# Conditioning on the marker quotient

**Update.** The [triangle-span theorem](trihom.md) now removes
all the internal graph restrictions below. The original arguments
for the cycle and width bounds remain for comparison. In bounds
1 and 2 one may respectively drop k and measure w only on the
marker graph. The implementation uses this strengthening.

This note gives deterministic ways to find an **actual basis**
in the odd-component localization of [bladecore](bladecore.md).
No uniform-neighborhood hypothesis is used. The difficult
parameters move to the marker graph and the separate internal
graphs. The two graphs need not have a common decomposition.

## 1. Results

There are m disjoint factor-critical sites. Each can be matched
internally except for any one of its vertices. Exit edges lead
from individual site vertices to a set Q of m+r supplies.
A marker has all the supply neighbors of its site. Assume a
matching saturating the markers. Work with simple graphs, since
parallel edges of a common role can be collapsed for feasibility.

We want a small set of sites such that forcing **all other sites**
to use one exit preserves every possible set of occupied supplies.
Write R=binom(r,2). For r<2 no site needs more than one exit.

**Theorem.** The following deterministic bounds hold.

1. One can select at most R sites in f(r,h,u,k) poly(N) time,
   for input size N. The marker calculation in Section 5 has h
   rounds, with simultaneous systems of order at most u. It
   always terminates. The largest cycle-space dimension of a
   biconnected block inside a site is k. Section 4 allows some
   sites to be omitted from this maximum.
2. Alternatively one can select at most R in g(r,w) poly(N)
   time given decompositions of width at most w of the marker
   graph and of each internal site separately. There is no
   height or cycle-space restriction in this bound. No bag
   has to contain the endpoints of a physical exit edge.
3. For an acyclic assignment dependency graph of depth l one
   can select at most l R sites in f'(r,l) poly(N) time for
   **arbitrary internal graphs**.

The first two algorithms give the generic rank as well as a
basis. They also work on any sublist of the candidate columns
with the full marker quotient unchanged. The third gives a
spanning set. These are parameterized time bounds. There is
no claim that the parameters are bounded on general graphs.

For Exact Matching let T be all endpoints of red edges. First
reject if there is no perfect matching. Take the odd D components
of Gallai–Edmonds in G-T as sites, and T and the A part as
supplies. Here r=|T|-def(G-T). The [reduction in bladecore](bladecore.md#6-local-rules-and-the-final-instance)
gives all red counts and witnesses in the same parameterized
sense. The reduced height budget is at most r plus the size
of the selected set. Edges in the exterior, including the red
graph, need no width bound. In contrast to the polynomial
selection in [petalspan](petalspan.md), the cost of selection
here already depends on the parameters.

## 2. The conditional form of a site

Use the generic matching calculation of
[bladecore, Sections 2–3](bladecore.md#2-a-common-exterior-algebra).
Work over rational function fields of characteristic zero.
The one-exit vectors a_i are independent marker rows. Write
X_q for the image of supply q in their quotient of dimension r.
Up to nonzero scalars, the signed joint form is the product of
the marker rows wedged with

                         exp(sum_i z_i B_i),

where z_i tags extra exit pairs. The image of B_i in the
quotient is b_i. A basis among the b_i suffices by substituting
coefficients in the exponent. A nonzero supply coefficient
before restricting sites then requires a nonzero tagged
coefficient after restriction. In the generic edge variables
distinct physical matchings give distinct monomials. This step
cannot be replaced by a test only on determinant support.

Fix a pin p in a site. Let K be its generic internal skew matrix.
Its null vector t normalized at t_p=1 has no zero entry by
factor-criticality and the Pfaffian cofactor formula. Scale
K on both sides by diag(t), and scale the exit entries on
the site side by the same factors. All configurations covering
the site acquire the same factor. The new internal matrix C
has row sums zero. It is a generic skew circulation supported
on the site. Indeed any such circulation of corank one and
arbitrary nonzero scalings normalized at p recover K by
inverse scaling. The two changes are rational inverses on
nonempty open sets. Corank one is attainable by the original
generic construction. The scaled exit variables y_e are free
before imposing marker data.

The new one-exit vector, up to its common Pfaffian factor,
has coordinate at q equal to the sum of y_e over exits to q.
This follows also because the normalized null vector is all
ones. For fixed quotient labels define a demand vector at
each vertex v of the site by

    D_v = sum_{e=vq} y_e X_q.                                  (1)

The condition on this site is simply sum_v D_v=0. Eliminate
the nonpin vertices in the skew form. With M the inverse of
C with row and column p deleted, the resulting bivector is

                 b = sum_{v<w, v,w distinct from p}
                             M[v,w] D_v wedge D_w.             (2)

A consistent reversal of the skew convention changes only
a common sign. The remaining pin row is the sum of the
exit rows since C has zero row sums.

**Conditional independence.** First take generic labels in
the image of the marker quotient, for instance from a separate
generic marker matrix. Now freely choose the circulation and
the solutions of the single vector equation (1) at each site,
independently between sites. This gives the correct generic
column rank. Indeed the only additional requirement is that
the m resulting marker rows span the kernel of X. Their
independence is a nonempty open condition in this product of
linear spaces. The rows that produced X are witnesses and
can be implemented by exit entries. Conversely every original
generic system occurs in this parametrization. Equivalently
one can solve (1) by a fixed nonzero minor per site on an
open chart and substitute the original generic values back.
Thus a nonvanishing minor on the product remains nonzero at
full marker rank, even if a particular witness lost that rank.

Scaling individual X_q by nonzero factors does not affect the
conditional possibilities, since the corresponding exit entries
can be scaled inversely. Changing the r coordinates together
acts by an invertible exterior-square map.

## 3. From quadratic expressions to a linear matroid

Over the label field let L_i be the span of all values of
(2) for a site. We describe finite lists of generators.
For each site take a maximal independent set of the exit
columns X_q, allowing a separate occurrence per physical edge.
For every remaining edge take its fundamental relation with
the basis. These form a basis of the solutions in (1). Each
uses at most r+1 edges. Coordinate minors can be chosen by
the marker matching oracle. A supply set is independent just
when the markers can be saturated avoiding it. For the
coordinate rows, complete an independent set with unit
coordinates of the quotient basis and take the complementary
row indices. Cramer's rule using those rows gives polynomial
relations after clearing denominators.

Polarize (2) on each pair of fundamental relations, allowing
repetitions. For demands D,E of the two relations the resulting
column is

                         sum M[v,w] D_v wedge E_w,              (3)

over ordered nonpin pairs. The equal-input case gives twice
(2). It suffices to insert matrices spanning the possible
restrictions of M to the at most 2r+2 involved vertices.
In particular the span can be computed over the rationals
before applying (3), since circulation variables are independent
of the labels. Polarization spans exactly L_i.

Take the intersection of the linear matroid of all generated
columns with the partition matroid allowing one per site.
Use the polynomial shortest augmenting path algorithm, e.g.
[Goemans, notes on matroid intersection](https://math.mit.edu/~goemans/18453S17/matroid-intersect-notes.pdf).
The maximum size equals the generic rank sought. For any
distinct sites, rank minors are multilinear in their columns.
Nonvanishing on their spans is equivalent to nonvanishing
on some choices of actual values. Section 2 permits those
choices simultaneously in the generic test. Thus the selected
**site indices**, with their original generic columns, give
a basis. A rank test needs at most R columns, rejecting larger
sets directly. The number of pairs of fundamental relations
is polynomial even for unbounded exit lists.

## 4. Computing the internal span by circulation blocks

The pinned inverse acts on zero-sum demands, dual to potentials
modulo constants. Restricting potentials to biconnected blocks,
modulo constants separately, is an isomorphism. Glue them by
shifting at each articulation along the block tree. In the
dual map a demand at a vertex outside a block goes to the
articulation leading toward that vertex. Thus the required
demands on each block are obtained by summing in these branches.

Every circulation splits into independent block circulations
by a cycle basis. Its alternating form on potentials is the
direct sum in these coordinates. Generic invertibility on
potentials modulo constants forces each block to have odd
order and invertible pinned form. Inversion takes the direct
sum of inverses, followed by the demand substitutions above.
The span contains each block's contribution separately by
varying just its nonzero scalar multiplier. A singleton site
has no nontrivial block.

Within a block the inverse entries have a common denominator,
the pinned Pfaffian. The numerator for a pair is a signed
Pfaffian deleting the pin and that pair. The coefficient
matrices of this polynomial numerator span exactly the inverse
family. A linear functional annihilates that family precisely
when the corresponding numerator polynomial vanishes. We may
ignore the denominator on its nonvanishing open set.

Here is an FPT way to extract this span when the cycle-space
dimension is k. A simple cycle has just one flow variable
and one inverse direction. Otherwise suppress degree-two
chains. There are at most 2k-2 branch vertices and 3k-3
chains by the degree sum. Along a chain of length a the
flow is one linear form up to signs. At least a-4 internal
vertices of the chain remain in every numerator matching.
Thus every term contains the chain form to power at least

                      max(0,ceil((a-4)/2)).

At most ceil(a/2) edges of that chain can be used. Divide out
the common product across chains. The residual degree is at
most twice the number of chains. To compute coefficients,
enumerate numerator matchings by forcing degree-one choices
first, rejecting isolated vertices and branching at a
degree-at-least-three vertex when possible. Only O(k) branch
vertices are available, with degree bounded in terms of k.
The final cycle components have at most k independent cycles.
For each term retain its sign and expand the chain factors
only **after** subtracting common exponents. The resulting
time is f(k) poly(N), including rational basis calculations.

**Full-span port shortcut.** If one port p sees labels spanning
the full neighbor-label space of its site, pin there. Every
other demand may be chosen independently in the span of its
incident labels, with p balancing their sum. The span in (2)
is the sum of the corresponding pair wedges for v,w such that
deleting p,v,w leaves an internal perfect matching. Indeed M[v,w]
is generically nonzero exactly in that case by the cofactor
formula, and each summand can be isolated. Such sites do not
need a cycle bound.

## 5. A label calculation with small simultaneous systems

Fix a saturating marker assignment. The r unused supplies are
roots, whose labels are the coordinate units. Each other supply
p_i belongs to its assigned marker i. A generic marker row is
a linear relation on the labels of its neighbors. The assigned
square submatrix is invertible by its matching monomial.

At each round resolve all i for which the already resolved
neighbors span the full rank d(i) of the neighborhood. This
rank is the minimum surplus from [petalspan, Section 2](petalspan.md#2-what-must-span).
Choose a basis of d(i) earlier neighbors by the matching oracle.
Write X_{p_i} as a fresh generic linear combination of these
labels. Allow the zero vector when d(i)=0.

If no such marker exists, draw an arc j to i when i sees
the still unresolved supply p_j. Take the source strongly
connected components of this remaining digraph. In each batch
B the relations have the form

                      U X_B = W,

where labels are written as rows. U has unit diagonal and
independent coefficients on allowed off-diagonal entries.
Each row of W is a fresh generic combination of a basis
of this marker's earlier neighbors. The matrix U is invertible
generically. Solve the batch and continue. Define h as the
number of rounds and u as the maximum batch size including
singletons.

**Why the sparse calculation is exact.** In the original generic
quotient each singleton step is possible by the spanning test.
At a batch, the original diagonal entries can be normalized to
one and earlier combinations rewritten in the basis indicated.
The original batch submatrix is invertible by the assignment.
Hence original generic labels can be recovered by specialization.
In the other direction every sparse calculation with invertible
batches gives supported marker rows with an invertible block
triangular assigned matrix. So no new generic rank is gained.
For polynomial arithmetic one may use adj(U) W instead, scaling
each output of the batch by det(U). The allowed independent
rescaling from Section 2 absorbs these factors also at later
uses as inputs.

A rank query involves O(R(r+1)) labels from (3). Each round
adds at most ur predecessor labels per requested output, and
a batch uses only a parameter-bounded number of fresh variables.
Thus the ancestor calculation has size bounded in r,h,u.
Expansion and exact minor tests take parameter-bounded time
apart from polynomial input and coefficient costs. Together
with Sections 3–4 this proves the first bound.

**Acyclic variant without internal restrictions.** If the
assignment dependency digraph with self-loops omitted is
acyclic, group markers into l topological layers. All neighbors
apart from p_i are earlier or roots. Use the direct layer
calculation, which also bounds the singleton depth by l.
Compute a basis separately within each layer. The projected
possibilities span exactly the wedges X_a wedge X_b for
triples p_i,a,b feasible at that site. To see this, contract
the three-exit form a_i B_i on the coordinate of p_i and
project to the quotient. This gives b_i times the nonzero
marker coefficient there. Conversely keep just the three
exit edges of a witnessing triple. The pivot coefficient is
still nonzero and the wedge is realized up to a nonzero factor.
Within a layer these choices are simultaneous since earlier
labels are unchanged, and later markers can still use their
assigned supplies. Apply Section 3 using these lists in each
layer. The union of layer bases spans globally, giving the
third bound.

## 6. A different rank oracle using separate graph widths

We give the second bound independently of the height and
cycle-space assumptions. The ingredient is a signed coefficient
calculation on a graph with a supplied tree decomposition.
All copies of an edge in this calculation use **the same**
indeterminate.

**Product calculation.** Given a list of b products, each containing
at most `a` generic principal Pfaffians on induced vertex sets
of one ordered graph, compute the span of the joint coefficient
vectors in time f(a,b,w) poly(N). Here a coefficient vector
lists the coefficients of one common edge monomial across
the products. This allows testing any linear combination,
including when different products cancel.

Assign each edge to one containing bag. For each product run
its matching copies together. A state records the occupied
bag vertices of each copy. A forgotten vertex must have been
covered exactly when it belongs to the specified induced set.
At an edge, sum all allowed subsets of copies of the same
cardinality into a **single vector** for that exponent.
Within each copy use ordered exterior multiplication. Overlap
gives zero and concatenating occupied sets U then W contributes
the sign (-1) to the power

                         |{(u,w) in U x W : u>w}|.

The occupied forgotten vertices are determined by the product,
copy and subtree. They can therefore be included in this sign
without enlarging the state count. The reference implementation
keeps full bit masks for clarity.

At each step retain a rational basis of coefficient vectors
jointly across the products and states. Merging edge-disjoint
subtrees or edge groups is bilinear. Each total monomial
decomposes uniquely between the groups, so all pairwise basis
products span the new coefficient space. Forgetting is linear.
The dimension is at most b times 2^(a(w+1)). Keeping independent
original vectors avoids coefficient growth beyond the bit bound
for signed counts of choices, O(1+a|E|) per entry, with exact
elimination of parameter-bounded matrices. The root gives
the asserted span.

**Internal application.** Only the entries on the touched
vertices of a polarization are needed. Put p first in the
vertex order. Write P_S for the Pfaffian of the original
generic K deleting S. By the cofactor formulas for t and the
inverse, for p<x<y,

                 M[x,y] = P_{p,x,y} P_p / (P_x P_y).

The signs cancel with this order. Drop the common factor P_p
and multiply by the product of P_z over all touched nonpin
vertices. Each coordinate becomes a product of O(r) induced
Pfaffians, and the list size is O(r²). Their coefficient
span gives the required matrix generators. This calculation
uses only the internal graph of the one site.

**Marker application.** Use independent marker entries for
computing generic labels, before the independent conditional
choices of Section 2. Cramer's rule expresses every coordinate
up to one common denominator as a signed maximal minor of
the marker matrix, with the same denominator used for the
root coordinates. Each minor is a Pfaffian on the bipartite
marker graph induced by all markers and the indicated supply
columns. Order the marker vertices first, then assigned supplies
in assignment order, then roots. The bipartite Pfaffian sign is
common. For assignment position j starting at zero, the
replacement-column sign is (-1)^(m-j) including the minus from
the relation.

Treat these Pfaffians as placeholders when forming fundamental
relations and (3). Each uses only a parameter-bounded number
of coordinates, and the common denominator need not be carried
by Section 2. Each minor queried by matroid intersection is
then a sum of a parameter-bounded number of products of a
parameter-bounded number of these Pfaffians. Apply the product
calculation to the **marker graph only**. The number of rank
calls is polynomial in the generated list size, which itself
is f(r,w) poly(N). This proves the width bound. No decomposition
of the union with the internal graphs or the exterior is used.

## 7. Checks, scope and remaining cost

Run `python flowblade.py` and `python pfspace.py` with NetworkX,
SymPy, [bladecore.py](bladecore.py) and [foldspan.py](foldspan.py).
Use consecutive nonnegative integer vertex names for the bit masks.
The first file provides `localize` for the chart and layer
algorithms and `width_basis` for the separate-width algorithm.
Both methods now use [trihom.py](trihom.py) to generate the
internal forms. The original direct numerator expansion and
induced Pfaffian products remain as separate comparison routines.
The width code uses a heuristic tree decomposition
by default. The bound for that implementation uses the actual
bag widths. The width routines can become expensive even at
small r due to the simultaneous copies.

Checks include cyclic systems, overlapping nonuniform pentagon
neighborhoods, articulation blocks, comparisons of selected
rank with independent rational specializations, direct supply
mask tests, and direct expansion of small signed Pfaffian
products. These checks are finite and do not constitute
proof-assistant verification.

For instance take six shared supplies and one private supply
per pentagon. Each pentagon sees its private supply followed
by either the first four or the last four shared supplies
around the cycle. With both types present, every marker has
minimum surplus four, and the single connected block has
surplus six. The two-level condition of petalspan fails.
The private assignment here gives one layer.

The outstanding issue for localization in r alone is the
cost of testing dependent signed expressions on graphs of
unbounded width or with large simultaneous systems. Even
such a localization would leave the parameter cost of the
final Exact Matching algorithm.
