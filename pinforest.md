# Localizing small Tutte inverse observations

This note gives two reductions for the inverse problem in
[zerowire](zerowire.md). One removes all paired strong
components of an alternating digraph at once. The other
combines pieces through a tree of arbitrary depth. It uses
the fact that three boundary vertices impose no algebraic
constraint on the supported entries of an alternating
form once independent connector weights are allowed. Four
vertices can already force a Pfaffian equation.

## 1. Statements

Let G have a perfect matching M and generic alternating
Tutte matrix C. Use independent edge variables with
opposite signs in transpose positions. For a list T of
t vertices we want a **coordinate slice** for

    H = (C⁻¹)[T,T].

This fixes all but a bounded number of actual edge
variables to prime-field constants, retaining generic
invertibility and the image closure of H over the algebraic
closure. Take sufficiently large bounded odd characteristic.
As in zerowire the bound may depend on the parameters.
Separate parallel variables can be aggregated on a slice
using one representative. N includes supplied structural
data.

**Strong components.** Write m for the mate involution.
Draw u → m(v) and v → m(u) for every edge uv. It suffices
to solve the observation problem on the individual
induced graphs of strong components fixed setwise by m.
The number of labels requested at once is bounded in t.
There is no bound on the number or size of the other
components. In particular, if there is no fixed component,
the algorithm is deterministic f(t) poly(N).

**Trees.** Take a supplied rooted tree decomposition of G.
Its adhesion is the maximum size of the intersection of
two adjacent bags. We allow arbitrarily large bags. At
adhesion at most three it suffices to solve local observation
problems on the augmented bag graphs of Section 4, with
a bounded exception at the pins of marked children.
The next statement makes this explicit without an oracle.

In each augmented bag graph use its specified matching
and the strong components above. In **each fixed component**
allow a supplied deletion of at most r vertices after
which each connected component separately is bipartite,
has a supplied tree decomposition of width at most r,
or has independence number at most r. The last is a
promise. Then the algorithm takes deterministic
f(t,r) poly(N) time. The deletion budget is per fixed
component per bag. Neither their sum nor the branching
of the tree need be bounded. Section 6 allows larger
bounded adhesions under a local rank condition.

**Exact Matching.** Given the tight upper forest of
[transferpool](transferpool.md), use the graphs Γ of
[zerowire, Section 1](zerowire.md#1-locating-the-active-children-without-guessing-their-names).
They are the child graphs of nodes with q=0 strictly
below a neutral node. For each such Γ choose one vertex
o and a perfect matching of Γ minus o. Apply the structural
condition just stated to G=Γ minus o. Under this hypothesis
the full spectrum and witnesses are computable in
deterministic f(K,r) poly(N) time, with K the maximum
perfect matching cost. For red-blue Exact Matching, K
counts the most red edges attainable. One can use a
single bag if desired. Section 7 explains why the condition
is needed only on this one graph per Γ.

We do not solve the inverse problem on an arbitrary
fixed strong component, nor obtain a polynomial bound
independent of K. The reductions are sufficient conditions,
with no assertion of necessity.

## 2. Returning to raw edge coordinates

Here are the details of the interface between successive
reductions. They keep degrees and field sizes independent
of tree depth.

For a bounded tuple of inverse observations the dimension
of the image is the generic rank of the Jacobian in raw
edge variables, for all sufficiently large characteristics
depending only on tuple size. The same holds for bounded
tuples of rational functions with bounded individual
degrees after clearing. In fact a minimally dependent
tuple of size s+1 with individual bound b has a relation
of degree at most L, where

    binom(L+s+1,s+1) > binom(bsL+s,s).

This is the monomial count of
[fibers, Section 4](fibers.md#4-certificates-for-the-dimension-of-an-image):
complete s independent entries to a transcendence basis
by raw inputs and count over those extra constants.
They remain independent over the dependent tuple, so
the relation descends. Use the bound also for an input
appended to independent outputs. Above all these degree
bounds each algebraic coordinate has a relation simple
in that coordinate at the generic point, by choosing
least positive degree there among the bounded relations.
Differentiate. The dependent differentials are in the
span of the independent ones. For the reverse inequality,
express the differentials of all remaining raw variables
using those of the independent outputs and the extra
independent inputs. This proves the rank assertion.

At a point where the Jacobian has full generic rank d,
keep d raw edge coordinates of a nonsingular minor free
and freeze all others at that point. This restriction
has full image dimension and hence the same irreducible
image closure. To see this even in positive characteristic,
a nonzero differential minor implies independence over
the perfect algebraically closed constant field. In a
least-degree polynomial relation some partial derivative
is nonzero (otherwise take a p-th root), and that partial
cannot vanish on the tuple by minimality.

In particular we can start from a dominant bounded
parametrization, find a point of rank d on it, and then
return to a raw coordinate slice by the chain rule.
All bounded parametrizations used below have bounded
individual degrees, with structural denominators kept
nonzero. On boundedly many parameters find the maximum
rank by a sufficiently large bounded grid in the prime
field. Indeed a cleared nonzero minor times the required
denominators has bounded individual degree. When there
are many raw entries we will instead move one small
group at a time, retaining one minor. For a raw inverse
each entry has individual degree at most two in the
determinant and cofactor formulas. The derivative in
an alternating edge direction F is

    −C⁻¹ F C⁻¹

restricted to the observed labels. Thus any bounded
Jacobian minor has bounded individual degree after
clearing, regardless of the number of vertices. The
rank-zero case just needs invertibility.

## 3. The paired components require only directed transfers

The mate involution reverses the condensation order.
Repeatedly remove a nonfixed source and its mate sink.
A fixed source is isolated, so this can continue until
only fixed components remain. There is a topological
order consisting of the early sources R, then all the
fixed components S, then the late sinks L in reverse
removal order. L=m(R).

With the stated arc convention it is the **late** set
L that is independent and sees only R. An edge inside L
would send an arc from L to R, and an edge to S would
send one from L to S. Distinct fixed components have
no edges between them. In order L,R,S we therefore have

    C = [  0    M    0 ]
        [ −Mᵀ   D    Y ]
        [  0   −Yᵀ   A ].

Here M also denotes the cross matrix in matched order,
and A is a direct sum, one invertible generic skew block
per fixed component. Write P=M⁻¹ and J=A⁻¹. Direct solution
of the three block equations gives

    C⁻¹ = [ Pᵀ(D+YJYᵀ)P    −Pᵀ    PᵀYJ ]
          [      P           0       0  ]
          [    JYᵀP          0       J  ].                       (1)

In particular an arbitrarily large D is harmless.
Over the field of P and J the measured tuple is
quadratic in the independent entries of D,Y. Use
[skewsite, Section 5](skewsite.md#5-sparsifying-a-bounded-tuple-of-quadratics)
on the whole tuple. It gives a bounded coordinate
support and needs bounded-degree tests on bounded
lists of coefficients. Each coefficient uses boundedly
many entries of P and J, as seen by fixing the one
or two edge variables of its monomial. The free
constant term is included in the final observations.
For each test slice the required labels jointly within
each independent matrix. After selecting the support
repeat on all labels needed for the final tuple.
Untouched blocks can use their unit matchings.

For P use M=diag(s)(I−B) with s the matched entries.
The directed transfer slice of
[fibers, Section 5](fibers.md#5-finding-the-slice-without-enumerating-arc-names)
on (I−B)⁻¹ suffices. Retain the s of the measured
columns of P and set the other scales to one. In this
chart they are independent parameters. Mapping back
may tie entries of M, but Section 2 gives a raw slice.
For J apply the stated component oracle. This proves
the reduction. There is one level of quadratic support
selection, not a recursion through the component order.

For later use, deleting matched pairs restricts the
digraph to the remaining vertices. A new fixed component
lies inside an old fixed component, since a strong
component can only split and a nonfixed one contains
no pair of mates. The same holds after edge deletions
preserving the matching. If all deleted edges touch
a bounded exceptional set, add their affected endpoints
on that side to the old deletion lists. Off those
lists the remaining graphs are induced subgraphs of
the old ones. Thus the structural condition in Section 1
still gives the inverse algorithm of
[zerowire, Sections 4–6](zerowire.md#4-separating-a-bounded-set-of-vertices)
on each new fixed component.

## 4. Turning a tree of bags into matched pieces

Assign every original edge to one bag containing it.
For each vertex v choose an anchor among its occurrences.
Replace v by one occurrence v_i at each bag i containing
it. For each tree edge ij in its occurrence subtree
add a gate vertex adjacent to v_i and v_j. Keep the
original edges at their assigned occurrences. Use
independent variables also on gate edges for now.
The bag containing v's matching edge is its owner.
Assign each gate to the endpoint bag farther from
the owner, matching it to the occurrence there.
Thus each piece has a perfect matching internally.
Across each tree edge there is exactly one remaining
connector per common vertex, with distinct endpoints
on either side. The connector endpoints are the pins.
Pins of different tree edges may coincide.

The split inverse on the anchors has the same image
closure as the original inverse. Indeed, when both
weights at each gate are nonzero, its equation with
right side zero imposes a ratio between the two copies.
Starting with coefficient one at the anchor, write
the value at each occurrence as q_vi times the anchor
value. The coefficients are nonzero. The matrix from
gates to nonanchors is invertible by tree elimination.
Eliminating these variables gives the original skew
matrix with an edge uv in bag i weighted by

    q_ui q_vi x_uv.

Equivalently substitute the ratio columns by congruence,
then eliminate gates against the nonanchors. No
correction remains on the anchors since the gate rows
vanish there and the inverse on the eliminated
nonanchor-to-nonanchor block is zero. For fixed nonzero
gate weights the rescaled edge values are independent.

### Augmented bag graphs

Use the given root. For a child subtree let C_child
be its entire split matrix including internal connectors
but excluding the connectors to its parent. It has
a perfect matching by construction. Restrict its
inverse to the pins on its side. A pair of distinct
pins has nonzero entry exactly when deleting them
leaves a perfect matching, by Pfaffian cofactors with
independent edge variables. This test is on the raw
graph and can be done by ordinary matching.

In the parent piece add one virtual edge for each such
pair on the corresponding parent pins. Use all children
for this definition. The result, with its original
piece matching, is the **augmented bag graph**. Its
fixed strong components are those used in Section 1.
The definition involves no generic rank computation.
For actual observation queries we may temporarily omit
the contributions of boundedly many children.

### Why three pins work

If the child contains no observed anchor, its effect
after elimination is an additive alternating matrix
on the parent pins. With consistent signs on connectors,
its entries are

    λ_i λ_j H_ij,                                                (2)

where H is the child's pin inverse and λ are the
independent connector variables. Fix the child at
any point where all supported entries are nonzero.
The supported entries in (2) have dense joint image
in their whole coordinate space for at most three pins.
The exponent rows are independent: on a triangle the
unsigned incidence determinant is ±2, and any subset
is independent as well. Their differential has full
row rank when all λ are nonzero in odd characteristic.

Thus such a child may be replaced by independent virtual
entries for purposes of finding a dominant slice.
This is a statement about a rational image, not a
claim that arbitrary prescribed values can all be
realized over the prime field. We give the numerical
lifting argument next.

## 5. Bottom-up slices and lifting

Use a single bottom-up pass. At each subtree observe
the anchors of T inside it and its pins toward its
parent. Their total number is at most t plus the
adhesion. A child is marked if it contains an observed
anchor of T. The parent's own pins are in the parent
piece, so do not create further marked children.
At most t children are marked.

First replace the unmarked children by independent
virtual entries. Let B be the resulting piece matrix.
Compared with the augmented bag graph the only omitted
edges come from marked children and touch at most
three times t pins. Section 3 and zerowire therefore
apply with the enlarged deletion allowance. Compute
a dominant raw inverse slice of B observing the local
anchors, the pins toward the parent, and the attachment
pins of marked children. There are boundedly many.
Treat each aggregate of parallel contributions as a
single entry for this calculation. To lift it to
separate variables use one representative, setting
the others to zero for now.

Use the child slices already computed on the marked
subtrees. For clarity, let D be the block diagonal
matrix of B and these marked subtrees. Let E select
the union of all required labels, including both ends
of the marked connectors, using each index once.
Put F=Eᵀ D⁻¹ E. With W the skew matrix of the marked
connector weights in these coordinates,

    Eᵀ (D + E W Eᵀ)⁻¹ E = (I + F W)⁻¹ F.                       (3)

This follows by multiplying the linear equations.
It does not require F to be invertible. The solve
is generically invertible since W=0 works. The
component data are independent, so their individual
dominant slices and the free W entries preserve the
joint image of (3), including its restriction to
the required outputs. All degree bounds for this
calculation depend only on the observation count and
adhesion. The input slices are raw restrictions, not
nested rational circuits of unbounded depth.

Find a prime-field point attaining full output rank d
on this bounded parametrization by Section 2. Regard
it in the current graph with marked subtrees expanded
and every unmarked contribution represented by its
own virtual entries. Take a nonzero d-minor of the
Jacobian in those graph variables. Keep **this same
minor in the virtual graph** during the following
numerical steps, even after changing the values of
some of its columns' variables.

For each unmarked child pick a point on its previously
computed pin slice where the child is invertible and
all supported H_ij in (2) are nonzero. The bounded
prime grid suffices by dominance and the raw individual
degree bound. Replace this child's virtual entries by
(2), leaving all other virtual graph values fixed.
We can preserve invertibility and the chosen numerical
minor. Indeed the cleared minor times the determinant
was nonzero for some values of the independent entries
just replaced, namely the current ones. By dominance
it is still a nonzero polynomial in the connector
variables. Each virtual entry had individual degree
at most 4d+2 in this test by the derivative formula.
Each connector occurs in at most two entries, so
individual degree at most 8d+5 suffices including a
factor requiring nonzero connectors. Use the prime
grid again. For a child contributing nothing simply
retain invertibility.

After all these steps the maps to the separate virtual
entries have simultaneously surjective differential:
their connector sets are private, and the child
interior values can be held fixed. The chain rule
therefore certifies rank d on the fully expanded graph
of this subtree. Its invertibility follows from the
Schur complement and all the child pivots. Compute
a new minor in **raw** variables, and freeze all but
its d edge columns. This is the slice passed upward.

This last operation is important. Neither degree bounds
nor free-input counts accumulate over levels. There
is no need for a single point preserving the products
of all tests along all tree paths. Every node processes
each child a bounded number of times apart from ordinary
polynomial work. Recomputing full numerical inverses
and edge derivatives is sufficient for the running time.

### Returning from split occurrences

At the root, before freezing the final coordinates,
make every gate edge nonzero. Move zero weights one
at a time while preserving the current raw Jacobian
minor and invertibility. This again uses a polynomial
of bounded individual degree nonzero at the old value.
Now use the gate equations of Section 4 to obtain a
point of the original graph. The split inverse on
anchors factors through this rational rescaling, so
the differential rank on the original raw variables
at the resulting point is at least d. Their image
closures agree. Taking a basis of the original edge
derivatives gives the required coordinate slice.

## 6. Larger adhesions and a four-pin obstruction

The same argument works at adhesion at most r if at
each node at most r children have a pin contribution
(2) whose image dimension is **less** than its number
of supported entries. Count dimension using the child
variables as well as the connectors. Treat these
children as marked even if they have no observed anchor.
The condition can be checked during the pass. Use
the child slice projected to its pin observations
and add the independent connector parameters. Compute
the rank by Section 2. If the supported dimension is
full, during lifting vary these boundedly many parameters
jointly and require a nonzero minor for the contribution
as well as the virtual graph test. Both are nonzero
on dense opens of the same parameter space. Their
cleared product still has bounded individual degree,
so the same grid argument works. The newly marked
children use (3) and add only boundedly many more
exceptional pins. The observation count passed up
remains at most t+r.

A sufficient combinatorial test for full dimension
is that each component of the pin support graph be
a tree or a unicyclic graph with an odd cycle. Peel
leaves from its unsigned incidence matrix, then use
the odd-cycle determinant ±2. This includes every
support on at most three pins.

Here is why simply using all supported edges can be
wrong already on four pins. Take four gate vertices
u_i, each matched to its own v_i. Two more vertices
are joined by a matching edge. Connect every v_i to
both of these latter vertices. There are no other
edges. This occurs in the split construction when
the four original vertices have their matching edges
on the parent side. In (1) take L to be the gates,
R their four mates, D=0, M diagonal and A the
two-vertex block. This use of the block identity only
requires its displayed zero pattern. The pin inverse is

    Pᵀ Y A⁻¹ Yᵀ P.

All six entries above the diagonal are generically
nonzero. The rank is at most two, even after connector
scaling. For a numerical instance take M=I, the
upper entry of A equal to one and the four Y rows
equal to (1,i) for i from 1 to 4. The upper entries
of the pin inverse are i−j in row i and column j.
The four-index Pfaffian vanishes identically,
whereas six independent virtual edges would permit
a nonsingular matrix. This is a limit on the support
replacement, not on the use of a bounded number of
marked children.

## 7. Application to the zero child sums

In [zerowire, Section 3](zerowire.md#3-where-the-inverse-observations-enter),
choose o and the matching of Γ minus o once. That
algorithm requests the inverse of the graph remaining
after keeping aside a bounded set U of named children
and their mates in G=Γ minus o. Call the remaining
set J. Both G and G[J] have perfect matchings.
No fresh decomposition promise on G[J] is needed.

For observations T in J query the full inverse R of G
on T union U. Then the desired tuple is

    R[T,T] − R[T,U] R[U,U]⁻¹ R[U,T].

Indeed the complementary determinant identity gives
det R[U,U] = det C[J,J] / det C, generically nonzero.
Its nonvanishing survives on a dominant slice and
the formula is the Schur complement in R. The result
depends only on the actual edges in J. Discard the
other entries of the slice. This solves exactly the
oracle used in zerowire. The sizes of U and T there
are parameter bounded. The parameterized costs here
therefore give the claimed Exact Matching result.

For an example of the difference in structural scope,
take Γ to be a clique of size n+1 together with an
independent set of size n, with every cross edge.
Deleting any one vertex leaves a perfect matching.
Deleting a clique vertex o gives a graph with a perfect
matching across equal sides and no fixed strong
component: each member of the independent side can
only send arcs within that side. A single bag works.
After any bounded deletion in Γ, for large n a single
component still contains both an arbitrarily large
clique and an arbitrarily large independent set. Thus
the sufficient mixed component test of zerowire alone
does not cover this family of quotient graphs.

[pinforest.py](pinforest.py) checks the block formulas,
connector derivatives, gate normalization and the
four-pin example over a finite field. The checks are
local. They do not implement the full algorithm or
constitute proof-assistant verification.
