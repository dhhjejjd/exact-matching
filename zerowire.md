# Zero child sums and small observations of a Tutte inverse

Let K be the maximum cost of a perfect matching, with
nonnegative integral costs on a loopless undirected
multigraph of input size N. For Exact Matching the costs
are zero and one. We use the tight upper forest of
[transferpool, Section 1](transferpool.md#1-upper-prices-and-the-remaining-problem).
In particular q is the sum of the prices of the children,
z the positive charge and a=q−z the price of a charged
node. We distinguish q=0 from a=0.

At a charged node of **q=0**, all children have price
zero. Write Γ for the graph on the children given by
edges between them, ignoring parallelism. It is
factor-critical. We need only the Γ at nodes strictly
below some neutral (a=0) node.

**Theorem.** Given the forest, the complete cost spectrum
with witnesses takes deterministic f(K,r) poly(N) time
under the following condition. In each required Γ, delete
a supplied set of at most r vertices. Each remaining
component can be of any one of these kinds:

* bipartite,
* of treewidth at most r, with a supplied decomposition,
* of independence number at most r.

The supplied data are included in N. The choices are
local. The number of components, the number of children
and the independence number of the whole input can all
be unbounded.
The condition does not constrain the edges from these
children to the outside of their parent. A bound on
independence number is used as a promise.

**Reduction without the condition.** On all graphs, for
the parameter K alone it suffices to solve the following
uncolored matrix problem in parameterized time. Take a
graph with a perfect matching, its generic alternating
Tutte matrix C and a set T of t vertices. Find a restriction
of its entries to constants except for f(t) independent
edge variables that preserves the image closure of

    (C⁻¹)[T,T].                                                  (1)

Keep C generically invertible. Use separate variables
per edge before restriction. Work in sufficiently large
bounded odd prime characteristic, with constants in that
prime field and image closure over its algebraic closure.
The restriction should work for each sufficiently large
such prime, with cost allowed to depend on that prime.
The output variables are actual free edge entries.
Dominance here means preserving all polynomial identities
on the observed tuple, including dependencies between
different entries. Preserving just their zero patterns
would be insufficient.

This reduces the missing case of [stacksite](stacksite.md)
to **bounded observations** even when the number of ports
of a single active block is unbounded. Sections 4–6 solve
(1) for the classes above. We have no general algorithm
for (1) here. Even a complete solution of (1) by this
route would still give a parameterized bound, with no
polynomial bound for growing K.

## 1. Locating the active children without guessing their names

Keep the mask and the bounded-depth recursion of
[stacksite, Sections 1–3](stacksite.md#1-cut-once-and-work-at-bounded-depth).
The only modification is at a block V of q_V=0 in a
positive-q plan node. If V was contracted it is just
an ordinary vertex, so consider a surviving V.

At V all child prices are zero since they sum to zero
and each is at most q_V. Each edge between children has
cost zero, uses free vertices at both ends and is tight,
by the upper inequalities. These edges survive the mask
with zero-cost options. Each child has free vertices by
the incident tight edges. At any vertex u of child C,

    m_V(u) = m_C(u).

Thus a nonfree contact reaches a charged neutral child
and remains nonfree in it. A free contact still has to
specify the actual port of its child.

Recall the output of the simultaneous projection before
the transfer refinement. For each group there is a fixed
receiver and a particular local witness W with proposed
free contacts and nonfree requests. Its name and W were
obtained by a scan for this group, without a product over
the possible names across groups. The group tests work
for every allowed **fixed** full spare tuple. For that
tuple the grouped Hall argument of
[transferpool, Section 5](transferpool.md#5-proposals-for-the-positive-level-targets)
allows no change, one replacement, or the transfer of a
request to an inactive marker in the same group.

Use the actual path choices of that proof. Compare W
with a free singleton completion, putting the requests
on pendant edges. The other matching has no nonfree
request. Switching a single path keeps **every surviving
nonfree request at its original endpoint**. Only the
request at the other end of the path, if any, can be
lost. Its cost goes with it to the chosen inactive
marker. No new paid edge is introduced in the receiver.

Consequently after guessing the transfer and cost, the
surviving nonfree requests may be pinned to their exact
ports in W. All children they hit are now known by name.
They number at most the bounded request count. For each
such child C guess its cost and number of free contacts,
including both wiring edges in Γ and connections to the
parent plan. These guesses are bounded since

    internal cost + q_C (number of contacts − 1)/2
        ≤ sum of m_C at nonfree contacts

by transferpool (2), and q_C=z_C≥1. A child without
such a request has exactly one free contact at cost
zero, or is itself a vertex. Replace it by one slot
with all its allowed free incidences. This applies
even if it had a nonfree request before the transfer.
For each named child with positive free count use a
recursive plan with the pinned requests and the guessed
cost. As usual its list must cover all possible free
exit sets. Do not guess the other end of a replacement
path or the set of blue edges of W to retain.

A named child with zero free contacts uses the verified
solution on its requests, represented by an artificial
mandatory supply to its slot as in stacksite. At other
copies its free singleton options remain. As before, if
V itself has zero free contacts after refinement its
whole solution can be represented directly by one such
marker supply at its parent. Conversely, when V has
several free contacts and **no** nonfree requests left,
one must keep the factor-critical wiring. It need not
reduce to a single ordinary assignment.

This argument proves completeness of the new plan
guesses. For soundness the costs of all specified
children must still be imposed once across the copies.
Their free and wiring choices may change. We establish
this next with all signs retained.

## 2. Inserting the alternating wiring

Use the slot, port columns b_u and bounded shared tails
of [stacksite, Section 4](stacksite.md#4-combining-one-plan-tree-across-candidates).
For an ordinary child b_u is its slot unit. For an
artificial supply add a term with a private variable
joining its shared tail to the appropriate slot. For
a recursive child include its actual alternating form
on its slot and tails, and use its unscaled port columns.
Every port column has a nonzero slot coefficient over
the individual generic field.

For each actual allowed wiring edge uv add

    c_uv b_u ∧ b_v,         x ∧ y = xyᵀ−yxᵀ,

and for each connection from a parent name x add
Y_xu x ∧ b_u. The c and Y are independent raw variables.
Include all allowed connections from the parent, not
just the proposals. With child slots first, write this
block's contribution as

    [   C     D  ]
    [  −Dᵀ    Z  ].

Here D has columns on parent names and bounded tails.
C is generic skew on Γ over the child field. Each
nonzero entry uses its own independent edge variables
with nonzero factors from the slot coefficients. Thus
each deletion of one slot is nonsingular by the
factor-critical property and distinct matching monomials.

Choose a slot o and h in the kernel with h_o=1.
All coordinates of h are nonzero. Replace basis vector
o by h, keeping the others. Pivot the other slots I.
One marker remains with row hᵀD and off-marker form

    Z + D[I,:]ᵀ (C[I,I])⁻¹ D[I,:].                             (2)

This follows by block elimination. It is important to
keep the second term even for ports not occurring among
the proposals. Single replacements need not be compatible
with one another. For instance on a cycle in order
0,1,2,3,4 one can expose {0,1,2}. Replacing 0 by 3
alone works, as does replacing 2 by 4 alone. Doing both
leaves the nonedge {0,2} to be matched.

The entry of the marker at any eligible parent vertex
or ordinary free supply is a sum of private Y variables
with nonzero factors, since h is independent of Y.
Thus the ordinary assignment rank argument for A and
the common pair rows G in stacksite remains valid.
In particular the specified block retained for this
construction has at least one free contact in the
intended solution. One such contact per block supplies
the required minor avoiding the duty endpoints.

For independent scaling of a parent's off-marker form
by λ, multiply all wiring and connecting coefficients
here by λ and scale each child's form by λ inductively.
All three displayed blocks scale by λ, h is unchanged
and (2) scales by λ. Rescale the remaining marker by
1/λ to leave its row fixed. This is the scaling needed
for the outer independent variables of stacksite.

For reversal undo the parent common relations and
duties first. Then undo the pivot and basis change of
this wiring before undoing the child relations. Deletion
of consumed parent names merely restricts the columns
in (2), so it commutes with restoring the pivot. The
remaining support after reversal consists of actual
connections, wiring and assignments, with the same
mandatory supplies and path duties as in stacksite.
A nonzero Pfaffian yields a matching there. For the
opposite direction, set the outer scalars of nonreceivers
to zero only in the final polynomial test. After their
singleton exits are removed there is one receiver per
pool. Reversal in that copy restores the individual
generic matching matrix. Its private edge variables
distinguish physical assignments. Hence the intended
solution gives a nonzero polynomial. The bounded-copy
witness extraction of stacksite still applies.

## 3. Where the inverse observations enter

Here is how to compute the joint field tests of
[stacksite, Section 5](stacksite.md#5-computing-the-joint-field-tests).
The new issue is that C in (2) may be large even
though the plan tree has boundedly many specified
children. In a single positive-q plan node first
sever all the specified marker rows. Use the ordinary
unsevered response rows a_x in place of the parent
names x, with an extra free input per severed row.
These rows have bounded length. This substitution on
non-slot coordinates commutes with eliminating slots.

In each q=0 wiring, keep o and all named children
(including artificial ones). Take a perfect matching
of Γ minus o and keep also the mates of the kept
children other than o. The remaining set J has a
perfect matching. Its vertices have only plain slots.
Pivot J first. Its matrix C_J is an independent generic
Tutte matrix, **without child coefficients**. For
parallel edges between plain slots the aggregate is
one independent scalar, and can be realized by one
representative on a slice. Keep all actual input
variables for the generic argument.

All rows and columns now left in this calculation have
bounded dimension. Before the pivot, entries off J and
from J to that bounded set are linear or constant in
the remaining incident edge variables (both wiring and
connections). Thus after the pivot the whole bounded
matrix consists of quadratics and linear terms in those
variables. Each monomial coefficient uses at most two
incidences, bounded child and ordinary response data,
and at most one entry of C_J⁻¹ per elementary product.
In particular cross terms between two different
incidences through J are retained. Finish (2) by a
bounded pivot on the remaining slots other than o,
which exists generically by the determinant formula.
Equivalently the final remaining row is obtained by
elimination with o fixed, which gives the same hᵀD.

Apply the coordinate restriction for a bounded tuple
of quadratics in [skewsite, Section 5](skewsite.md#5-sparsifying-a-bounded-tuple-of-quadratics)
to this entire intermediate matrix, **before** the
bounded pivot. Work over the field of C_J, the ordinary
networks and the lower data. It keeps a bounded support
of incident variables with the same image closure over
that field. The algorithm there uses bounded-degree
tests on bounded lists of coefficients. For each such
test apply (1) on the labels of just the required
inverse entries, along with the independent ordinary
network and lower slices. A slice is for a joint tuple,
not one separately chosen value per inverse entry.

Perform the support restrictions bottom up, as in
stacksite. Do not call the entire lower construction
afresh for each span test. After lower supports have
been fixed, following a bounded list of rows through
the retained supports encounters boundedly many raw
network observations and inverse entries in total.
All these raw networks and raw inverse blocks are
independent. Hence taking their individual dominant
slices on the indicated tuples gives the joint tests.
Once the supports are chosen, take final raw slices
for all required observations on them together. This
includes every G in the tree. Generic invertibility
conditions of the reinstatements survive by dominance.

For degree bookkeeping each J uses a common determinant
denominator and its cofactors, of individual raw degree
at most two. The unrestricted sums over incident pairs
do not increase individual degrees beyond bounded
functions of the plan size, since denominators can be
shared across the sums. Total degrees are O(f(K)N)
by the same argument as stacksite. Thus the simultaneous
first slice, the second observation slice and the
one-variable interpolation of
[germparity, Sections 4–6](germparity.md#4-a-common-field-for-all-searches)
apply. In particular the slice need not keep every
singleton cofactor nonzero at its center. The full
generic field is recovered individually on the common
branch.

This proves the conditional reduction. The extra
recursive plans below a q=0 block are on disjoint
named children of smaller depth. The other children
use ordinary singleton data. Neither their number
nor the number of measured-entry tests introduces
a power of N depending on K. For the unconditional
claim it remains to solve (1) on the indicated classes.

## 4. Separating a bounded set of vertices

Hereafter fix t and the additional bound r. A bounded
quantity depends only on those integers. We work over
the algebraic closure of a sufficiently large bounded
prime field, keeping the actual constants of slices
in the prime field.

Suppose a bounded set B contains T and is closed under
a fixed perfect matching. The remainder is a disjoint
union of components with perfect matchings. Write C in
the order remainder, B, with diagonal blocks A,E and
upper right block Y. The observed inverse is the
restriction to T of

    (E + Yᵀ A⁻¹ Y)⁻¹.                                          (3)

There is a computable bound k(b) for b=|B| with the
following property. It suffices to have dominant
restrictions for the inverse on at most k(b) labels
in each component of A, even if the number of components
is large.

Indeed apply the quadratic restriction of skewsite to
the entries of Yᵀ A⁻¹ Y over the field of A. The number
of labels for any one coefficient test is bounded in b
by that lemma, since each coefficient comes from at
most two rows of Y. Include also all labels in the
final restricted support in defining k(b). Take a
nondecreasing bound, at least two. For each test slice
only the required tuples in independent components.
In the final restriction all components not touched
by retained rows can use just their fixed matchings
with unit weights. In touched components observe all
retained labels together. Keep E free (one variable
per allowed pair). This preserves the closure of the
inner matrix, hence the open condition and observations
of (3). The procedure uses a fixed polynomial in N
times a function of the bounds.

For the theorem take B to contain the supplied deletions,
T and their matching mates in the graph for (1). Every
remaining component inherits one of the three promises
by vertex deletion. We give the component algorithms
below. They solve the observation problem separately
on the requested tuple. In particular the two uses of
(3), here and inside the dense case, have constant
nesting depth.

## 5. Bipartite and bounded-width components

### Bipartite

In matching order the skew matrix has top right block
M and bottom left block −Mᵀ. Its inverse has bottom
left block M⁻¹ and top right block −M⁻ᵀ. Write

    M = diag(s) (I−P).

The matching variables s are independent scales, and
the allowed off-diagonal entries of P are independent
directed arc variables in this chart. Use the
[measured transfer slice of fibers, Sections 4–5](fibers.md#4-certificates-for-the-dimension-of-an-image)
on the required entries of (I−P)⁻¹. For testing
coefficients retain the s of the measured inverse
columns as well, since M⁻¹=(I−P)⁻¹ diag(s)⁻¹.

For clarity about raw coordinates in (3), one can
normalize **all** these matching entries to one by
diagonal congruence on the first side, scaling the
incident rows of Y at the same time. This leaves (3)
unchanged, and the new Y entries are independent over
the internal field. Do this before the quadratic
restriction in (3). The transfer slice now uses only
raw off-diagonal edge entries up to signs. This avoids
any requirement to tie different raw variables on the
final slice. To solve (1) just for a bipartite graph
one can similarly put T and its mates in B first.

### Bounded treewidth

Here is a direct variant of the finite-field dimension
test in fibers. Use t locally for the list size in this
component. Keep the measured labels in all bags.
Each output has denominator det C and numerator a
cofactor. Their individual edge degrees are at most
two. For each d≤binom(t,2) try d independent outputs.
Use a degree L large enough for every s≤d that

    binom(L+s+1,s+1) > binom(2sL+s,s).

Then dependence of a minimal subtuple of s+1 outputs
implies a relation of degree at most L. Complete s
independent entries to a transcendence basis with
raw inputs, leaving s variables over those extra
constants. Clear denominators and count monomials.
The extra constants stay independent over the dependent
tuple, so the relation descends by coefficient comparison.
This is the dimension argument of fibers.

Try d free edge names, freezing the other entries to
prime-field constants. Test the monomials of degree
at most L on the d outputs at binom(L+d,d) points in
the d variables. Require invertibility at all points
and nonsingularity of the monomial evaluation matrix.
If the outputs are independent such a test exists.
Complete them with raw inputs as above and first take
the evaluation points generically, then clear the
product of denominators to power L+1 per point.
Individual degrees are bounded independently of the
graph size, so a sufficiently large bounded prime grid
works. This also covers zero-dimensional tuples with
a single invertibility test.

Use the tree decomposition to choose the named edges
and constants without trying N to the power d choices.
At each evaluation solve C X = unit columns at the
measured indices. Introduce an edge once with a common
weight for the two skew entries of opposite signs.
Store the used names, boundary rows of X and their
partial incoming sums. At joins use equal boundary
rows and add sums with disjoint used names. At each
forget step check the equation. For invertibility
also propagate the subspace of boundary values and
partial sums of the homogeneous system together with
a bit recording a nonzero solution invisible on this
boundary. Impose homogeneous equations at forgetting
and project, setting the bit also for a nontrivial
kernel of the projection on the allowed subspace.
At a join identify boundary values and add partial
sums, checking for the same kernel phenomenon and
inheriting the child bits. At the root impose all
remaining equations and require trivial homogeneous
solution. This is the subspace test of fibers with
skew edge updates. Dimensions and table sizes are
bounded. Back pointers at maximum successful d give
a raw restriction of full image dimension, hence of
the same irreducible image closure.

## 6. Dense components by connectivity and odd paths

We give a separate argument for a graph of independence
number at most a with a perfect matching. This argument
uses no transfer or treewidth algorithm.

### Full skew response at high connectivity

For any list of at most k distinct terminals in a
sufficiently large graph of this kind with connectivity
greater than

    (2a+3) k + a + 1,

the inverse on the list has **all alternating matrices**
as its image on an explicit bounded slice. The order
threshold can be k plus a Ramsey upper bound for a
clique of size 2k or an independent set of size a+1,
increased if necessary above the connectivity threshold
plus one. Use just that bounded number of nonterminals
to find a clique of size 2k by exhaustive search.

Build disjoint paths from the terminals, one at a time.
Avoid every other terminal and all previously used
vertices. Connect to the remaining clique by a shortest
path. This uses at most 2a vertices since alternate
vertices of an induced path are independent. It has no
internal vertex in the remaining clique. If the length
in edges is even extend by one fresh clique vertex.
Thus each path has odd length and uses at most two
clique vertices. The stated connectivity allows all
these deletions. Let Q be the final clique endpoints.

The remainder after deleting the paths has even order
and a perfect matching. Indeed after any further deletion
of at most a vertices it is still connected. For a
nonempty such deletion the number of odd components
is at most one, and for the empty deletion it is zero.
For larger deletions the number of components is at
most a by independence. Apply
[Tutte's theorem](https://ti.inf.ethz.ch/ew/courses/GT06/lectures/PDF/lecture06_4in1.pdf).

Take a base matrix C₀ with unit signed entries precisely
on all path edges and on a matching of the remainder.
Write R=C₀⁻¹. Each path has a unique perfect matching,
and deleting its two ends leaves another path with a
perfect matching, allowing the empty path. Equivalently
solve the bidiagonal path system. Thus R[T,Q] is an
invertible diagonal matrix in path order. Also
R[T,T]=R[Q,Q]=0 since each list takes one vertex per
component. With E selecting the Q coordinates, vary
the clique on Q by a free alternating matrix Z. Then

    (C₀ + E Z Eᵀ)⁻¹ = R − R E Z Eᵀ R

by direct multiplication since EᵀR E=0. Its T block
is R[T,Q] Z R[T,Q]ᵀ. This is an invertible linear
change of skew coordinates. No edge of the base paths
joins two final endpoints, so the construction really
uses independent raw entries. A one-terminal list
just has a zero response.

### Cutting before any coefficient queries

Start with B consisting of the measured vertices and
their matching mates. Repeatedly inspect **all** current
components off B using k=k(|B|) of Section 4. If a
component exceeds the small-order threshold and does
not meet the connectivity requirement above, move a
separating set of at most (2a+3)k+a+1 vertices
and its matching mates to B. Use ordinary vertex cuts,
for example flows with split vertices and two nonadjacent
terminals. Recheck even the previously satisfactory
components whenever B grows.

There are boundedly many cuts. Each component after a
split has strictly smaller independence number than
the split component. One vertex of a different side
of the separator could be added to any independent set
in this component, even if the other side was later
removed as mates. There are at most a children of any
split and initially at most a components. The resulting
tree has depth at most a. Since each update increases
|B| by a bounded function of its previous size, the
final |B| is bounded in a and the initial observation
count. This is a termination argument, not a recursive
algorithm on the coefficient queries.

Now apply (3) once with this final B. Every required
component tuple has size at most the final k. Small
components may keep every edge variable. Large components
have the full skew response just proved. This works for
each coefficient test and for the final support. In
particular no N-dependent scan is nested to depth a.
This proves the dense case and the theorem.

## 7. Scope of the checks

[zerowire.py](zerowire.py) checks the two-stage pivot,
scaling and signed determinant accounting, a failure of
simultaneous free replacements on a five-cycle, and the
dense-path inverse construction. These are finite local
checks. They use the arithmetic helpers of
[skewsite.py](skewsite.py). The code does not implement
the complete search or the symbolic slice construction.
There is no proof-assistant formalization.
