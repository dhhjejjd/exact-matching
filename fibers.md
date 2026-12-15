# Synchronizing small transfer matrices for Exact Matching

A site with several red edges can require incompatible row scalings
in [the binary construction](paritypool.md#3-simultaneous-binary-normalization).
We allow different scalings and different internal coefficients in
every site. We make only a small matrix on the hubs common. The
argument uses a finite extension field and keeps track of the
difference between generic and specialized determinants.

## 1. Result

Use the [flat-star input](paritypool.md#1-result). A site has
positives U and negatives V, |U|=|V|+1. Its blue U–V edges
can match V to U minus any singleton. Red edges join positives
within a site. There are h independent hubs with arbitrary blue
edges to negatives. An arbitrary exterior blue graph uses
positives and additional outside vertices. The decomposition
is supplied. Write N for input size.

**Theorem.** For a nonnegative integer b, all red counts and
witnesses can be found deterministically in

    f(h) N^O(1+b)

if in each perfect matching every site using at least two
internal red edges sends at most b positives to the exterior.
One can exempt all sites already covered by the main theorem
of [paritypool](paritypool.md). More generally the algorithm
always returns genuine counts and retains every count having
at least one witness obeying the restriction at nonexempt sites.

In particular if at most c hubs can simultaneously enter any
one site, take b=max(0,c−3). This gives fixed-parameter time
in h for **every fixed c**, with no compatibility or internal
density hypothesis. It includes five hits with two reds and
two exits. It also allows unbounded hits if large exit sets
occur only with at most one red or on exempt sites.

The cost depending on b comes from explicitly listing possible
exit sets inside **one** site. These lists are never multiplied
across groups. A direct enumeration of paid sites can still
cost N^Ω(h) when c is fixed. We make no claim of a bound
f(h) poly(N) for unrestricted flat stars or of a general
polynomial-time algorithm.

We first describe the reduction using a synchronization lemma.
Sections 4–7 prove the lemma. [Section 8](#8-avoiding-the-exit-list)
then removes the exit bound entirely for planar internal blue
graphs with a bounded number of exceptional vertices. It also
gives a sufficient condition using a family of assignments
hitting rectangular-matrix minors. All degree bounds and field
constructions there are effective. We use deterministic linear
matroid parity on an explicit matrix as in
[Gabow and Stallmann](https://doi.org/10.1007/BF02579169)
or [Hamada and Iwata, v2](https://arxiv.org/abs/2610.03030v2).

## 2. The terminal matrix

A paid site receives a set T of t hubs and has a plan of r
disjoint red edges p_j q_j with endpoint set E. The number
of exits is x=1+t−2r. The new case is r≥2 and 2≤x≤b.
Fix a positive u0 outside E. Use the following generic matrices
with independent variables at all allowed positions.

* A has rows V and columns U on internal blue incidences.
* D has rows V and columns T on hub incidences.

List the following square minors, called the required minors.

1. All singleton deletions of A.
2. For every x-subset X of U outside E, the determinant of
   [A on U minus (E union X), D] if its support has a perfect
   matching. Use an ordinary matching test.

Each is a nonzero polynomial by distinct permutation monomials.
The number of tests is O(N+N^x). Discard plans with no test of
the second kind. The list is only used locally.

Write M=A with column u0 removed, y=M^(-1) A[:,u0] and
R=M^(-1) D. All coordinates of y are generically nonzero.
Define the r by t output

    G[j,:] = R[p_j,:]/y[p_j] − R[q_j,:]/y[q_j].              (1)

**Synchronization lemma.** A collection of such sites with
fixed t,r can be partitioned into f(h) types. Within each
type one can assign field values to all entries of A,D at
all sites, simultaneously keeping all required minors nonzero
and making G identical. The time is f(h) times a polynomial
in the combined input and explicit list lengths. One common
finite field of bit length f(h) times a polynomial in log N
suffices for the entire reduction.

To use the lemma, scale each column u other than u0 of A by
y[u] and the u0 column by −1. Write B for the result. Put

    L[j,:] = (e_(p_j)^t/y[p_j] − e_(q_j)^t/y[q_j]) M^(-1).

Then

    LB has row j equal to e_(p_j)^t − e_(q_j)^t,    LD = G.   (2)

Every required minor remains nonzero. The output G is allowed
to be a dense matrix. Even a single hub column can have many
nonzero entries in a site.

## 3. Pooling the sites

We use the partition of hubs, site separation and representative
plans of [paritypool, Sections 2 and 6](paritypool.md#6-short-lists-for-unknown-red-endpoints).
For clarity, guess one group T and count r per intended paid
site, leaving the remaining hubs outside the pools. There are
at most h sites receiving hubs. Project the binary site numbers
onto at most h−1 bits to separate all these sites, including
unpaid recipients, and guess distinct projected values for
paid groups. With no hubs only the all-blue case is needed.

For each site of a chosen value the cited cut-list construction
gives f(h)(1+log N)^f(h) plans preserving every true set of
exits. Briefly, match V to U minus u0, with any free u0 for
this step. From each other neighbor in U union T of a negative draw an arc
to its mate. Linkage from T and u0 to the endpoints and exits
is equivalent to local feasibility. Projecting the names in
the [single-terminal cut lists](sparebox.md#1-short-lists-of-cuts)
gives one-sided independence tests. A mask separating all names
of a true tuple preserves it, so one edge per ordered pair
of endpoint profiles suffices under that mask. Guess a local
plan-list index per group. Only the true payer needs a specific
entry. Use the synchronization lemma and guess one type per
group. The pool consists of all candidates passing these tests.
In a true branch the other candidates receive no hub and can
expose arbitrary singletons.

Here is the resulting linear matroid parity instance. A solution
must select pairs of columns forming a basis of the entire
coordinate space. Ordinary vertices have private unit vectors s_u,
and an ordinary edge uv offers the pair (s_u,s_v). Keep the
exterior edges. Outside the pools use only blue edges with
the remaining hubs. Within a new pool give the positives and
hubs their private units. Add one duty unit d_j per red
position, separate row blocks V_i for the sites and r shared
rows. Offer the following pairs.

* For positive u of i, pair s_u with column B_i[:,u] in V_i.
* For every i,j offer (d_j,s_(p_ij)).
* For each hub a offer s_a paired with a single column stacking
  all D_i[:,a] and the common G[:,a] in the shared rows.

All unmentioned coordinates vanish. Different pools have
disjoint extra coordinates. In a basis the private units occur
exactly once. Removing them leaves a nonsingular square matrix
per pool. If duty j chose site i, subtract row combination
L_i[j,:] of its block from shared row j. The hub entries cancel
by (2), and the only remaining possible entry is at q_ij since
p_ij was already consumed. That entry must be present. Expand
on all these rows. The nonsingular remainder gives an ordinary
matching on its support. This recovers all actual blue edges
and exactly one red per duty, allowing different payers.

Conversely put every duty at the intended payer. After the same
expansions each other site has a square singleton-deletion block
on its remaining positives, supported only in its own rows.
Expanding these blocks leaves exactly the required minor at
the payer, up to column scalings. Thus the intended solution
gives a basis. This direction needs the simultaneous nonvanishing
guarantee. Support alone would be insufficient.

For x=0,1 use [tokenstar](tokenstar.md), which needs no special
condition there. Use its ordinary graph construction also on
eligible universal-hub sites. For r=1 or compatible plans with
larger x use paritypool. To use the same odd characteristic
as below, its normalization works with differences instead of
sums. Normalize A to kernel 1. At a negative v choose z with
Az=e_v. The coefficients there are z_p−z_q. Nonzero differences
for the same unordered class pair agree up to sign. Divide by
one such difference. The signs relative to the first crossing pair follow
from the two endpoint classes, so no per-vertex branching is
required. Use 0,1,−1 labels, right sides e_j and −e_j, and
subtract in the row operation. The affine lists and simultaneous
hub stacks use differences in place of binary sums. These
observations also cover the at-most-four-hit case, since then
x≥2 implies r≤1 at a paid site.

Guess the method per group. The factors f(h)(1+log N)^f(h)
can be absorbed into a new parameter function times N.
Synchronization costs polynomial time in all the individual
lists in a branch. This proves the runtime assuming the lemma.

## 4. Certificates for the dimension of an image

We give details to avoid assuming a black-box algorithm for
arbitrary polynomial identity testing. Work over a prime field
of characteristic p to be chosen as a function of h, using
algebraic closures for images. A rational image means its
Zariski closure. We use the standard facts that this closure
is irreducible, its dimension is the transcendence degree of
the coordinates, and proper closed subsets have smaller
dimension.

Normalize each row of [A,D] at a fixed perfect matching of M,
setting those pivot entries to one. This does not change (1)
or the generic status of any required minor. All remaining
allowed parameters stay independent. Cramer's rule expresses
G with one common denominator using the product of the 2r
column-replacement determinants for the endpoint entries
of y. Each parameter has degree at most 2r in the resulting
numerators and denominator. Include det M as an extra factor
in both to ensure invertibility. Use the safe individual degree
bound B=4h+4.

Put m=h². Choose K large enough that for every 0≤s≤m

    binom(K+s+1,s+1) > binom(B s K+s,s).

For s=0 the right side is one. A minimally dependent set of
s+1 output coordinates has a nonzero polynomial relation of
degree at most K. Indeed choose s independent ones. Complete
them to a transcendence basis of the parameter field by
some input parameters. Regard these extra parameters as
independent constants, leaving s input variables. Monomials
through degree K in the s+1 coordinates, after clearing
denominators, have total degree at most BsK in these variables.
Counting gives a relation over the enlarged constant field.
The extra parameters are algebraically independent even over
the field of the s+1 outputs, since the last output is algebraic
over the first s. Clearing coefficients and comparing powers
of the extra parameters therefore gives a relation over the
original constants. Linear independence over the prime field
is unchanged by extending constants, by coefficient comparison.

Thus a d-subtuple Y is independent precisely when all monomials
of degree at most K in Y are linearly independent. Moreover,
if it is independent we can retain independence with just d
free input variables. Complete Y to a transcendence basis as
above. Over the extra parameters the monomials stay independent.
For l=binom(K+d,d), take l separate evaluations of the d free
variables. Their l by l monomial determinant is nonzero as a
rational function, since the evaluation vectors span over the
infinite algebraic closure. Clear each row by the common
denominator to power K+1. This ensures a nonzero test also
certifies that every denominator is nonzero. The polynomial
has individual degree at most l B(K+1), even in the shared
frozen parameters. For p above this bound, the elementary
grid lemma gives a witness with all frozen constants and
evaluation points in the prime field. This includes d=0.

## 5. Finding the slice without enumerating arc names

Order M using its pivots. Then M=I−P and [y,R] is a measured
transfer of the form (I−P)^(-1) times independent injection
columns. For each injection add an input vertex with no incoming
arcs and its own outgoing arc variables. Observe only the 2r
endpoint rows. The number of terminals is bounded in h.

Use the bounded-treewidth deletion algorithm of
[wallgate, Sections 1–5](wallgate.md#1-transfer-and-the-algorithm).
We need only polynomial identities of bounded degree in this
transfer. Here is the characteristic qualification for using
that argument. After substituting (1), a degree-K relation
clears to degree at most 2rK in measured entries. Also preserve
nonvanishing of the endpoint denominators. Take p above
2h(K+1) and all grid bounds of Section 4. The linkage ranks
and elementary shears in wallgate work in this characteristic.
In its Section 4 deletion step every transfer entry has a
common denominator and numerator affine in the single deleted
arc variable by the determinant formula. A nonzero cleared
test has order at most its degree in measured entries at zero
arc weight, where the denominator is generically nonzero.
Thus a positive order is below p and differentiation still
drops it by one. The tensor argument of
[cuttensor, Sections 2–4](cuttensor.md#2-a-uniform-tensor-lemma)
uses formal differentiation of identities and distinct
shortest-path monomials, with no division by an order. Its
cut reduction is a linear variable change. This proves exactly
the preservation needed here. Deleting arcs may destroy
required matching minors. We use the thinned network only
to find the slice.

On the resulting bounded-width decomposition test each choice
of d output entries by the finite certificate of Section 4.
Each arc chooses one field constant or one of d distinct
variable names, with each name used on exactly one arc.
Guess l evaluation points for the named variables. This
involves only a function of h. Simultaneously solve the
transfer equations at all points, with the same constant
choices, requiring that each homogeneous system have only
the zero solution. Check the denominator and monomial
determinant tests at the outputs.

For explicit implementation on a nice tree decomposition,
introduce each arc once. Store the used names, guessed boundary
vertex values for all input responses, and partial incoming
sums. Add contributions at arc introduction and sum them at
joins with agreeing values and disjoint names. At forgetting
a vertex require its equation. Keep terminals through the root.
For each evaluation separately also store the subspace of
possible homogeneous boundary values and incoming sums, and a
bit for a nonzero internal solution projecting to zero boundary
data. These are determined for a fixed partial weight choice:
at joins take the direct sum with equality on common values,
then add sums. At forgetting impose the homogeneous equation
and project. Update the bit if a child bit was set or if this
linear projection on the allowed data has a nonzero kernel.
Introductions just append free values with zero sums or update
sums invertibly. At the root impose all remaining equations
and require zero kernel and an unset bit. Tables retain all states
and back pointers. All dimensions, field sizes and evaluation
counts in this search are bounded in h. This avoids a power
of N depending on the number of variable names.

Take the maximum successful d. By Sections 4–5 this is the
original image dimension. The d-variable slice has the same
image closure as the original, by containment and dimension.
Restore deleted arcs at zero for this slice. Group sites by
d, the chosen output subtuple, and the actual rational
functions of the slice over the prime field, with variables
ordered by name. There are only f(h) possibilities by the
degree bound. Coefficient arrays can be computed by small
grid interpolation of the cleared determinants, with no
division at singular points. Within a type the initial map
g0 and its irreducible image closure are common.

## 6. Restoring all matching minors

Work in a larger finite field F of the same characteristic.
First find a simultaneous numerical point for the original
required minors, before pivot normalization. Process the
minors one at a time, also requiring each pivot entry nonzero.
For a new minor take a point supported on a witnessing
permutation. Move along the affine line from the current
point to this new one. All previous tests are nonzero at
the first end, the new test at the second. Try more values
than the sum of their degrees to preserve all processed
tests. Normalize rows at the end.

Now move only the frozen parameters of the slice along a
line toward their entries in this numerical point. Preserve
the slice evaluation determinant with denominators at its
original l points. Also require every matching minor nonzero
at the d free coordinates of the numerical point. The first
test succeeds at line parameter zero, the others at one.
The same degree argument works with polynomially many field
values. We obtain a new map g_i per site, still dense in
the common image and with every required minor a nonzero
polynomial in the d remaining variables. The degree of each
such minor is at most d, since the free names occur only once.
We have not required different sites to use the same free
coordinates.

## 7. A common value with good preimages

Write Y_i for the d independent coordinates of g_i and Q_i
for its common denominator, including the pivot determinant
det M. Let B_ij denote the required minors on this slice.
For each individual rational function w in the list

    x_1,...,x_d, 1/Q_i, 1/B_ij for every j

find a nonzero polynomial H(Y,w) vanishing on (Y_i,w).
Its degree is bounded in h. Indeed there are d+1 functions
in d variables of bounded degree. Give them a common
denominator and repeat the monomial count of Section 4,
increasing the bound if necessary. Compute a dependence
by linear algebra over F. The degree in w is positive
because Y_i is independent. Record its leading coefficient
a(Y), a nonzero polynomial. Use separate relations for the
individual inverses, so degrees do not grow with the number
of minors.

Pick a point of the common initial map g0 at which its
denominator and every recorded a(Y) for every site are
nonzero. Each pulled-back test is nonzero by independence,
with bounded degree after clearing. Choose the d coordinates
successively, retaining each test as a nonzero polynomial
in the remaining coordinates by coefficient checks. Each
test excludes at most its degree many values per step.
Call the output G*.

Here is why each site can realize G* with all its tests
nonzero. Over the algebraic closure of F let R0 be the
coordinate ring of the common image, embedded in the rational
function field of the site by its dense map. Let a be the
product of this site's leading coefficients. Over R0[1/a]
the algebra generated by the d input coordinates and all
the listed inverses is integral by the monic relations just
obtained. By [lying over](https://stacks.math.columbia.edu/tag/00GQ)
the point G* lifts to a maximal ideal of this algebra. The
residue field is the algebraically closed base field. Thus
there is a preimage with Q_i and all B_ij nonzero. This step
uses the whole common image, not just its projection to Y.

For each input coordinate the specialized univariate equation
has degree between one and a bound D depending only on h.
Every root lies in the extension of F of degree D! and there
are at most D choices per coordinate. Enumerate their Cartesian
product and test the map and all minors directly. For d=0 the
map is constant and there is just the empty tuple.

For detail on bit complexity, take a common prime p as above
and F of size p^m larger than all the polynomial trial bounds,
choosing m congruent to 1 modulo D!. Here D can be an a priori
bound from the degree counts for all groups. The size of F
is f(h) times a polynomial in the total list size. Find an
irreducible polynomial by enumeration over the prime field.
A degree D! irreducible over the prime field stays irreducible
over F by coprimality. No enumeration of this larger field
is needed. In it isolate distinct roots of a polynomial by
taking the gcd with X^q−X using modular powering, q the larger
field size. Split the resulting linear factors by absolute
traces of basis multiples of X, trying the p prime-field values
by gcd. The trace pairing is nondegenerate, so every distinct
pair is separated. Field operations have the claimed bit cost.
This finishes the synchronization lemma.

## 8. Avoiding the exit list

**Second theorem.** Suppose that in each internal U–V graph
deleting a specified set of at most a vertices leaves a planar
graph. Then the running time is

    f(h+a) poly(N)

without any exit bound. Hub incidence, reds and the exterior
remain arbitrary. The method can be chosen separately per
group, so earlier exempt sites need no such deletion set.

Here is a more general sufficient condition. For each candidate
plan one can construct a list of field assignments on the
allowed positions of [A,D] hitting the required minors:
for each such minor **at least one** assignment makes it
nonzero. Assume the list size and construction time are
parameter times polynomial, over a small field as below.
There is no requirement to enumerate the minors. We may keep
plans even if no paid exit set exists, since this does not
affect the decoding argument.

### From separate hits to simultaneous hits

Append one point making all designated pivots nonzero.
Interpolate entry by entry through the list, at distinct
scalars. Each required determinant and each pivot is a
nonzero polynomial in the interpolation parameter of degree
at most the number of rows times the enlarged list length.
Evaluate at an element of higher degree over the coefficient
field. This preserves every test at once. Normalize the pivots.

In Section 6 use another extension element for the line
parameter, of degree higher than the degree bounds for any
one test there. These bounds are at most the number of
parameters times a function of h, by the individual-degree
bounds. The slice evaluation certificate and all desired
determinants therefore survive without listing the latter.

In Section 7 compute relations only for the input coordinates
and the inverse of Q_i. The relations for the inverse minors
still **exist** with the same degree bound. To avoid every
leading-coefficient zero, even those not computed, evaluate
the initial map at

    z, z^(C+1), ..., z^((C+1)^(d−1)),

where C bounds the degrees of all individual cleared
pullbacks, including the denominator, by a function of h.
Use an element z of degree greater than (C+1)^d over the
field of all the perturbed slice coefficients. Distinct
monomials give distinct exponents, so every nonzero test
survives. For d=0 simply use the constant map.

No search among preimages needs the missing minor tests.
In fact every preimage with Q_i nonzero is good. Multiply
each formal relation H(Y,1/B_ij)=0 by B_ij to the degree
in its last variable. This gives an identity wherever Q_i
is nonzero. If B_ij vanished there, the leading coefficient
would vanish at the target. Solve for the input coordinates
and check just Q_i and the full output equality. Existence
follows as before.

Here field elements may have **polynomial** bit length,
rather than logarithmic length. For a concrete common tower
choose an odd prime l larger than D and the prime lower
bounds in Section 5, then a prime divisor p of 2^l−1.
The order of 2 modulo p is l. Choose c in the prime field
whose order has the full l-part of p−1. The polynomials
X^(l^s)−c are irreducible: a root has order with l-part
l^s times that of p−1, so its field degree is divisible
by l^s since

    ord_l(p^j−1) = ord_l(p−1) + ord_l(j)

where ord_l denotes l-adic valuation. This equality follows
by binomial expansion for a factor l and a geometric sum for
factors prime to l. Take nested fields using compatible powers
of these roots. Use an initial field large enough for the
lists and grids, then degrees increasing by powers of l
above the respective bounds. Only constantly many stages
are needed. Degrees overshoot by at most a parameter factor
at each stage. The final degree over the prime field is still
coprime to D!, so the trace splitting argument applies.
Only the initial small field has to be enumerated.

### Planar cores and arbitrary extra rows and columns

First give the planar part polynomially bounded nonnegative
integer weights with nonzero alternating sum on every simple
cycle. This is the planar isolation idea of
[Datta, Kulkarni and Roy](https://arxiv.org/abs/0802.2850).
For each connected component orient edges from one side to
the other. Prescribe circulation one around each bounded
face and the balancing value around the outer face, using
consistent boundary orientations. Route these demands on
a spanning tree of the dual, setting other edge values to
zero. Each value has magnitude at most the number of faces.
Summing inside a simple cycle cancels internal edges and
gives a nonzero circulation. A uniform shift makes weights
nonnegative without changing alternating sums.

Use an indeterminate raised to the edge weight at each
allowed core position. Every support-feasible square minor
has a unique minimum term. Two minimum matchings would
differ on alternating cycles, each of which could be flipped
separately, forcing zero alternating sum. Hence the minimum
coefficient is a unit in any characteristic.

There are at most k=a+h special rows and columns together,
including the hub columns. Guess which of them are in the
minor and how the witness pairs special rows to special
columns. Freeze these pairs as isolated unit entries,
zeroing other entries of their rows and columns. Set all
remaining special-to-special entries to zero. For each
remaining special column with allowed ordinary row set I,
offer **all k choices independently** of the form

    sum over i in I of z^(ij) e_i,       j=1,...,k

with distinct positive row indices i, and one common new
indeterminate z. Use the transpose construction for the
remaining special rows with a third indeterminate. Ignore
special indices outside the guess. The parameter factor
includes at most k^k choices for the exponents.

To prove coverage fix a true witness and the corresponding
guess. Initially place units at the remaining special
incidences of the witness. Expansion leaves a feasible
planar minor, giving full rank. Hold the ordinary columns
fixed, including their special-row entries. Modulo their
span inside the target square matrix, the dimension is at
most k. For each special column separately project the
allowed unit vectors to this quotient, ignoring indices
outside the target. If their rank is s, the first s offered
vectors span them over the enlarged function field. Indeed,
use coordinates on their span and expand the determinant.
The greedy basis in increasing index order is componentwise
at most every other ordered basis by prefix ranks. For any
one basis the unique minimum exponent pairs its indices in
reverse order with 1 through s. The greedy basis therefore
gives the unique global minimum with nonzero coefficient.
The assertion includes s=0.

Multilinearity now preserves nonsingularity for some joint
choice of columns. Hold them fixed and do the same for the
special rows. Their variable positions are disjoint from
those of the special columns. There are just three scalar
indeterminates of polynomial degree. A full grid larger
than each individual degree gives the required hitting
list. This argument does not infer anything about the signs
of equal-weight matching terms on the whole graph.

## 9. Why a list of sparse trees can be too large

Consider pruning the internal blue graph while keeping all
free singletons. Measure excess by the sum, over negatives,
of their positive degrees minus two. This is nonnegative
term by term. Prunings of zero excess are subdivided trees.

For n≥5 start with positives 1 through n and negatives

    H seeing 1,2
    N_j seeing j,j+1,j+2 for 1 ≤ j ≤ n−2.

Add four positive leaves a_j with private negatives D_j.
Each D_j also sees its corresponding anchor in (1,n−1,1,n).
Take red edges a_1 a_2 and a_3 a_4. Five hubs have just
one neighbor each, respectively H and the four D_j.

Any core positive can be the free singleton. Match H to
an available member of 1,2, then assign the remaining
ordered positives to the N_j. The j-th lies between j
and j+2. For a leaf singleton send its negative to the
anchor and proceed as for that core singleton. In the
paid state use all five hubs and both reds. Every exit pair

    X_i = {i,i+2},   1 ≤ i ≤ n−2

works. In fact these exits force the mate of N_j to be j
for j<i, j+1 for j=i, and j+2 for j>i. Start on the left
at 1 for the prefix and on the right at n for the suffix.
The middle assignment is then forced.

A single pruning supporting s different X_i must retain
all three incidences of N_j at each of the s−2 intermediate
indices in the sorted list. Hence with excess at most b
it can cover at most b+2 such pairs.

To multiply the obstruction take g copies, a new positive
z, and one new negative per copy adjacent to z and a fixed
positive in that copy. Give each new negative its own forced
hub. Freeing z uses one singleton per copy. To free a vertex
in one copy, match its connector to z instead. In the paid
state prescribe z and one X_i per copy as the exits.
There are 6g hubs and 2g reds. If a pruning has total excess
at most b, the arithmetic-geometric mean bound gives at most
(2+b/g)^g tuples per pruning. Covering all tuples needs at least

    ((n−2)/(2+b/g))^g

prunings. Thus even a bound on pruning excess depending only
on the hub parameter cannot give a small universal list by
this method. The argument requires preserving specified exits.

For perspective the single copy originally fails the crossing
test at N_1. There 1,n−1,n are in three different classes:
delete any two of them and match H and N_2 through N_(n−2)
in order. Each leaf has the class of its anchor there.
Deleting just the incidence from N_(n−2) to n−2 makes
the reds compatible while keeping all X_i. The singleton
argument still works, since the last available core positive
is at least n−1 after assigning H. At any other core negative
the last two positives now have the same class, forced by
the last degree-two row. At that last row, 1 and n−1
are in the same class since H and N_1 through N_(n−3)
need n−2 distinct positives among 1 through n−1. At a
private row the other red does not cross, as removing two
of the other leaves would leave its own leaf isolated.
The lower bound therefore concerns the small-excess approach
specifically.

## 10. Scope of the checks

The [companion program](fibers.py) exercises finite-field
synchronization on full-image linear slices at (t,r)=(5,2)
and (7,3), including split duties. It checks accepted bases
against independent matching, tests a quadratic fiber requiring
a field extension, and verifies the forced incidences of
Section 9 for n from 5 through 11. It also tests all feasible
square minors of a six by six example with two exceptional
rows and two exceptional columns. It
does not implement the general width reduction, the full
slice search or the polynomial parity algorithm. The proof
uses the cited prior reductions. No proof assistant was used.
For unbounded x the list of required minors can have size
N^Ω(x). Outside the classes in Section 8 a uniform way of
hitting the minors with few assignments remains open here.
