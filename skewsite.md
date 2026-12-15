# Factor-critical expansions inside a neutral blossom

In [pricecore](pricecore.md) a neutral target has a bipartite
assignment at its core. Each negative vertex needs exactly
one incident edge. Here we allow **each such vertex to be
replaced by an arbitrary factor-critical graph**. Several edges
can enter the replacement, including at vertices with different
neighborhoods. There is no bound on its size or number of ports.

This gives a nested case of the upper blossom problem. The
method uses a fixed alternating form that must survive with
all its signs, a symbolic version of linear delta-matroid
parity, and a coordinate restriction for quadratic observations.
Section 7 gives a formulation using ordinary matching
deficiencies for sites with arbitrary blue interiors.

## 1. Theorem

Use the zero-level problem of [pricecore, Sections 3–5](pricecore.md#3-levels-and-supplies).
Here is its input independently.

* There is an ordinary zero-cost exterior graph on outside
  vertices and the positive vertices U of disjoint sites.
  A list of h supplies has to be used once each. A supply
  can choose among prescribed neighbors at zero cost.
  Its role is specified: ordinary exterior (including U),
  negative, or middle. One may guess these roles.
* At a site, V indexes disjoint odd factor-critical graphs,
  called blocks. They have zero-cost edges and are accessible
  only from U of that site and negative supplies. Each
  incidence specifies an actual block vertex and costs zero. We have
  |U|=|V|+1. With each block shrunk to one marker, V can
  be matched to U leaving any prescribed singleton free.
* A middle set W has a zero-cost perfect matching. Edges
  within W, from U to W and within U may have nonnegative
  integral costs. Middle supplies can meet W. There are
  prices on W summing to zero with price sum at least twice
  edge cost within W. With price q≥1 for U and the middle
  supplies, the same inequality holds for all the other
  priced edges. Use a common upper bound Q on q over sites.
  No other edges are present.

**Theorem.** The full cost spectrum with witnesses is
deterministically computable in f(h+Q) poly(N) time on this
input of size N. With W empty and unit internal red costs
this extends the flat-star result of [germparity](germparity.md).

Consequently the theorem of pricecore still holds if, in
its zero-level targets, any negative vertices are expanded
as above with arbitrary choices of incidence endpoints.
Use the supplied certificate on the shrunk graph. For this
corollary K denotes the maximum on the shrunk graph. It is
also an upper bound on the expanded graph: every extra pair
of contacts at a block of price −q spends another 2q in
the price sum, while its internal edges cost zero. More
explicitly, summing the old inequalities over the chosen
edges outside the blocks counts that negative vertex once
per contact, and each top odd set is still crossed an odd
positive number of times. The shrunk optimum lifts by
factor-criticality. The same summation justifies the
crossing budget, and contractions of other sets can use
their tables. When testing external extendibility for an
unexpanded contracted set, use the expanded complement,
so the table bound uses the expanded maximum. In the
price-level algorithm a negative port in a zero-level
target still needs a strict input from outside. The extra
contacts internal to the target are handled here.

We do not treat arbitrary descendants of arbitrary price,
nor arbitrary expansions in the positive-level projections.
This is not a general polynomial algorithm for Exact Matching.

## 2. What to remember about a block

Guess the groups of negative and middle supplies T,L and
the disjoint pools of possible receiving sites as in pricecore.
In a site receiving no such supply the markers must each
consume at least one U. Since the consumption is odd and
there is only one extra U, every block takes one. W uses
its internal matching and the remaining U exits. Any U
can play this role.

In an intended receiver put t=|T|. If block v receives
an odd set H_v of at least three contacts call it active.
The U positions not used for blocks obey

    #positions + sum_active (|H_v|−1) = t+1.                    (1)

Positions include ordinary exits X and all U endpoints of
internal U–U and U–W choices. In particular only boundedly
many blocks can be active. Total costs are bounded in h+Q
since W matchings on the affected sites use at most t+1
U endpoints plus the assigned middle supplies, and W has
price sum zero.

Use the products of [sparebox, Sections 1–2](sparebox.md#2-covering-the-entire-spare-set)
on U together with T as supplies to the blocks. To be
explicit, guess projected cut profiles for positions and
for the proposed active contacts. Require the simultaneous
linkage tests with every omission of one contact per active
block, including **all** unused positions in every test.
Choose distinct actual blocks and actual exposable contact
sets by matching the requested profile groups to blocks.
At a block a dummy per profile tests internal feasibility.
Use the U profiles for internal edge choices and for W
dummies as in [pricecore, Section 4](pricecore.md#4-target-plans-at-a-fixed-level).
Keep actual U names except for the ordinary exits, whose
profiles specify only a domain. Try the bounded costs and
retain one middle witness per cost. Positions and roles
can be ordered. As usual when only one position is required
there is no distinctness test between positions.

Every true solution has a mask preserving all these tests.
The tests guarantee completion for the actual X of this
solution after any of the above substitutions. More
precisely, with the unused tuple fixed, the grouped Hall
argument of [fermionoid, Sections 5–6](https://github.com/fermionoid/deterministic-exact-matching/blob/a132240afc67a787dbfc060a083f95cf2a95f1c7/research/cut-covers.md)
as used in sparebox permits **at most one replacement**
in each proposed H_v. This follows by comparing an exposure
of H_v with a singleton matching at an alternative port and
using the alternating path to assign its replacement location.
All other blocks take one contact. Thus for each listed plan
we need retain only the following feasible exposures at a
designated active block:

* every singleton,
* the chosen H_v and every feasible one-position replacement.

The number of listed plans is f(h+Q)(1+log N)^f(h+Q)
per site. Use a common guessed index in a pool. Split the
chosen middle matching against its zero baseline into paths
only **after** choosing the witness. Together with direct
internal U–U choices these give pair duties on U, single
duties on U with an L supply, and duties between two L
supplies. Refine the pool by the same ordered duty pattern
and individual costs. Any subset of duties may be performed
at a candidate. This is the path argument of pricecore.
The proposed active block sets are only completeness
certificates. We will allow any behavior justified by the
actual support when decoding a nonsingular matrix.

## 3. The alternating form

Work in sufficiently large odd characteristic depending
only on h+Q. At a designated active block choose a numerical
skew matrix supported on its graph whose principal minors
complementary to **all listed feasible exposures** are
nonsingular. There are polynomially many requirements per
block with parameter factor. Each has a point supported
on a witnessing matching. Successively move on the line
from the current point to that point, preserving all earlier
requirements by avoiding roots of the determinant product.
A common extension field of size larger than the sum of
degrees suffices. It can be constructed by enumerating
monic polynomials up to the needed degree and testing
irreducibility, with parameter times polynomial cost.
No extension-field enumeration is used in the width
algorithm of germparity.

The matrix has nullity one, with every kernel coordinate
nonzero by the singleton minors. Scale on both sides by
the diagonal of a kernel vector to get C with row sums
zero. Attach the block to the column names U and T by a
matrix Y of separate generic weights on allowed incidences.
Use C/λ internally for an independent scalar λ per designated
block. Replace one row basis vector at index o by the
all-ones vector, and make the same basis change on columns.
The new marker row on the names is the sum of the rows of Y.
Pivot out the remaining block vertices. With the convention
that the block-to-name rectangle is Y, the result on the
names adds the skew form

    λ Y_rest^t (C_rest)^(-1) Y_rest,                             (2)

where rest omits o. This is a Schur complement. An undesignated
block can just use a marker with generic incidence entries,
since we allow it only one contact. Such a contact extends
by factor-criticality.

Thus the marker equations [A,D] on U,T still have generic
entries (some are sums of independent variables). Keep the
coordinates of [pricecore, Section 5](pricecore.md#5-parities-at-zero-and-transversals-above-zero),
including the common matrix G of planned U pairs. Rank G
is still the number of pair duties: in a feasible assignment
retain just one contact per block. The markers can be matched
avoiding every duty endpoint, even if some T columns now go
unused. The kernel can therefore take arbitrary values at
those endpoints. Equivalently the rows (1,z_u) there are
independent. Filter failed plans by this ordinary marker
test. The other singleton and marker rank checks are
unchanged.

Take the quotient of the name space by all marker rows
and the common rows G supported on T. For each pool this
leaves one slot e_i per candidate and the shared tail
space on T modulo the row span of G. The actual name
images are

    u0 ↦ e_i,     u ↦ −y[u] e_i − [R[u,:]],     a in T ↦ [e_a].

Use these **actual** images to push (2) into the quotient
by congruence. Only for individual exterior and duty columns
may we discard nonzero scalings. Sum the pushed forms as Ω.
Each contribution is supported on one slot and the bounded
tail space, with no slot-to-slot entries.

Let B consist of the exterior and duty columns in pairs as
in pricecore, including ordinary units for outside vertices,
single-duty slots and so on. Seek a union J of pairs with

    [ Ω       B_J ]
    [ −B_J^t   0  ]    nonsingular.                             (3)

This uses a fixed form. Treating an arbitrary wedge
decomposition of Ω as optional pairs could lose cancellations.

### Why (3) works

Unquotient by adjoining the independent relation rows and
their opposite columns as extra skew indices with zero
mutual entries. Nonsingularity is equivalent by changing
basis to put the relations in unit positions and expanding.
Likewise undo the pivots in (2). Each selected ordinary or
port column now consumes its actual name, with collisions
giving zero. For a U-pair duty with first endpoint p chosen
at i, subtract its marker combination from the common
row on T and perform the corresponding column operation.
As in pricecore this kills its T entries and leaves only
the other endpoint q after p is consumed. Expand there.
This uses only marker rows, which have no internal
skew interaction with the eliminated vertices. It works
also when different candidates pay different duties.

The remainder undoes the marker basis changes to give
an actual skew matching matrix on the remaining support.
A nonzero Pfaffian supplies a matching, found by ordinary
matching. Reinsert the paid paths. For completeness pay
all duties at the intended receiver. All other candidates
have exactly one exterior exit and no paid paths. In the
polynomial after (2), set **all λ of nonreceivers to zero**.
This is a constant-coefficient test, performed before
undoing their block pivots. It leaves just the marker rows
there. Without this step two extra T contacts could go to
a nonreceiver. Its remaining |V| vertices of U must now
all match markers there, forcing one contact per marker
and no T. Expansion thus
factors out the singleton blocks of those candidates,
leaving the receiver with the full T. At the receiver
the incidence variables distinguish assignments. For a
fixed assignment its coefficient factors into internal
Pfaffians, nonzero on the witnessed exposures by construction.
The same holds at the other candidates. This proves
nonvanishing provided that each site's own generic inputs
embed individually. No independence across sites is needed
for this direction. The construction of this joint field
and its tests is given below.

## 4. A symbolic delta-parity lemma

This section just needs columns e_i+v with k tail coordinates
and a form

    Ω = sum_i λ_i Ω_i,

where each Ω_i is supported on one slot and the tails, or
just the tails. We may group together contributions at
one slot by factoring out one independent scalar and
retaining relative scalars in the coefficient field.
Alternatively allow a bounded number of summands per slot,
as here. The λ variables are independent over the field
of all columns and coefficients. Assume access to polynomial
zero tests in a bounded number of individual column tails
and individual Ω_i entries, of bounded degree, with bounds
depending on the parameters. We show this suffices to solve
(3) in parameter times polynomial time.

Use [Geelen, Iwata and Murota, JCTB 88 (2003), Section 5](https://www.math.uwaterloo.ca/~jfgeelen/Publications/deltamatroidparity.pdf#page=10),
abbreviated GIM. We use their even delta-matroid search
over a field, with one augmentation at a time. Use the
full matrix of (3) with all options, adding an isolated
zero mate for each ambient index. Twist the principal
nonsingular sets by the set of ambient indices. That is,
a feasible set F is a symmetric difference of the ambient
set with a principal nonsingular set Y. A union of pairs
is feasible precisely when (3) is solvable: zero mates
cannot be in Y so all ambient indices must be in Y.
Reject odd ambient size. Start with F the ambient set.
The fundamental skew matrix for each new search is the
original matrix pivoted on Y. Recompute from that description.

### Sparse part of a principal pivot

Except for entries incident with the k tails, the initial
matrix consists of disjoint constant stars: a slot center
and all its option copies. In Y take one center-leaf pair
for each center present with at least one of its leaves.
Their principal matrix is a direct sum of unit skew pairs.
Pivot them first. Off the tails this simply recenters the
stars at their chosen leaves, with possible sign changes.
The remaining indices of Y away from the tails have zero
mutual submatrix. Thus at most k of them remain, since
the remaining principal pivot is nonsingular. Pivot those
indices and the remaining Y tails, at most 2k indices in all.

The result is a constant star forest S plus a matrix L of
rank O(k): before the last pivot the perturbation touches
only k rows and columns, and pivoting on 2k indices changes
their rows and columns plus a Schur update of rank at most
2k. Computing any bounded number of entries uses bounded
arithmetic and boundedly many original data, apart from
a common tail-by-tail sum in the first pivot. This follows
also by direct elimination: each off-tail index interacts
with at most one of the pivoted star pairs. On the tails
each pair contributes the wedge of the selected leaf tail
and the slot's skew row, up to sign. Including the original
tail block gives a sum

    Z = sum_i λ_i Z_i

of k-by-k matrices, each obtained from bounded data. The
pivots are ordinary principal pivot transforms throughout.

### The search cannot build a long dependence chain

Here is the point specific to GIM. In a search its matrix
only grows by transforms. A new transform with bud b and
tips p,q represents, up to sign, the direction

    t = A(b,p) e_q − A(b,q) e_p,

where A is the current bilinear pairing. Both coefficients
are nonzero. The tips are original indices, while b may
itself be a transform. Thus a direction depends on a
single chain, through its bud.

Along this chain in forward order bud scan numbers strictly
increase. The lines of the two tips of each step were first
reached at that bud's scan. To spell out the search facts
being used:

* In Search Step 3 the tips of a degenerate transform are
  the two ends of a fresh line. In Blossom Step 1 with
  coincident bases, the successors of b on the two paths
  are the first entries into different child blossoms.
  The steps crossing maximal blossoms along these paths
  are original growth steps. Initially this holds by
  construction. A blossom joins the suffixes into one
  block, leaving interblock steps of the prefix unchanged.
  In the coincident-base case the two entries were made
  from b. This is also the first-scan labeling used in
  GIM Claim 5.1 and the proofs of Claims 5.7–5.9.
* Neither endpoint could have met an earlier scanned
  vertex, by Search Step 3 (compare Claim 5.8, using
  the mate for the degenerate case). New transforms are
  labeled before their own scan and after the scan has
  begun at their bud. Thus the two-name supports at
  different steps are disjoint. The initial original
  bud is from a source or an already reached line.

Call a step exceptional if L evaluated between its bud
direction and either tip is nonzero. Choose one such tip
at each exceptional step. On any m of these steps join
an earlier step to a later one if some index of the earlier
bud support is adjacent in S to the later chosen tip.
There are at most 3m such edges: each bud uses at most
two indices, the bud supports are disjoint and the chosen
tips are distinct. Orient each star edge from a bud index
to a chosen tip and charge it to its leaf, counted at
most once in each role. Thus the graph has an independent
set of size at least m/7 by successive low-degree deletion.

On those rows of bud directions and columns of chosen
tips the L matrix is triangular with nonzero diagonal.
Above the diagonal both the full pairing and S vanish,
by the scan order and independence respectively. Hence
there are at most 7 rank(L) exceptional steps. Three
consecutive nonexceptional steps are impossible: starting
at a tip of the last one and tracing nonzero star pairings
backwards would give a simple three-edge path in S, since
both tips at every step have nonzero pairing and the
successive supports are disjoint. Consequently the **whole**
chain has length O(k+1). There is no need to detect its
exceptional steps. Every search test now uses boundedly
many entries of the fundamental matrix. The GIM search
and augmentation theorem bounds the other work polynomially.

### Testing an aggregate without listing monomials

Keep the independent scalars of all explicitly mentioned
summands in a query. For the others choose a maximal
independent subfamily of the actual Z_i over the coefficient
field, by growing a basis using bounded determinants. It
has size at most k². Replace their sum by the generic
linear combination of that basis with fresh variables.
This preserves all polynomial identities in Z with the
explicit data: the omitted sum ranges densely over exactly
that span. The argument works query by query for the same
original symbolic instance. Clear denominators and compare
coefficients in the bounded list of scalar variables.
Nonsingularity of pivot denominators is preserved as well.
Thus only the stated bounded tests are needed. This proves
the lemma.

## 5. Sparsifying a bounded tuple of quadratics

A single Ω_i can depend on incidences at an arbitrarily
large block. We need the following elementary image lemma.

Let f be d polynomials of degree at most two on n variables
over a field of odd characteristic. There is a coordinate
subspace of dimension bounded solely by d on which the
Zariski closure of the image is unchanged. Moreover the
subspace can be found in g(d) poly(n) operations using
only zero tests of bounded degree on boundedly many input
coefficients. Work over the algebraic closure when discussing
images. Write Q(α) for the symmetric matrix of the quadratic
part of the linear combination with coefficients α.

### Preserving low ranks

Choose R_0=d+1 and R_(j+1)>2(dR_j+d)+d for j=0,...,d.
Set H=d R_(d+1)+d+1. With d independent formal coefficient
tuples stack the matrices Q(α_i) vertically, followed by the
d fixed linear coefficient rows. Restrict columns and the
row indices of every square block to a common set I.
Retain the fixed linear rows. We want all ranks truncated
at H preserved for **every** substitution of the parameters.
Do the same for one Q alone without the linear rows.

Start with I empty. For every order up to H store the span
of the minors as polynomials in the formal tuples, separately
for the two constructions. Enlarge I by one or two indices
whenever this increases a stored span. The number of increases
is bounded by the sum of the corresponding monomial counts.
Each round examines O(n²) extensions with bounded matrices.
Independence is tested by bounded minors of coefficient
arrays. At termination suppose some specialization has
restricted rank r below both H and full rank. Augment an
invertible r-minor by one row and one column using a nonzero
Schur entry. At most two new indices suffice. This contradicts
span stability at order r+1. The construction also works for
r=0.

### Why the image survives

Among the d+1 successive gaps there is one where the span
of coefficient tuples with rank at most R_j does not grow
on passing to R_(j+1). Choose a basis of that span from
such low-rank tuples and complete it to a basis of output
combinations. Let E be the linear forms spanned by the rows
of their low-rank matrices and by **all** original linear
terms. Its dimension e is at most d R_j+d. The stacked
test preserves this dimension on I (pad by zero tuples).
Thus the linear map of evaluations of E has the same
range on I as on the whole domain. Each low combination
factors through these evaluations, since its quadratic
matrix is symmetric and annihilates their common kernel.

For each fixed evaluation of E, the remaining combinations
have dense image in their entire output space, on both
domains. Indeed every nontrivial combination of their
quadratic parts has rank greater than R_(j+1) before
fixing E, even on I. Restricting to the direction kernel
of E loses at most 2e in rank. On the resulting affine
fiber a fixed projective combination therefore has
vanishing gradient on a set of codimension greater than
d, or nowhere. Varying it over a projective space of
dimension less than d cannot cover the fiber, by the
dimension bound for an incidence variety. The gradients
are generically independent. This implies algebraic
independence also in odd positive characteristic: a
least-degree relation over the algebraic closure cannot
have all partials identically zero, since then it is a
p-th power. A nonzero partial cannot vanish on the image
by minimality. Differentiation gives the contradiction.
For no remaining combinations the claim is vacuous.
This proves equality of image closures.

## 6. Computing the required identities

Here we detail how Section 5 fits the two slices and the
common implicit branch of [germparity, Sections 4–6](germparity.md#4-a-common-field-for-all-searches).
A bounded quantity below depends only on h+Q.

### The first slice

Use independent aggregate marker entries to find the first
slice for G exactly as there. To realize the slice in a
designated block, put an aggregate entry on just one allowed
incidence for that name and set the others to zero. The
generic variables of that block are still **all** the
individual Y entries. In particular we can leave the raw
marker pivot variable free in the large field, with center
one. For ordinary markers either use the same convention
or normalize one matched entry to one. Thus the first slice
uses boundedly many live raw variables with the same prime
field types as before.

For clarity the branch fixes the independent subtuple
of G at its value on the common slice with live variables
b, perturbs every frozen raw input independently at each
site, and solves for the live variables at that site.
The bounded-degree Jacobian argument of germparity gives
a unique solution at the center in large enough bounded
characteristic. The other G coordinates agree by their
simple-root relations. Each site recovers its independent
output tuple and all its private perturbations and hence
keeps its full generic field. The independent λ variables
are adjoined separately.

### A dominant second slice

For each involved site in a bounded query observe the raw
y,R rows required by the queried columns and the plan,
and the individual coefficients of (2) after passing to
the kernel coordinates **before** dividing out G. Omit λ.
There are only boundedly many designated blocks at that
site. Call the combined tuple H. It contains all needed
data and is regular at the center since the marker pivot
matrix is invertible there. Port denominators for individual
exterior columns will be cleared before testing.

Sever the rows of **all designated markers at the site**.
Use the matching of M that normalizes the other rows.
Temporarily let each positive matched to a severed row
be an additional input, alongside u0 and T. For each
name u write a_u for its row of responses in these free
coordinates, using the kernel signs. These are ordinary
directed transfers in the unsevered network. Input rows
are units. The remaining raw variables Y of the severed
rows are independent of this network.

For a designated block form rows

    Z_b = sum_u Y[b,u] a_u.

To reinstate all severed equations it suffices to know
the linear row sum of Z for each block. To reinstate the
skew parts it suffices to know

    Z_rest^t (C_rest)^(-1) Z_rest

for each block. Indeed solve the bounded system of marker
row sums for the extra inputs, substitute into the needed
a_u and apply the same substitution by congruence to the
skew matrices. This solves the original equations and
computes H as a rational function of these observations.
The bounded solve is generically invertible by the original
M and the nonsingular unsevered subsystem.

Over the function field of the unsevered network these
additional observations are a bounded tuple of quadratics
and linear terms in the Y. Apply Section 5. A coefficient
of a single quadratic monomial uses only the two associated
response rows and numerical constants. Every span test in
that construction therefore uses only bounded-degree
identities in boundedly many measured transfer entries.
Such identities can be decided by the raw coordinate
slice of [fibers, Sections 4–5](fibers.md#4-certificates-for-the-dimension-of-an-image)
applied to just those rows, then bounded-variable coefficient
comparison. The numerical extension-field constants enter
only **after** computing the prime-field transfer slice.
In particular no table of width depending on the extension
field size is needed.

Keep the selected bounded support of Y and put the rest
at zero. Dominance over the unsevered function field
preserves the joint image including any required response
rows, and retains the open condition of an invertible
reinstatement. Now slice the unsevered network one last
time, observing the needed response rows including all
those in the retained support. Keep the retained Y variables
free. This gives a bounded-variable raw slice dominant for H.
It need not have exactly dim H free variables. Only
dominance and a bounded number are required.

### Uniform costs for the common branch

We recall why the finite test of germparity applies.
Cramer's rule with det M and its square gives H bounded
individual degree after clearing, with a common denominator
nonzero at the center. Interpolate between the first raw
slice and this second raw slice with one scalar s. Before
the implicit solve the cleared degrees in s are O(f(h+Q)N)
and the degrees in the bounded lists of live variables
are bounded: each free coordinate changes only one raw
entry on its own slice. Sums over the incidences of a
large block do not increase these degree bounds.

Solve the same independent-output equations at s=0 on
the same branch. This is a substitution into the private
perturbations. Conversely before solving, specialization
at s=1 gives full image dimension for H. After solving,
the first-slice live variables are still independent over
the field of s and the second-slice variables, since they
recover the independent outputs over that field. They are
algebraic over the latter field with b adjoined. Thus each
site contributes dim H minus the number of its fixed
independent outputs in transcendence degree over the field
of s and all b. The dimensions add because the second-slice
variables are private. This is the prime-kernel equality
argument of germparity Section 5 and works also for redundant
free variables. Hence exactly the required joint identities
are tested.

Finally the individual univariate relations for the solved
variables and the tensor-product characteristic polynomial
in germparity Section 6 give truncation order O(f(h+Q)N)
and a bounded grid. The relations use the original G, so
their degree bounds are unchanged. The cleared test includes
the bounded-degree H coefficients just described. Even
with extension-field coefficients the grid may lie in a
sufficiently large bounded prime field, by the polynomial
grid lemma. Choose that characteristic above all bounded
requirements before computing numerical C. The size of
its extension for C affects only ordinary polynomial-time
field arithmetic.

This completes the symbolic oracle. The number of searches,
rank checks and transfer tests per branch is parameter times
polynomial, and the projection and type choices together
cost f(h+Q)(1+log N)^f(h+Q), absorbed in the bound of
Section 1.

## 7. A corollary without specified factor-critical blocks

Here is a version for arbitrary blue interiors. A supplied
set of h exceptional vertices can have arbitrary red and
blue edges. On the remaining graph take disjoint sites with
blue graphs B_i and port sets U_i. All remaining red edges
are internal to a site with both ends in its U_i. Allow an
arbitrary blue exterior graph on the ports and additional
vertices. Put

    def(H) = |V(H)| − 2 · maximum_matching_size(H),
    δ_i = |U_i| − def(B_i minus U_i),
    g = sum_i max(δ_i−1, 0).

**Corollary.** With this decomposition the full Exact
Matching spectrum and witnesses take deterministic
f(h+g) poly(N) time. In particular h alone suffices when
all δ_i≤1. This can hold even when their sum is arbitrarily
large. No assumption about exposing each individual port
is needed.

Guess the matching internal to the exceptional set, recording
colors, and the color used at every remaining exceptional
vertex. Keep only the prescribed options. Now all those
remaining vertices are supplies, with cost already counted.
Take the [Gallai–Edmonds decomposition](repairpairs.md#1-the-exposure-matroid)
of each B_i minus U_i, writing A for the neighbors outside
the deficient part D, and C for the rest. The components of
D are factor-critical, have no edges to C and number
def(B_i minus U_i)+|A|. Use them as blocks V and take
P=U_i union A as positives. Thus |P|−|V|=δ_i. Keep C and
all remaining blue edges off the blocks in the ordinary
exterior. In particular this includes edges within P and
from P to C. Guess whether each supply goes to a block
or uses ordinary exterior edges.

### Sites handled by name

Handle sites with δ_i>1 by name. Also do so for sites
where the markers V cannot be assigned to distinct P
neighbors. Each site of the latter kind necessarily receives
a block supply: using more than one contact at some blocks
cannot remove the need to assign one per block. Hence there
are at most h+g named sites or we can reject. Guess all
block supplies T going to each named site, keeping the
remaining block supplies out of these sites.

For a named site the surplus δ_i+|T| is at most g+1+h.
Reject negative surplus. Apply [sparebox, Section 2](sparebox.md#2-covering-the-entire-spare-set)
on P union T supplying V. Its products for ordered spare
tuples can be restricted entirely to P, since T must all
be used. In the true matching the spare positions are
endpoints of paid red edges or ordinary exterior endpoints.
Guess the roles and pairing of the red positions and choose
one actual red edge for each paired choice of domains. This preserves
all the actual exterior endpoints of the true solution by
the product property. Fix just these chosen red edges and
remove their endpoints. Put the rest of this named site,
with its blue edges and assigned supplies, into the ordinary
exterior graph, deleting all unchosen reds. Any completion
is genuine. This does not require all successful completions
to use the original spare tuple.

### Sites with some, but not all, free singletons

Every remaining site has δ_i=0 or 1 and a marker assignment
without supplies. For δ_i=0 add a positive vertex with no
block incidences and a private mandatory exterior leaf.
This changes no matching choice. There is now exactly one
surplus positive at each site, and at least one possible
singleton u0. Use the algorithm above with no middle vertices
and with direct red pairs on P. With no block supply exactly
one positive must exit, since reds would require two.
At unpooled sites allow only the actually exposable
singletons, tested by ordinary marker assignment.

There are two small changes to the linear representation.
With u0 chosen at a feasible singleton, M is invertible.
For u distinct from u0 the entry y[u] is generically zero
exactly when u is not an exposable singleton, by column
replacement. Keep its actual image −[R[u,:]] as a pure
tail. If either endpoint of a pair duty has zero y,
orient such an endpoint as the second member q and use

    L = e_q^t M^(-1),       G[j,:] = R[q,:].

Then L A is supported only at q, including zero at u0.
The first endpoint is still consumed by the duty column.
Independence on the duty endpoint names proves full row
rank of G as before: each difference or singleton relation
uses a disjoint nonempty set of endpoint coordinates and
annihilates the free singleton coordinate in the kernel.
Include the zero flags in the types. Section 4 allows pure
tail columns without change, since off the tails these are
isolated vertices of the star forest. The zero flags are
generic facts, so the embedding in Section 6 preserves them.
All other steps, including the zero-scalar argument at
nonreceivers, apply verbatim. This proves the corollary.

### A computable version given just the exceptional set

After deleting those vertices, let U consist of all remaining
red endpoints. Apply Gallai–Edmonds once to the remaining
blue graph minus U. Form an auxiliary graph on U union A
and the markers of D, using **only** positive-to-marker
incidences and the red edges. Use its connected components
as sites, expanding the markers again. All other blue edges
are exterior. On a component with positives P_i and markers
V_i, the induced block interiors are disjoint factor-critical
graphs, so their joint deficiency is exactly |V_i|. Thus the
corollary applies with

    g = sum_i max(|P_i|−|V_i|−1, 0).

This is one polynomial-time choice, with no claim of
optimality. It keeps arbitrary blue wiring between positives
from unnecessarily joining the sites.

## 8. Verification scope

[skewsite.py](skewsite.py) checks the signed skew reduction
on small factor-critical blocks, the star pivot structure,
the low-rank pencil restriction and the automatic component
budget. These are local finite
checks. They do not implement the full search, symbolic
slice algorithm or parameterized solver. No part has been
verified in a proof assistant.
