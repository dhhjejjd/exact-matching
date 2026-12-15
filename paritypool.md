# Pooling several hub assignments by binary linear matroid parity

The [independent-signal example](tokenstar.md#6-a-limit-of-independent-signals)
has three hubs. Two sites can demand the same hub even though their
exit choices pass separate local tests. We keep **one column for
each actual hub**. A row operation converts a parity basis into
a matching using every hub exactly once. The same construction
allows several red edges, even if their eventual sites differ.

## 1. Result

Use the [flat-star model](tokenstar.md#1-input-and-theorem).
There are h independent hubs. In each site the positives U and
negatives V satisfy |U|=|V|+1. The blue U–V graph can cover V
leaving any one specified positive free. Hubs can use arbitrary
blue edges to negatives. The red edges are arbitrary pairs within
each U. An arbitrary exterior blue graph joins positives and
additional outside vertices. The decomposition is given.

At a negative v, put distinct positives a,b in **different
classes** precisely when V minus v can be matched to U minus
{a,b} in the internal blue graph. Section 3 proves this defines
a partition. Say a red edge crosses at v if its ends lie in
different classes. Use the following local condition.

> For each two disjoint red edges that can occur together, at
> every negative where both cross, they join the same unordered
> pair of classes.

Here "can occur together" can be tested in the whole input by
forcing the two red edges in an ordinary perfect matching. For a
purely local sufficient test, require the rule whenever the
negatives can all be matched into the hubs and the positives
outside the four endpoints. Either test takes polynomial time.

**Theorem.** The full spectrum of red counts and one perfect
matching per count can be computed deterministically in

    2^(2^O(h+1)) poly(N)

for input size N if each site satisfies at least one of the
following conditions, independently of the other sites.

* At most four hubs can be matched into its negatives.
* It satisfies the local condition above.
* It passes the earlier [universal-hub test](tokenstar.md#1-input-and-theorem).

In particular this includes arbitrary sparse three- and four-hit
sites. There is **no hub incidence restriction** at sites with red
matching number at most one, or at sites whose U–V graph is a
subdivided tree with the original vertices positive. In the latter
case the classes at v are the two sides of the corresponding tree
edge. Arbitrarily many disjoint reds and simultaneous hits are
allowed there. Section 7 allows a choice of two further parameters at the
remaining sites.

The polynomial subroutine is deterministic linear matroid parity on
an explicit matrix, as in [Gabow and Stallmann, 1986](https://doi.org/10.1007/BF02579169)
and [Hamada and Iwata, v2](https://arxiv.org/abs/2610.03030v2).
We use only binary matrices. For a matrix of full target row
dimension d with columns grouped into pairs, ask whether d/2
pairs together give a basis of the whole coordinate space. Reject
odd d or insufficient rank. Repeated copies of a vector for
different options are separate parallel elements.

## 2. Which choices have to be pooled?

A site using t hubs and r red edges has

    x = 1+t−2r

exterior exits by degree counting. Call a site paid if r>0.
Partition some hubs into nonempty labeled groups T, with a
positive r for each and x nonnegative. The intended solution uses
one paid site per group. Hubs outside the groups remain available
at sites not in the candidate pools, using only blue edges there.

As in [tokenstar, Section 5](tokenstar.md#5-enumeration-and-time),
use binary projections on site numbers to separate all sites
receiving a hub in a true solution, including those with r=0.
Guess a distinct projected value and a method for each paid group.
Only sites of the specified value passing all further tests for
that group enter its pool. Reject empty pools. In the true branch
all pool members other than the intended payer have a free
singleton and use no hub.

Use the ordinary graph construction of tokenstar for x=0,1.
Those cases have no peeling and require no special condition.
Also allow its full construction on pools passing its universal-hub
test. The remaining groups have x at least two. If t is at most
four, this forces r=1. We now treat x at least two with a single
red, or with any number of reds satisfying the local condition.

For each candidate prepare a plan E of r disjoint red edges,
ordered and oriented as (p_j,q_j), 1 ≤ j ≤ r. The plans at
different candidates need not have the same endpoints. Section 6
gives short lists of plans retaining every true set of exits.
Require the crossing condition for every pair in the plan. A
replacement plan preserving a true set of exits is itself
realizable in the original perfect matching, so this direct
check is safe even with the whole-input definition.

## 3. Simultaneous binary normalization

Work first over a rational function field of characteristic two.
Let A have rows V, columns U and a distinct variable at each
allowed internal blue incidence. A square minor is nonzero
exactly when its support has a matching covering its rows and
columns. Here different permutations give distinct monomials.
We will use no such inference after variables are identified.

Every one-column deletion of A is invertible. A kernel vector
therefore has no zero coordinate. Scale the columns by its
coordinates, making the kernel the span of the all-ones vector.
All square minor zero patterns are unchanged.

For v in V take a solution z to A z = e_v. Deleting row v
gives kernel spanned by 1 and z. Its square submatrix omitting
columns a,b is nonsingular exactly when z_a and z_b differ,
by checking the kernel vectors vanishing on a,b. This proves
the partition rule, including transitivity of equality.

For each planned pair let l_j be the unique row with

    l_j A = e_(p_j) + e_(q_j).

Such a row exists since the row space consists of vectors of
coordinate sum zero. Its v-entry is z_(p_j)+z_(q_j). All
nonzero entries in this position over the different j agree
by the crossing condition. Multiply row v of A by that common
nonzero value, or leave it alone if none occurs. The coefficients
needed at v are now exactly zero or one. Thus the binary matrix

    L[j,v] = 1 if edge j crosses at v, and 0 otherwise

satisfies, for the scaled matrix A,

    L A[:,u] = b_u,                                           (1)

where b_u is the unit of the edge containing u, or zero if
there is none. Crucially this particular solution of (1)
preserves **all** square minor zero patterns of the generic
matrix. No rational functions have to be computed. The algorithm
uses the partition tests to obtain L.

For each u, take the affine system over the binary field consisting
of (1) and the prescribed zero positions in that column.
One solution and its translates by individual kernel basis
vectors form a list of at most |V|+1 alternatives. Their linear
span over the extension field contains the scaled generic
column. This follows by ordinary elimination over the binary
field. Each alternative itself satisfies (1).

## 4. One explicit parity instance

Represent an ordinary matching vertex u by a private unit s_u.
Represent an ordinary edge uv by the pair (s_u,s_v). A full
basis covers every such coordinate exactly once if no other
columns touch it. This includes the ordinary graph gadgets
from Section 2, vertices outside the pools and their blue
edges. Keep the exterior edges, giving the positives in the
new pools their own units too.

For one new pool use the following additional coordinates.

* A slot unit s_a for each hub a of T.
* One unit d_j for each red duty j.
* A separate row block V_i for each candidate i and one shared
  block of r extra rows, denoted by G.

For each hub a guess a binary r-vector g_a. A site can enter
the pool only if a sees some negative v there with L_i[:,v]=g_a,
for every a. The true payer can use the labels of its actual
hub neighbors. All vectors below in the V_i and G rows have
zero entries in the slot and duty coordinates.

1. For each positive u of i and each binary alternative in
   Section 3, pair s_u with this column supported on V_i.
2. For each duty j and each candidate i offer the pair
   (d_j, s_(p_ij)).
3. For a hub a, pair s_a with a column having g_a in G and
   one unit in **each** block V_i at a neighbor with label g_a.
   Fix one default allowed neighbor per site. Offer the default
   stack and all stacks changing just one site. There are only
   polynomially many alternatives. Their span contains every
   simultaneous stack by adding the desired differences to
   the default.

Pools use disjoint extra coordinates. A pair of incident slot
units and a pair involving a matrix column are handled by the
same parity algorithm. There is no need to guess the sites
chosen by the duties.

## 5. Decoding and completeness

In a full basis, every slot and duty unit is used exactly once.
In particular each red duty chooses one site, say i(j). Delete
the unit columns in these private coordinates. The remaining
columns in the V_i and G rows of each pool form a square
invertible matrix. There is one column per hub and one per
positive not used by an exterior edge or a duty.

Add to row G_j the combination L_i[j,:] of the rows V_i at
i=i(j). All hub entries in that row cancel. On the remaining
positive columns, equation (1) leaves just the entry of q_ij,
since p_ij was used by the duty. That column must be present,
or the row would vanish. The resulting unit rows are distinct
since each plan is a matching and sites are disjoint.

Expand at these rows. The remaining nonsingular minor is
supported on actual allowed blue edges from the remaining
positives and the hubs to the negatives. It therefore has an
ordinary perfect matching, which we recover by a matching
algorithm. Add the chosen pairs p_ij q_ij as reds. This gives
exactly r reds and preserves every exterior choice. In
particular the three-copy conflict in tokenstar cannot occur.
Nonsingularity here implies matching support. The converse
for these specialized columns is neither used nor generally
valid.

For completeness take a true solution with the intended
payer k. Use one retained plan at k preserving the exits.
Give all duties to k, keep the original exterior matching
and take g from the actual hub assignment for this plan.
Use a stack with the true neighbor at k for each hub. At
every site temporarily use the scaled generic columns of
Section 3. Apply the same row operations and expansions.
At every site except k the remaining internal positives
give a square invertible singleton-deletion block. Those
columns have no support at any other site. Expanding these
blocks leaves the payer block with all hub columns. Expanding
at the assigned distinct hub neighbors leaves an invertible
minor by the true internal matching and the choice of scaling.
Consequently the whole determinant is nonzero.

Each temporary column lies in the span of its listed alternatives.
By multilinearity some choice of actual binary alternatives has
nonzero determinant. It gives a full parity basis. This argument
needs just one genuine solution at k and arbitrary free singletons
elsewhere. It imposes no compatibility of the generic variables
at different sites.

## 6. Short lists for unknown red endpoints

We recall the [single-terminal cut lists and bit projections](sparebox.md#1-short-lists-of-cuts)
from the earlier product-cover argument. This is the only
parameterized representation used.

Fix a site and T, take u0 in U and match V to U minus u0.
On U together with T draw an arc from each other neighbor of
a negative to its current mate. Use sources T together with u0.
An ordered tuple of k=t+1 positives is linkable by disjoint
paths from these sources exactly when deleting its entries
allows V to be matched to all remaining positives and all T.
Flip the assignments along the paths. Conversely compare the
two assignments and follow alternating paths. Paths of length
zero are allowed and repeated demands fail.

For each terminal the cut-list lemma gives at most 4^k cuts
of size below k. A tuple fails linkage exactly if on some
nonempty subtuple one can pick one listed cut per position
whose union is smaller than that subtuple. Project the names
in every cut onto at most k² 4^k binary identifier bits.
Test the same unions. A projected pass implies a true pass,
since projection only decreases union sizes. For any true
tuple one mask preserves every test on its positions by
separating all names in their lists. Try all masks of this
size or all available bits if fewer exist.

For a fixed mask take one actual red edge per ordered pair
of endpoint profiles. Try r such pairs, keeping choices whose
2r endpoint profiles pass the union tests and whose actual
edges form a matching. The resulting plan list preserves
every true set of x exits. Indeed for the true endpoints and
exits choose the separating mask. Replace each red edge by
its representative. The combined tuple still passes the same
projected tests, so is linkable with the original exits.
No repeated endpoint profile can occur in a passing tuple
when k≥2, since the two-copy test at a single terminal fails.
This also justifies trying distinct profile pairs.

Per site the number of masks and plans combined is bounded by

    2^(2^O(t+1)) (1+log N)^(2^O(t+1)).

Guess a single list index per group, taking the corresponding
local plan at each candidate and discarding missing or invalid
entries. Only the intended payer needs a particular index.
Labels g take at most 2^(rt) choices per group. Site projections,
partitions and the older graph branches fit the same overall
bound. Since the group sizes sum to at most h, the factors
multiply to the displayed form with h in place of t. A factor
(1+log N)^b can be absorbed into O(b)^O(b) times a polynomial
in N, giving Section 1. Each branch uses a polynomial number
of binary columns and polynomial-time parity and matching
algorithms.

## 7. Two options at the remaining sites

At a site not already covered, let b_i be the sum over v in V
of its internal positive degree minus two. The singleton property
gives each degree at least two. Put b equal to the maximum b_i
over these sites, zero if there are none. The theorem extends
with another factor 3^(bh), by the following elementary pruning.

Keep the internal blue edges used by a specific true solution.
At most one edge per negative is protected. Greedily delete
other internal blue edges while preserving the free singleton
property, equivalent by Hall to

    |N(J)| ≥ |J|+1    for every nonempty J contained in V.

If v still has degree at least three, two of its edges are
unprotected and essential. For each there is a tight J containing
v in which the endpoint in U sees only v among J. The intersection
of these two tight sets is tight by submodularity, since both
contain v. Removing v from their intersection loses at least two
neighbors, impossible for a nonempty remainder. A singleton
intersection would force degree two, also impossible. Thus every
negative ends with degree two. The resulting pairs on U form a
tree by the same Hall inequality and the edge count.

Enumerate all such trees by trying two neighbors per negative.
The product of binomial coefficients is at most 3^b_i since
binom(d,2)≤3^(d−2) for d≥2. Guess one local tree-list index
per paid group using this method, before constructing its
plans. The intended payer is covered by pruning, and other
candidates retain all singleton choices. The original internal
edges remain available outside the pools. This argument costs
no exponential factor in the number of sites.

### Repeated neighborhoods

Alternatively let d_i be the number of different internal
negative neighborhoods of positives at site i. Ignore reds
and exterior edges when comparing neighborhoods. One may
replace b by the maximum of min(3^b_i,d_i) in the preceding
extension, with the time bound now

    2^(2^O(h+1)) (3+b)^O(h) poly(N).

To see this, first obtain the representative red plans on
the original graph. For one plan keep its 2r endpoints as
individual ports. On the remaining positives project vertex
indices onto at most x−1 bits. Some projection distinguishes
the intended x exits. Partition these remaining positives
by projected name and neighborhood, giving at most
2^(x−1) d_i classes. Keep all internal vertices but choose
one canonical exterior port per class. Guess x distinct
classes, for instance by indices in a fixed local ordering.
Test for a true internal assignment with the plan and these
canonical exits. If it exists, prune to one tree preserving
that assignment, by the preceding proof. Apply the binary
construction on this tree. Discard candidates failing the
test. As before the mask-list and class-list choices need
only work for the intended payer. Other candidates may use
any singleton. There are at most

    (1+log N)^O(x) (2^x d_i)^x

choices per plan. Since the x values sum to at most h for
paid groups, the claimed time follows.

Redirect each original exterior incidence to its canonical
slot, retaining its original name for lifting. Drop edges
whose two ends become the same slot. A true payer can map
its exits to distinct canonical ports by permutations within
the classes, fixing the red endpoints. Free sites need just
one port. Conversely after decoding, each class uses at
most one exterior incidence. Permute the canonical positive
to the actual one in the original graph and move its internal
blue assignments accordingly. The permutations preserve the
original internal blue graph and fix every possible selected
red in the plan. They need not preserve the pruned tree.
This option covers complete internal blue graphs of arbitrary
order with arbitrary red edges and hub neighborhoods.

## 8. Verification and remaining problem

Run `python paritypool.py` with [tokenstar.py](tokenstar.py),
[sparebox.py](sparebox.py) and [foldspan.py](foldspan.py).
The [checker](paritypool.py) builds the binary pairs for fixed
pools and uses exhaustive basis search on small inputs. It
does not implement the cited polynomial augmenting-path
algorithm. Tests force exterior choices with leaves, compare
accepted choices with ordinary matching on the original graph,
check all intended diagonal choices in two path families,
force two duties to different sites, exercise the representative
lists on seeded denser sites and lift a pruned twin example.
These are finite checks. There is no proof-assistant verification.

The first potential failure of the direct normalization has
five hubs, two internal reds and two exits. For example take a
complete internal blue graph on six positives and five negatives.
Each hub sees a different single negative. Use two disjoint
red edges. With those hubs and reds the two remaining positives can
exit. Yet both rows of L are all ones, making (1) inconsistent
at a red endpoint. This is a failure of that choice of L. The
neighborhood method handles the example.

The unrestricted case still allows many different positive
neighborhoods, large internal cycle surplus and conflicting
pairs of red edges. No general deterministic polynomial running
time follows. No priority claim is intended.
