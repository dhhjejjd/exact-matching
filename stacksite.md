# Composing priced sites through a forest

Use the tight upper forest and notation of
[transferpool, Section 1](transferpool.md#1-upper-prices-and-the-remaining-problem)
for a loopless undirected multigraph of input size N with
nonnegative integer costs. K is the maximum cost of a
perfect matching. Given such a forest, call a charged node
neutral if a=0. Distinguish this from q=0, where q is the
sum of the child prices **before** subtracting the charge z.
At a neutral node q=z>0. At a node of q=0 all child prices
are zero, and a=−z<0.

**Theorem.** Suppose no charged node with q=0 is a strict
descendant of a neutral node. Then the full cost spectrum
with witnesses can be found deterministically in
f(K) poly(N) time.

In particular a neutral node can contain further neutral
nodes, negative nodes carrying positive internal costs,
and arbitrarily many layers of charged sets. This is a
sufficient condition on the supplied certificate. We do
not claim that every graph admits such a certificate or
that this gives polynomial time for unbounded K.

The ingredients are the physical assignment transfers of
[transferpool](transferpool.md), the common transfer fields
of [germparity](germparity.md), and the symbolic delta-matroid
search of [skewsite, Section 4](skewsite.md#4-a-symbolic-delta-parity-lemma).
The new operation is recursive. A group of children which
may have to accept several contacts becomes a bounded
number of specified children and ordinary marker assignments.
Each specified child contributes a marker **and** alternating
entries involving shared coordinates. Pair duties at its
parent can still be imposed by a common row. We give the
order of elimination and reversal explicitly.

## 1. Cut once and work at bounded depth

Precompute singleton tables in ascending order of inclusion
as in transferpool. At a charged node S, for each actual
port u with m_S(u)≤K find all internal costs leaving u free.
Represent this by adding a single boundary dummy adjacent
just to u at cost zero, with price 2m_S(u)−q_S. In the
final root computation there is no dummy. Each of these
computations starts its own mask.

Keep open every prescribed multiple crossing of a desired
witness, and contract any singleton-crossed parent directly
above a multiple crossing below the call top. There are
at most 2K prescriptions by transferpool (2)–(3).
Use all binary projections and masks there, contracting
also when cumulative charges strictly below the call top
would first exceed K. Equivalently one may prescribe
contraction of every first singleton above some multiple
crossing instead of the direct-parent prescriptions.
The cutoff cannot hide a required open multiple crossing
before a singleton contraction. In the desired branch
every contracted part at the frontier has one contact and
m≤K. Replace it by one vertex of price a with one edge
option per endpoint and singleton-table cost, adding that
cost to the edge, including on a dummy edge. This is done
once for the whole computation. Work henceforth on this
reduced forest, with **no further masking** in its recursion.

Inequality (1) of transferpool still holds since the price
gain at a contracted endpoint is 2m and the surcharge is
at most m. All solutions lift. The child aggregate prices
are unchanged. At any surviving node the free vertices
(m=0, computed in the reduced forest) still have cost-zero
singleton completions crossing each descendant once. To
see this, a free vertex traces down children of price q,
with zero m at each step. At each step pair all other
children by original tight quotient edges. Their total
price is zero, so all pairs have opposite prices, use
cost-zero edges and have free endpoints on both sides.
The corresponding zero completions are in the tables.
This argument works also for a new free vertex representing
a contracted child. In particular the existence of a free
vertex in a surviving node does not require every original
port to survive.
In the reduced graph m is always an upper bound by
transferpool (2). We do not require equality for nonfree
ports after the omissions in the tables.

We recall the bounds allowing the outer procedure of
[transferpool, Sections 3–6](transferpool.md#3-a-bounded-total-price-without-a-bound-on-tree-depth)
to be used recursively. Each open path has total charge
at most K. Start shifts at K+1. The final root and initial
singleton computations have the bound (4) there, using
signs in the original optimum, even when it was not
retained by the mask. Hence each first target has
0≤q=a+z≤K because a≤0. At any charged node all child
prices are between −q and q. The upper bound follows
by pairing the other children and the lower bound by
a tight incident quotient edge. Consequently below such
a target all q are at most 2K, and absolute incidence
prices and m are bounded in K.

For precision, the following recursive operations on
the reduced forest suffice.

* An odd target may be queried with boundedly many prescribed
  lists of contacts of fixed m per list. Compute all costs
  with distinct representatives, adding one dummy per list
  of price 2m−q. This becomes a new root with the children
  of the target and the dummies.
* An even remainder used below has disjoint branches at
  its root with prices summing to zero, paired in opposite
  pairs with zero singleton costs throughout. It can also
  have boundedly many dummies of bounded prices.
* At each such root run the positive-level procedure above
  and use Sections 2–6 below at zero. At a positive level
  compute needed singleton and other local tests directly
  on smaller subtrees. This includes one-contact transfer
  types. There is no need to truncate an auxiliary table
  at the original K.

The recursion only needs the zero singleton property
where a free port exists. A target with no such port
can receive only strict contacts, and the procedure
solves it directly by lists. In the reduced forest all
edge options, including surcharges, have known costs.
On passing a list across a boundary, split by cost
and local m as necessary, charging the edge just once.

Here and below “bounded” allows functions of K. To verify
the bounds for these operations, a list call has initial
price sum q plus the sum of dummy prices. The sum of child
signs is at most 1+2K by the original optimum. The paired
remainder has initial sum and sign sum zero before dummies.
At each depth the increases from expanding positive
parts still sum on their positive side to at most
2(K+1)K by the original optimum, restricting to the
disjoint expanded parts. These facts bound the shifted
total B in terms of K and the current dummy bounds.
Thus the number of strict reservations, all positive-level
extra contacts, and all costs there are bounded as in
transferpool. At zero, targets without a free vertex need
a reservation each and are handled by name with the first
operation. At a free neutral target every nonfree contact
uses a reservation and (2) bounds the internal cost and
the number of extra contacts since q≥1. The bounds can
be iterated through at most K charged levels. Use these
local bounds instead of the original K as caps on the
guesses in recursive calculations. No new maximum-weight
dual is needed.

## 2. Opening the maximum-price children

At zero use the exterior problem of transferpool. Treat
supplies to free ports as ordinary exterior vertices with
the prescribed lists. Partition the supplies to nonfree
ports into groups, one per intended receiving site, and
separate the sites into disjoint pools by projecting their
names. Other sites take a single exterior contact at zero
cost by (2). We describe a plan for one candidate S with
a fixed supply list. The same construction will be used
inside a plan at nonneutral S. What matters here is
q_S>0 and the presence of a free vertex.

Open all children of price q_S recursively, using the
local q at each new node. Stop at actual free vertices U,
including contracted vertices. At each opened node put
aside its children of price −q as blocks V. All other
unopened branches form W. The sets at different steps
are taken disjointly. A block may be just one vertex.
Every nonsingleton block has strictly positive q by
the hypothesis of the theorem.

The following facts justify this decomposition.

1. A free singleton completion at an opened node pairs
   opposite prices on the other children as in Section 1.
   Consequently the number of maximum children is one
   more than the number of minimum children. The middle
   branches are paired among themselves at zero. Each
   maximum child can serve as the singleton child, by
   using a tight quotient matching omitting that child.
   In particular all maximum and minimum children have
   free vertices.
2. A minimum child can meet only a free port of a maximum
   sibling, and only at a free port of its own, at zero
   cost. It cannot meet a vertex farther outside inside S.
   Indeed its incidence price going up through its parent
   is at most −q_parent−z_parent, strictly less than
   −a_parent. The parent was a maximum child, so even
   the largest sibling cannot compensate. The same strict
   inequality persists at higher steps. Thus the blocks
   see only U and the prescribed supplies.
3. Replacing each opened maximum child by its own layers
   preserves |U|=|V|+1. With one marker per block the
   assignments from U can leave **any** one U free.
   Use a free singleton completion, which crosses every
   block once. W has a fixed zero matching F. For the
   signed root calculation on W keep each middle branch
   at its original price. Dropping charges above that
   branch can only improve the edge inequalities across
   branches. These are exactly the paired roots of
   Section 1. Every perfect matching on W alone has cost
   zero by summing its inequalities and charging extra
   crossings as in (3).

Partition the prescribed supplies into T entering blocks
and L entering W. At the initial site there are no other
nonfree possibilities. The same convention holds recursively
by routing free requests separately. At a block, distinguish
T contacts at free and nonfree vertices by guessing their
roles and, for a nonfree contact, its bounded m **in
the block**. Filter lists accordingly. A free contact
from T is now an ordinary supply
alongside U for the block assignment, with its actual lists.
The individual costs of incoming edges are already fixed
outside the call.

## 3. A bounded plan list without choosing a tuple of block names

For a local solution let X be the ordinary exits from U.
In addition set aside the U endpoints of internal U–U
and U–W edges. Call these and X the spare positions.
If block v has s_v contacts, then

    #spare positions + sum_v (s_v−1) = 1 + |T|.                (1)

In particular only boundedly many blocks are exceptional
(multiple contacts or a nonfree input). All ordinary blocks
use one free contact. The number of positions, the costs
of edges to W and the prices for dummy copies of U are
bounded by Section 1.

Use the simultaneous A/B procedure of
[transferpool, Sections 5–6](transferpool.md#5-proposals-for-the-positive-level-targets)
on this assignment. Its ordinary supplies Q are U and
the free members of T. The other members of T are the
nonfree requests. Use the **entire** ordered spare tuple
in every test, restricting all its domains to U. The
following details of the output are important.

* Guess the exceptional groups with free counts and
  internal costs. Separate their possible receivers by
  binary name projections and the singleton cost types
  there. Project cuts on the enlarged assignment with
  one dummy per pool and private shadows for the free
  ports. Test every simultaneous combination of omitting
  one proposal and deleting the dummy, or retaining both
  the dummy and all proposals. The spares are deleted
  in either case. This uses the same surplus formula as
  in that proof. For each exceptional group, scan its
  pool individually for **one** receiver with actual
  proposed ports and a matching of the specified cost.
  The list calls on that block are smaller-depth root
  computations. Keep this receiver and witness.
* For every permitted spare tuple there is a physical
  assignment by the grouped Hall proof there. In one
  group it may change a proposed port, or release a
  nonfree request t to one inactive marker of its pool
  in exchange for another free contact at the receiver.
  The cost sent with t is the singleton cost from the
  alternating path. The singleton types guarantee that
  **every** inactive marker of that pool can take t at
  this cost. All costs needed in this proof are bounded,
  since the blocks have bounded m. There is no change
  of the spare tuple.
* Refine the branch by whether a transfer occurred in
  each group and if so by t and the transferred cost.
  Do **not** guess its destination. Charge its cost and
  turn t into a mandatory ordinary supply eligible at
  any of the other markers of that pool. Subtract this
  cost and remove t from the fixed receiver's requests.
  Increase its free count by one. For a replacement or
  no change keep the original requests, count and cost.
  We no longer insist on the original proposal ports.

This refinement is existential for completeness. For the
actual spares some refined branch works. It need not work
for every tuple in the product. After refinement each
specified receiver with a positive free count can be
planned recursively with its remaining nonfree supplies,
its required internal cost and that number of ordinary
free contacts. The recursive list has to cover every
possible set of such contacts, including the one attained
by the physical assignment. A receiver with zero free
contacts instead uses a single artificial mandatory
supply to its marker, representing **all** its remaining
requests at the certified cost. Verify that local solution
directly. At an unused copy of such a receiver the free
singleton is always available. A singleton vertex block
needs only its ordinary marker. If a recursive receiver
has no remaining nonfree supplies, (2) forces one free
contact and zero cost, so it too is ordinary.

To finish a plan, guess the roles of the spare domains.
Keep actual edges for U–U roles at their guessed costs.
Use one dummy adjacent into W for each U–W role with
the options from its domain, storing the realizing U.
Use the prescribed lists of L as well. Give these
dummies sufficiently large bounded prices, for example
twice the maximum edge cost plus the maximum absolute
incidence price here. Solve this paired remainder by
Section 1. Retain one witness per cost. The products
have disjoint domains, so the selected U positions are
distinct and leave the true X undisturbed. Apply the
physical assignment guarantee to the resulting tuple
**before** choosing the transfer refinement. Its other
choices have no effect on W.

As in [pricecore, Section 4](pricecore.md#4-target-plans-at-a-fixed-level),
compare the W witness with F. Retain disjoint paths
between dummies and the L supplies, discarding cycles
of cost zero. Include direct U–U edges as paths. Every
subset lifts, using F elsewhere. A duty is now a U pair,
a single U with a fixed L member, or just an L pair,
with the measured cost. An L pair can be paid at any
copy of this plan. The other duties will be mandatory
once across the copies.

Thus the bounded plan tree for one site consists of
ordinary markers, specified recursive blocks with their
plans, mandatory marker supplies, and duties at each
node. Only the specified part and the duty lists have
bounded size. The number of ordinary markers can be large.
All supply names are disjoint between their assigned
tasks, including in the recursion. Guesses include
the costs, roles, ordering and tree shape. In one pool
use a common plan index and a common shape with these
data, discarding other candidates to default. This
does not identify the actual vertices in different
copies. Only one intended receiver needs a particular
plan. Section 6 gives the list size bound.
## 4. Combining one plan tree across candidates

Work over a rational function field in sufficiently large
bounded odd characteristic, initially for one plan. All
actual assignment incidences receive distinct indeterminates.
One can normalize rows of ordinary markers at matching
pivots. Write x∧y for xyᵀ−yxᵀ. Coordinate vectors are
identified with their names.

At each node of the plan we will have

* one private coordinate e (the slot),
* bounded shared coordinates called tails,
* for each ordinary free port u a vector b_u with nonzero
  coefficient on e, and
* an alternating matrix Ω on the slot and tails.

A matching choice at free ports uses their columns in
the bordered test of skewsite (3). For an internal edge
to a port, use the actual column without discarding its
scalar. In particular a connection from name x to port u
of a recursive block adds Y_xu x∧b_u. All copies of a
node share the same tails. The slot is private to the copy.
The forms of the copies add. The following operations first
define these data symbolically at a single site.

### From children to a node

Use names U and a tail list R consisting of the current
ordinary marker supplies (including free T, transferred
requests and artificial supplies) and the disjoint tail
lists of all specified children. For each ordinary marker
use one new index, with an assignment row on U and the
permitted marker supplies. For a recursive child use its
slot as the marker index. Include its Ω and all actual
connections from U and eligible free T to its ports.
No two marker indices interact. With markers first the
matrix therefore has the form

    [    0      A     D  ]
    [  −Aᵀ               ]
    [  −Dᵀ        Ψ      ] ,

where Ψ is on U and R. In particular D includes the
child's slot-to-tail row. The U-to-child-tail terms in
Ψ matter as well. Orient the wedges consistently, absorbing
signs into free variables when appropriate.

As in [pricecore, Section 5](pricecore.md#5-parities-at-zero-and-transversals-above-zero),
choose u0 in U, let M be A without u0 and set

    y = M⁻¹ A[:,u0],     P = M⁻¹ D,
    z_u = P[u,:]/y[u]  for u≠u0,      z_u0 = 0.

Here A has generic independent entries on the allowed
support over the child fields: an entry at a recursive
marker is a sum of private incidence variables times
nonzero slot coefficients. Thus M is invertible and every
y entry is nonzero. For each pair duty with ordered ends
p,q form the row

    G_j = z_p − z_q.

Use the same coordinate order and quotient pivots in all
copies. Require G to have full row rank. To see why this
is safe, in a feasible plan retain one free contact per
specified child and the indicated assignments for other
markers, using artificial and transferred supplies as
needed. This matches the rows avoiding all duty endpoints,
without using any child tail. The corresponding minor on
U and ordinary marker supplies is generically nonsingular
by independence of its incidences. Thus the quotient by
[A,D] leaves the duty endpoints independent. The disjoint
scaled differences annihilating the slot coordinate are
then independent, which proves the rank assertion.

For each pair duty and each single duty add a fresh tail
d for that duty, shared across copies. Include in Ψ the
term

    γ d∧p

with a private variable γ per copy, where p is the first
endpoint or the sole endpoint. There is one d, not one
per copy. The common rows G have zero entries on these
new indices. Quotient by the marker rows and by G on R.
This means using the following map on names, with the
brackets denoting reduction modulo the span of G:

    u0 ↦ e,     u ↦ −y[u]e − [P[u,:]],     r ↦ [r],
    d  ↦ d.

The images of U are the new b_u. Push the enlarged Ψ
through this map by congruence to obtain Ω. All working
matrices at a node may use local bases for the bounded
quotients (eliminate pivot coordinates). For simultaneous
use **every G in the tree** must agree between copies.
Section 5 constructs the field that ensures this.

### At the exterior

For each candidate i add λ_i Ω_i using a separate
independent scalar. Use private units for unpooled sites
and ordinary exterior vertices. Offer each ordinary edge
as the pair of columns of its ends, using the b_u for
candidate ports. Seek a union J of pairs with

    [  sum_i λ_i Ω_i      B_J  ]
    [      −B_Jᵀ           0   ]                               (2)

nonsingular. Here B_J lists the chosen columns. No fixed
form is replaced by individually optional wedges. The
columns can be scaled to slot coefficient one for this
outer search. Its decision and recovery are given by
the symbolic delta-parity lemma of skewsite, based on
[Geelen, Iwata and Murota](https://www.math.uwaterloo.ca/~jfgeelen/Publications/deltamatroidparity.pdf).
That lemma needs only bounded-degree identities in bounded
lists of individual observations, supplied in Section 5.

### Reversal and independent scaling

First ignore the scalars. A quotient of a skew form by
independent relations is reversed by adding the relation
rows and opposite columns with zero mutual matrix, then
changing basis and expanding. Reverse the current level
at all copies together, adding the marker rows per copy
but each common G row **once**. This is valid because
the local quotients on disjoint U with shared tails are
exactly the joint quotient. A selected port column now
consumes its actual U name.

Expand on each new d. Some term is nonzero, assigning
each such duty to a copy and consuming its p. For a pair
duty subtract from the common row the combination of the
chosen copy's marker rows giving G on R, with the matching
skew column operation. Explicitly its multiplier is

    (h_p−h_q) M⁻¹,    h_u=unit_row(u)/y[u] for u≠u0,
                       h_u0=0.

On U this combination is supported on p and q with
nonzero coefficients at both. The markers have no mutual
entries, so after consuming p the remaining q is forced.
The different duties have disjoint endpoints within a
copy. Expand on these q positions. Only now reverse the
children's quotients, where the U connections to child
ports revert to actual edges. A row already consumed as
an endpoint no longer carries its child connections.
Continuing in this order leaves a skew matrix on genuine
assignment options. A nonzero Pfaffian implies a matching
in that support. The converse for a specialized matrix
is not used. Lift singleton charges, paths and marker
assignments as specified in the plan. Distributing duties
across copies preserves total cost, since each path is
performed once and any subset is permissible at its copy.

Multiplying a node's whole Ω by a nonzero scalar λ while
leaving b unchanged is legitimate. At that node multiply
its new duty coefficients by λ. For each recursive block
multiply its Ω by λ inductively, multiply every connecting
incidence by λ and rescale its slot coordinate by 1/λ
in the assembled matrix. This leaves the entire marker
row unchanged and multiplies precisely the off-marker
form by λ. Thus A,D and every G and port map are unchanged
at the current node. This identity also works with shared
tails. It justifies reversal with independent outer scalars.

For completeness fix the exterior choices of an intended
solution. Set λ to zero at every nonreceiver and to one
at the intended receiver of each pool, in the polynomial
test (2). Each nonreceiver then disappears by expansion
at its slot against its single exit. At the receiver undo
the common relations as above. Every new d has just one
copy to use. After undoing the duties and all descendant
relations a physical assignment exists by construction.
In a single copy independent incidence variables distinguish
the assignment monomials. Thus its Pfaffian is nonzero.
Equivalently one can expand in the current incidence
variables first, with the child tests as coefficients.
Normalizing ordinary rows only multiplies by nonzero
factors. This direction requires the full generic field
of each site individually, which is why the joint field
construction is needed.

### Finding witnesses without guessing many names

After the search chooses exterior pairs, a pool with k
tails has at most k sites with no exit and at most k with
more than one. Indeed an empty slot must pair into the
tails, and all extra columns beyond one per occupied
slot are supported there after elimination. For each
site with just one exit pivot on that exit and its slot.
The remaining effect is λ_i times a k-by-k alternating
matrix on the tails. Keep a basis of these matrices by
bounded minor tests. As in skewsite, the generic sum
ranges over their span, so setting the other λ to zero
preserves nonvanishing. Discard these other sites by
their actual free singleton completions. There are now
only boundedly many copies. Try all choices of duty
recipients in the reversal on these copies, checking
the final ordinary assignment by matching. At least
one works by the expansion proof. No change to the
child common fields during a search is needed.

## 5. Computing the joint field tests

The following details address two uniformity issues.
The marker D may depend on an entire child, and the
number of connections to that child can be large even
though the plan tree is bounded.

### Independent networks and linear sums

At each plan node sever the marker rows of **all**
specified recursive children. Use a matching of M to
normalize the remaining ordinary rows at their pivots.
The positives formerly pivoting the severed rows are
now extra inputs alongside u0 and the tail names.
For each name x let a_x be its response row in these
coordinates (unit rows on inputs). These are the
directed network transfers of [fibers, Sections 4–5](fibers.md#4-certificates-for-the-dimension-of-an-image),
with signs from the equations. The ordinary networks
at all plan nodes have private disjoint variables.

Before reinstating the severed equations the whole
contribution from connections to a child is the bounded
matrix

    sum_(x,u) Y_xu a_x ∧ b_u,                                   (3)

in the extra inputs, slot and tail coordinates. Child
tails are identified with their places in the parent's
tail list. Include the child's Ω separately. In particular
(3) records the severed marker row as well as its skew
contribution. Solving for the extra inputs using the
marker rows is a bounded linear solve, invertible
generically by M. Apply the same substitution by
congruence to the off-marker matrix. The images of
any desired U names are obtained by applying the
substitution to their a_x. These operations compute
the data of Section 4 including its G before the
final quotient.

All b_u in (3) use actual unnormalized images. Every
layer has a common denominator for its name images,
by the determinant of the unsevered network and the
bounded solves. Include the duty divisions, G pivot
minors and all structural denominators in taking
slices. By induction the bounded output tuples have
cleared individual degree bounded in K and total degree
O(f(K)N) in raw variables. For this count all responses
of one network use the same determinant. All terms of
(3) can be added over one common denominator, regardless
of their number. There are only boundedly many networks,
solves and quotients in a plan tree.

### Dominant slices for the tree

We need the tuple of all G rows and optionally boundedly
many final port and skew entries. We give a dominant raw
slice with boundedly many free variables. Work bottom
up **before** slicing the ordinary networks. At a node
keep a maximal independent list of coefficient matrices
in (3) over the function field of the lower data and
the ordinary networks. Keep just their Y variables and
set the rest to zero. This preserves the entire range
of (3) over that field and hence the joint image closure
including the lower data. It preserves every reinstatement
map and every port observation as rational functions
of that matrix and the other retained data. The same
reasoning applies inductively at higher nodes. All
nonempty generic open conditions on these observations
survive. In particular one can choose the quotient
pivot sets by bounded tests in this construction.
Alternatively try the bounded choices of pivot sets.

The rank tests for adding a coefficient to a span
are bounded minors. After the lower sparsifications
each such test involves just boundedly many rows of
ordinary transfers throughout the tree, by following
the retained connections and the duty endpoints.
Apply the measured-row slice of fibers to these rows
in each separate network and compare the resulting
bounded-variable coefficients, including the retained
free variables. The networks are independent, so their
dominant slices can be combined. Thus scanning all
connections for the span does not require a recursive
scan of all lower connections per test.

When the supports are fixed, slice each network once
more on all needed rows for those supports, the duties
and the requested observations. Keep the retained Y
and duty variables. The resulting raw slice is dominant
for the whole requested tuple. Its number of free inputs
and their degrees are bounded. It uses only the bounded
prime field. For the first slice, with output all G,
reduce further to as many free inputs as the dimension
of that image, identifying as many independent output
entries. This last step now takes just bounded
enumeration by the monomial and grid argument of fibers.

### Agreement and queries

Apply [germparity, Sections 4–6](germparity.md#4-a-common-field-for-all-searches)
to this **single simultaneous tuple** of G rows. Use
the first-slice rational map, independent output indices
and quotient conventions as additional pool type data.
Their number is bounded by the bounded degrees and
prime field. Choose the characteristic above all the
bounded grid and differentiation requirements before
taking slices. Each group uses its own common center
variables. Perturb the frozen raw inputs privately
at each site and solve for the first-slice live inputs
with the independent outputs held fixed. The simple-root
argument there keeps all other G entries identical.
Each individual site retains its full function field
because its private perturbations and independent
outputs can be recovered.

For a search query use the dominant slice just constructed
on the combined tuple of G and the required raw observations
at each involved site. Clear any additional exterior
column scalings before the test, as these scalings need
only be generically nonzero. Interpolate from the first
to the second raw slice by one scalar s. The image
dimension argument of germparity Section 5 applies also
with redundant second-slice variables, as detailed in
[skewsite, Section 6](skewsite.md#6-computing-the-required-identities).
The individual raw degrees proved above bound the degrees
in the live inputs of both slices, and the total degree
bounds the degree in s by O(f(K)N). Thus the tensor
annihilator and grid calculation of germparity Section 6
requires only O(f(K)N) truncation order and bounded
grids for the other variables. This gives exactly the
identity tests needed in Section 4, including in the
basis computations for recovery. No specialization of
all matching minors at once is assumed.

## 6. Complexity and boundary

At each root the levels which branch are bounded by
the shifted price sum. Each plan node has boundedly
many specified children by (1). The number of projections,
role and profile guesses, common indices, types and
combinations over the plan tree is at most

    f(K) (1+log N)^f(K).

This is a list bound per candidate, apart from the
polynomial work of building the list. In particular
the trials of different receiver names in Section 3
are scans, never products of their sizes. At a fixed
branch all blocks tried individually are disjoint,
and the W remainder is disjoint from them. The same
holds for the targets of a root. Each smaller problem
descends past a charged node, with at most a bounded
times polylogarithmic number of calls on the same
part per branch. A paired root itself is just a way
to process the branches below an already opened node.
Charging calls to contained original vertices at each
depth therefore costs at most N times the displayed
factor raised to bounded depth. The polynomial work
at a node has fixed exponent, including the bottom-up
span scans of Section 5. Store witnesses by references.
The outer singleton computations have a quadratic
number of node-port pairs. Absorb powers of log N
into a parameter function times N. This proves the
claimed bound.

The problematic case for this argument is a block
of q=0 below a neutral node. Its children all have
a=0 and their tight wiring can be an arbitrary
factor-critical graph. Section 2 would no longer
give one more maximum child than minimum children.
The special unweighted block treatment in skewsite
does not supply the common rows for arbitrary paid
descendants of such a block. The theorem leaves this
case open, as well as unrestricted deterministic
polynomial-time Exact Matching.

[stacksite.py](stacksite.py) gives finite checks of
the signed composition, scaling and reversal. It uses
the field helpers in [skewsite.py](skewsite.py). Two
identical copies share all their numerical data except
the outer scalars. The program checks one intended
witness per stack, compares rank and Pfaffian tests,
and verifies every numerical success by enumerating
duty destinations and matching in the literal support.
The converse is deliberately not required. Identical
numerical data need not preserve all support matchings,
especially those distributing duties across copies.
These tests do not implement the parameterized solver
or the joint field algorithm. There is no proof-assistant
formalization.
