# Transfer rank beyond two-term prefixes

Use the one-source acyclic transfer model of [timelift.md](timelift.md).
Every arc has an independent weight and a nonnegative integer delay.
Copies at different times have the same weight. We want the rank h
of sink path polynomials over the rational function field of weights,
viewing delay as the polynomial variable. The diagonal matching
construction there gives the corresponding restricted family of
one-input Exact Matching deletion matrices.

Here are two extensions. The first allows arbitrarily many output
rows and a bounded number of independent contributions with long
prefix supports. The second gives a polynomial case with no bound
on that number, by a sign argument on the two remaining times.

## 1. The parameter and the cut

Remove vertices off observed paths. Upstream vertices have at least
two different remaining delays to the sinks. All others are downstream,
with unique remaining delay b_v. Ignore the trivial case of at most
one observed total delay. Write F_u for the path polynomial to u.
For each cut arc e=uv with delay d_e going from upstream to downstream
take the prefix row

    z^(d_e+b_v) F_u.

Call the arc dense if this row has at least three terms. Form two
matroids on cut arcs: independence of these rows, and simultaneous
linkability of the heads by vertex-disjoint downstream paths to
distinct sinks. As in timelift.md, h is the maximum common independent
size by Cauchy–Binet in the independent cut weights.

Let k be the maximum common independent size **restricted to dense
arcs**. In particular k is at most the downstream flow value on
those arcs, which can be much smaller than their number. The
algorithm does not need k in advance.

**Theorem 1.** For zero-one delays the rank and a row basis are
computable deterministically in N^O(k+1) time on input size N.
For binary delays include the number of distinct observed total
delays in N. This is an XP bound, not an FPT claim.

Use the shortest augmentation algorithm for
[matroid intersection](https://math.mit.edu/~goemans/18433S11/matroid-intersect-notes.pdf).
Each query adds at most one element to a common independent set,
possibly after removing one. Thus the prefix oracle sees at most
k+1 dense rows. For row thinning keep the cut fixed and restrict
the allowed downstream sinks. This cannot increase k. It remains
to implement the prefix oracle.

## 2. Normalize before transporting the dense rows

A vertex with one or two prefix delays will be called sparse.
Its predecessors are sparse. After removing a nonzero scalar,
its polynomial is either a monomial or

    z^a + rho_L z^b,       a < b.

Use the label construction in [timelift.md §2](timelift.md).
Inherit a label when every incoming shifted predecessor has
two terms with that label, otherwise introduce a fresh one at
a two-term vertex. The distinct ratios rho_L are algebraically
independent: a new ratio is nonconstant in fresh incoming weights,
and an inherited ratio is unchanged. Sparse cut rows can be
scaled independently. At an arc entering the dense region from
a sparse vertex, absorb the removed scalar into that arc's
weight. This invertible scaling over the sparse field preserves
independence of all weights entering dense vertices. In particular
it never introduces a fresh copy of a repeated ratio.

For a query, impose its sparse rows as equations on the delay
slots. A singleton pins its slot to zero. A two-term row forces
the two slots to have ratio minus rho_L or its inverse. Propagate
on the slot graph as in timelift.md. Reject if the sparse rows
are dependent. On the right kernel every slot is now either zero
or a signed Laurent monomial in the ratios times the free coordinate
of its component. Restriction to this kernel is precisely quotient
of the row space by the sparse rows. The remaining test is whether
the exterior product of the q dense rows is nonzero after this map.

## 3. Exact coefficient propagation

Start with the wedge of the q pairs (u,d_e+b_v) for the dense
cut rows, interpreting (u,t) as z^t F_u. Use a fixed ordering
on pairs, sorting with the permutation sign and killing repetitions.
Process dense vertices in reverse topological order. At u replace
**every** occurrence at once by

    (u,t) -> sum over incoming arcs e=vu of x_e (v,t+d_e).

Expand by multilinearity. Group by the multiset of incoming arcs
chosen at this vertex, summing the signed contributions to each
sorted wedge state. The grouping matters when several copies
of u occur at different times. Treating their arc choices as
separate indeterminates can change the answer.

At each layer retain a rational basis of the coefficient vectors,
whose coordinates are wedge states. Initially there is just one
vector. For a retained vector take its image under each grouped
coefficient map, then keep a basis of all resulting vectors.
This preserves the coefficient span exactly by induction. The
new variables are disjoint from every processed layer, so a
monomial in the accumulated variables has a unique split into
its earlier part and this layer's multiset. All maps are linear
on the earlier coefficient vectors. This is the coefficient-space
method of ordered algebraic branching programs; see also
[Forbes and Shpilka](https://arxiv.org/abs/1209.2408) for the
identity-testing context.

Only sparse vertices remain at the end. Expand each pair into
one or two slots with its normalized coefficients. Apply the
quotient map from Section 2 and sort the free-coordinate wedge
with sign. Sum coefficients by the resulting wedge and the
**total** Laurent exponent vector. A nonzero image for at least
one basis vector is necessary and sufficient: all processed
variables are independent over the ratio field, and distinct
Laurent monomials in the labels are linearly independent.

Each offset at a vertex is a suffix delay, and there are at
most as many such delays there as observed total delays by
fixing one prefix. Thus there are N^O(q) states, choices per
state and retained vectors. Final expansion uses at most 2^q
terms per state. Keep actual coefficient vectors as basis
representatives, using elimination only to select them. Their
entries count signed partial path tuples and have polynomial
bit length in q and the graph size. Exact elimination has
polynomial bit complexity in the resulting matrix size and
entry lengths. This proves Theorem 1.

## 4. Two suffix times and a parity test

A vertex is mixed if it has at least two prefix and at least
two suffix delays. Assume every mixed vertex has exactly two
suffix delays. Along an arc between mixed vertices the suffix
pairs agree after adding the arc delay. Consequently their gap
is unchanged, and low and high copies propagate separately.

For each arc entering a mixed vertex from a prefix-singleton
vertex, add the unique prefix delay and the arc delay to both
remaining times. Record the resulting pair (a,b), a<b, of
total slots. Deduplicate these pairs. Use coordinates indexed
by slots and a separate set indexed by gaps.

**Theorem 2.** If the columns

    e_b - e_a + f_(b-a)

for these distinct pairs are linearly independent over the
rationals, h equals the time-expanded linkage size. In particular
this holds for any one common gap: the slot edges then form a
forest. There is no prefix-size or dense-rank restriction.

All tests and the flow here are polynomial even for binary delays.
Track prefix and suffix sets up to the third distinct value
to classify vertices. Every observed delay comes from one of
the entry pairs or a cut row with a unique prefix. Thus there
are at most twice the number of arcs many observed delays under
this promise.

**Proof.** Take a disjoint time linkage and fix its final cut
arcs and starting slots. The downstream paths are disjoint in
the original graph. It suffices to prove that the selected
prefix minor is nonzero. Collapse each unique prefix to its
single monomial and absorb its coefficient in the next entry
arc. These entry variables are independent over the collapsed
field. Cut rows with unique prefixes force their own slots and
can be expanded away. What remains is the path determinant from
the selected slots through the two copies of the mixed region
to the selected cut exits. Each exit uses a fixed copy. The
original linkage still gives a disjoint family there.

Cancel intersecting families by exchanging tails. Compare any
two surviving families with the same edge monomial. The used
entry arcs with multiplicity are fixed, as are the interior
arcs with multiplicity. For each pair (a,b) let the change
in the number of high entries be t_ab. The starting slots are
fixed, so the sum of t_ab times e_b-e_a vanishes. Also the
number of high entries for each gap is fixed by the exits,
because layers and gaps propagate unchanged. Thus the sum
using the augmented columns is zero. Independence gives t_ab=0
for every pair.

We check the permutation signs explicitly. Distinguish two
occurrences of any doubled arc by low and high copy, which
are both present in both families. Call a single occurrence
toggled if it changes copy. At the entrance, each pair has
the same occupied low and high slots as before. The slots
are distinct globally. Hence a change there can only exchange
the two entry occurrences at a pair, toggling both.

At a mixed vertex visited twice, the local bijection from incoming
to outgoing occurrences changes parity exactly when one side
has both occurrences toggled and the other has neither. This
follows by ordering each side low then high. A single visit
changes no pairing and toggles both sides together or neither.
Count the entrance as another pairing with fixed source slots
on its incoming side. Exits are fixed. The sums of incoming
and outgoing toggle counts over these vertices and entrances
are equal, since every toggled arc is counted at both ends.
The single-visit terms cancel. Dividing by two shows that the
total number of sides with two toggles is even. Thus the product
of the local permutation changes is positive. This product is
the change in the path permutation sign: changing any local
pairing exchanges two continuations, and the graph is acyclic.
Therefore every surviving family of the same monomial has the
same sign. The chosen minor is nonzero, proving equality by
the general linkage upper bound.

## 5. A mixed cancellation and checks

Take independent channels P supported at 0,2,4 and Q at 0,1
with private paths. Observe

    P, zP, Q, z²Q, z⁴Q.

The first two rows are dense and the other three sparse.
There is a linkage of size five using slots 0,3,1,2,4 in order,
but rank is four. The identity PQ=QP gives a relation.
The three shifted Q rows and P are independent by inspecting
the odd slots first. Here Q has three possible suffix delays,
so Theorem 2 does not apply.

[densecut.py](densecut.py) implements coefficient propagation
and both matroid oracles. It checks rank against independent
signed path-tuple expansion from [timelift.py](timelift.py) on
small DAGs, checks the linkage criterion and includes the mixed
cancellation above. The finite tests are not formal verification.
These results do not settle general deterministic polynomial-time
Exact Matching.
