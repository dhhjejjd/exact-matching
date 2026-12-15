# Constrained vertex deletions and Exact Matching with dense patches

**Slot theorem.** Let H be any undirected graph. Choose one vertex
from each of t lists (slots), with all choices distinct, so that H
minus the chosen vertices has a perfect matching. Between any two
slots we may specify a binary constraint. Assume that no constraint
forbids a whole d by d rectangle of names, d >= 1. Decision and
witness recovery take deterministic 2^poly(t,d) poly(input size)
time. The constraint graph need not be a matching.

**Application.** In Exact Matching let the red graph be arbitrary
and cover the blue edges by p supplied bipartite relations as in
[patches.md](patches.md), each with no empty d by d rectangle.
Then exact blue count and witness recovery are jointly FPT in p,d.
This improves the polynomial exponent of the earlier enumeration
and drops the sparse orientation hypothesis of [holes.md](holes.md).
Both statements concern promised inputs. Checking the promises by
n^d enumeration is not part of the algorithms.

## 1. A row oracle for ordinary matching

We use the generic skew Tutte matrix over the rational function
field with one independent variable per edge. We need the following
classical result, including its algorithmic content:
[Cunningham, Matching, matroids, and extensions, Theorem 20 and
discussion on p. 536](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22).
Nonsingularity of **any square submatrix** can be tested in
deterministic polynomial time via perfect path-matchings. For
row and column sets I,J take the graph on their union, with
terminals I minus J and J minus I. Seek disjoint paths pairing
the two terminal sets across, covering the other vertices off the
paths by matching edges. Edges inside either terminal set are
irrelevant. A support permutation alone would not be a valid test.

At a recursion node add a set U of t new independent vertices
adjacent to all originals. If the resulting graph has no perfect
matching, reject. Otherwise its Tutte matrix is invertible. Write
M for its inverse. Jacobi's complementary minor identity and the
above test give a polynomial oracle for any square minor of M.
Thus one can select a row basis on any column set: maintain an
invertible minor and accept a new row if some additional column
extends that minor. This criterion follows by eliminating the
current pivot columns. There is no need to construct field entries.

For an ordered list W write F(W) for the Pfaffian of M on that
list, zero on repeated names. For distinct even lists it is
nonzero precisely when deleting W in the padded graph leaves a
perfect matching, by Jacobi and the squared Pfaffian identity.
In particular test an assignment by prepending U to its t names.
All references below to a feasible deletion include U even if
only t-2 slots are being assigned. After deleting U that smaller
question concerns H itself. A recursive call can use its own
fresh padding.

## 2. Recovering a linear test from failed extensions

A branch fixing slot i to x deletes x from H, removes that slot,
and restricts every other domain by distinctness and compatibility
with x. Branching on a set of exceptional choices means trying
these smaller calls and, if all fail, deleting those choices from
the current domains. Restrictions preserve the forbidden-rectangle
promise. With no constraints, ordinary matching with a separate
dummy adjacent to each list suffices.

Fix a slot a. Keep the same M throughout this node. Start a set
of columns K with U. Process every b different from a in turn.
Omit a,b and their incident constraints. Seek

    m = 2t(d-1)+1

solutions of the remaining problem by recursive calls, deleting
after each success its used name from each corresponding remaining
domain **in these searches only**. Thus each outside slot sees
distinct names across the witnesses. With no outside slots one
may reuse the empty witness. For each success try all choices at
a,b to complete it in the current node, by ordinary matching.
Return immediately upon success.

If the search stops before m, branch on all the previously used
outside slot/name choices for this b. In the avoiding case there
is no remaining witness with a,b omitted. Thus for any tuple
satisfying the outside constraints, the coefficient of the entry
M[x,y] for slots a,b in expansion along slot a is zero: it is,
up to sign, the Pfaffian on U and the outside tuple. This remains
true after subsequent restrictions.

Otherwise retain the m witnesses, adding their names to K.
For each i in {a,b} and each outside slot j, branch on the names
at i that forbid at least d of the m recorded values at j.
There are at most (d-1) binom(m,d) per test, by taking d columns
of the forbidden relation. Here and below test the binary
constraints alone. Repetition of vertices is handled by Pfaffians.

In the avoiding case, for any compatible x at a and y at b there
is a witness compatible with both across all outside constraints:
at most 2(t-2)(d-1) witnesses are excluded. Write T for U followed
by that witness. M[T,T] is invertible. Since extension failed,

    M[x,y] = M[x,T] M[T,T]^{-1} M[T,y].

Indeed the two-index Schur complement is skew and singular, so
its off-diagonal entry vanishes. If x or y is already in T, or
they coincide, the same identity holds by repetition. This is
where failed extensions replace an entire block of unknown rank
by a bounded list of columns.

Partition the remaining domain of a by the bit pattern of its
compatibility with all recorded outside choices from successful
batches of m. Within a cell and for a fixed y, a single witness
works for all x compatible with y: the pattern of exclusions from
the x side is constant. Thus for any **fixed choices at all other
slots** satisfying their mutual constraints, the full Pfaffian
on compatible x in the cell is a linear functional of

    M[x,K].

To see this, expand along a. The dummy columns are already in K.
For each b the coefficient either vanishes or one uses the displayed
identity with a witness independent of x on the indicated domain.
The other choices may contain repetitions, which simply give zero.
Witnesses used in an identity need not survive later restrictions:
the identities hold in the original fixed matrix.

## 3. Keeping representatives after compatibility tests

For each cell take t(d-1)+1 successive row bases on K, removing
each basis before taking the next. Include empty bases if the
rank vanishes. Let S be their union. For every other slot j branch
on each name there forbidding at least d members of S. The same
rectangle bound applies with |S| in place of m.

For any surviving choices at the other slots at most (t-1)(d-1)
members of S are forbidden in total. One whole basis remains
compatible. It spans every row outside S in the cell, since those
rows were available at every stage. Hence if an unselected x
gives a nonzero Pfaffian, some compatible selected row does too
by linearity. A repeated name cannot give that nonzero value.
Try the branches fixing a to each selected name. If all fail,
the cell has no solution in the remaining domains. Exclusions
made while processing cells only shrink later domains; every
excluded choice was separately tried.

There are O(t^2 m + t) columns and at most 2^O(t^2 m) cells.
The number of bases, their sizes, and all exceptional lists are
bounded by 2^poly(t,d). Every recursive call removes at least
one slot. Trying all pairs for a fixed witness is polynomial
work without further recursion. This proves the slot theorem.

## 4. Returning to dense blue patches

Use n original vertices. A patch has a left and a right list,
which may overlap. A solution assigns each chosen blue edge to
one patch and orientation. Each name is used only once globally.
Count blue edges by summing the selected side sizes, one side
per patch. The rectangle promise uses the actual relation, with
diagonal entries absent.

We use two facts from [sides.md](sides.md) and [holes.md](holes.md).
Relaxing a patch to a complete relation gives one compatible type
pair. Mandatory unary slots can be forced by red dummy vertices,
one per slot. A left/right pair of such slots prepays one unit
of the target. The relaxed problem with at most 2p types is FPT.

Also, between two solutions of the same relaxed target, changes
split into independently selectable bundles preserving that target.
Recall why the bound is on actual assignments. Red alternating
paths and type reassignments change two signed units of assignment
counts, and type-pair edits change two signed units of opposite
degree discrepancy. Keep red alternating cycles as separate zero
events. Minimal balanced groups tour opposite units with at most
two departures per type, since a repeated departing type and sign
would split the tour. Thus at most two old assignments are lost
and two gained per side per group. With r=2p, each group's count
change has magnitude at most r. Grouping the scalar changes into
minimal zero sums takes at most 2r groups per bundle by the
alternating partial-sums argument in sides.md. Consequently a
bundle loses and gains at most 4r names per side. Red components
are disjoint, and type-pair edits remove only available copies.

### Choose a gap in sizes

Start with B=1 and form

    D = 4r(2pB + 4pd),     C = B+1 + d(D+3d) + d.

Try p+1 consecutive gaps (B,C), setting the next B to the
previous C. One gap contains no patch size of a fixed solution Q.
Guess the small patches and their exact sizes at most B. All
others are large, of size at least C. All bounds depend only on
p,d. We argue on a branch agreeing with Q.

Give small patches exactly their guessed numbers of slot pairs,
temporarily ignoring the compatibility within each pair. Require
at least C pairs in each large patch by C slot pairs plus free
assignments. Find any relaxed solution P at the target or reject
this branch. Erase the large dummy vertices and regard their
assignments as free types again. Retain all small dummy vertices.
Q can use those small dummies in paired order according to its
actual blue edges. P and Q now have the same residual target.

### Fix the few difficult names

For each large patch side let S be its P selection and T the
opposite P selection. Mark as heavy every name on that side with
fewer than D+3d actual neighbors in T. There are fewer than d:
otherwise d such names together miss at least d common members
of T by the choice of C. Other names are light.

Select the bundles needed to bring in every small dummy edge
from Q, at most 2pB bundles, including red cycles when necessary.
Also protect each large Q pair touching a heavy name on its side,
by bringing in its two endpoint assignments. If a heavy name
assigned there by P is absent there in Q, remove that assignment.
This costs at most two events per heavy name, hence at most 4pd
additional bundles. Assignments already agreeing cannot be lost.
The resulting relaxed solution has all small pairs correct, no
unprotected heavy assignment and at most D losses and D gains
per large side.

Guess each new large size within D of its P size, keeping the
total exact. Do not reimpose the old lower bound C. Guess the
protected pairs as in holes.md, specifying both heavy names or
one heavy name and a light partner slot restricted to its actual
neighbors. Exclude heavy names from every other slot. Reserve

    |S| - D - 2d

additional unary slots on each side for light members of S.
The remaining slots accept all light names of that side.
Impossible size guesses are discarded. The bundle solution fits:
even setting aside every protected pair costs at most 2d retained
names per side.

Put **all large unary slots** into the red graph as mandatory
dummy vertices. On that graph apply the slot theorem to the at
most 2pB small slots, reinstating their pair constraints. Their
domains contain originals only. Deleting the small selections
and matching the remainder forces exactly the guessed large
selections and red edges.

Finally each selected light name has at least d neighbors on
the selected opposite side, since at most D+2d old names were
lost. Heavy names have distinct certified partners. A Hall failure
would give deficient sets on both sides with no edges across,
each containing a light name and hence of size greater than d.
This contradicts the rectangle promise. Recover the blue edges
by ordinary matching in each large patch. This proves joint FPT.

## Verification and limits

[slotpivot.py](slotpivot.py) tests the slot recursion against
direct tuple search, including overlapping domains, simultaneous
constraints and nonbipartite graphs. Mixed minors now use the
even-factor reduction above and Pap's Simple-Augment as given
in [Babenko, Algorithm 1](https://arxiv.org/pdf/1004.2115#page=4).
The original path enumeration is a small reference for
`check_minors()` only. The dense-patch corollary is a hand proof, with
no end-to-end implementation or formal verification here.

The algorithm uses nonvanishing of generic principal Pfaffians
for ordinary matching, not the support of an exact-color coefficient.
An arbitrary blue relation may have large empty rectangles. Neither
the parameter bound nor the argument gives deterministic polynomial
time for unrestricted Exact Matching.

