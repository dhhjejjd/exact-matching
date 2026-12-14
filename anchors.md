# Exact Matching from shortcuts at two specified matchings

Use a simple undirected graph with red and blue edges. Write w for
red count. Let A and B be supplied minimum and maximum perfect
matchings of values a and b. Standard optimization checks their
extremality. Write n for the number of vertices.

For L >= 2 say F passes the following test. For every **ordered**
list of L distinct edges of F, with endpoints arbitrarily ordered
as (u_i,v_i), some i < j has v_i adjacent to u_j. This is a
condition on one matching. It is directly checkable in n^O(L) time.
For example, partitioning all oriented edges of F into fewer than L
classes with the indicated adjacency for every ordered pair of
distinct underlying edges in each class suffices.

**Theorem.** If A and B pass, deterministic Exact Matching with
witness recovery takes n^O(L鲁) time, with no bound on single-cycle
weight changes. For a given k between a and b only the closer
extremizer must pass. One need not find or verify special properties
of any other perfect matching. The algorithm can report that a
supplied anchor fails the test, which does not imply infeasibility.

With C = 120L and E = C虏(8L+310), if b-a >= 7E then throughout
[a+E,b-E] the attainable weights are exactly the integers in the
globally attained residues modulo a computable period at most C.
A promise version for interior targets admits a fixed-parameter
algorithm described below.

The path-shortening approach of [El Maalouly, Haslebacher and
Wulf](https://arxiv.org/abs/2401.03924) motivates this test.
Their condition examines alternating paths for all perfect matchings
and permits additional types of shortcuts. Here we require a single
chord for arbitrary ordered lists, but only at designated extrema.
We use the [subset-sum interval lemma](integer.md) and the
[endpoint theorem of El Maalouly, Haslebacher, Taubner and Wulf](https://arxiv.org/pdf/2506.22619#page=8).
We make no priority claim.

## 1. Small representatives of residues

For any modulus d >= 1 and any attained residue, a matching Y of
that residue exists with

    |A minus Y| <= h = 4L(d-1).

Minimize this distance. On a difference cycle write the A edges as
(u_i,v_i) and the Y edges as (v_i,u_(i+1)), in cyclic order.
There are at most d-1 cycles since among any d signed changes back
toward A a nonempty consecutive group sums to zero modulo d, by
repeated prefix sums.

Cut each list of A edges into disjoint full blocks of 2L and a
possible final shorter block. In each full block use the test on
positions 1,3,...,2L-1. A chord v_i u_j with j-i >= 2 replaces the
Y edges from index i through j-1 by that chord and the intervening
A edges of indices i+1 through j-1. The number of missing A edges
strictly decreases. The modifications have disjoint vertex sets across
full blocks. If there were d full blocks, a nonempty subcollection
would preserve the residue by the same prefix argument. Hence there
are at most d-1 full blocks in total and at most d-1 remainders.
This proves the bound, including d=1. In particular w(Y) lies in
[a,a+h].

## 2. Packing bounded gains without bounding original cycles

Assume A passes. We construct disjoint A-alternating cycles with
positive gains at most C and total gain at least 2(b-a)/3.

For a cycle of A symmetric-difference B use the previous indexing
with B in place of Y. Its gain g is nonnegative by minimality.
Ignore zero and keep the entire cycle if 0 < g < 60L.
Otherwise form the prefix sum before position i of

    w(v_i u_(i+1)) - w(u_i v_i),

where w on an edge is its red indicator. As changes are at most one
in absolute value, the first hits of levels 0,...,g-1 supply g
strictly increasing sample positions. Split this list into chunks
of 60L to fewer than 120L samples, folding a short tail into the
last chunk.

Within each chunk consider inclusive intervals of samples from i to j
(here i,j denote the original edge positions) spanning at least ten
level steps and having the closing edge v_j u_i. This edge closes
the intervening B edges and the A edges i through j into a cycle.
For r samples covered, its gain equals

    r-1 + w(v_j u_i) - w(u_j v_j),

between r-2 and r. In particular it is at least 9r/11. Select
disjoint inclusive intervals covering as many samples as possible
by ordinary interval dynamic programming.

Fewer than 10L samples remain uncovered in each chunk. Otherwise take
every tenth uncovered sample to get L positions. In reverse order
the test gives a closing edge. The resulting interval spans at least
ten steps. Every selected interval meeting this new one is entirely
inside it since neither endpoint was covered. Replacing those intervals
covers strictly more samples. Thus more than 5/6 of the samples are
covered. The retained fraction in gain is at least (9/11)(5/6) > 2/3.
Disjoint sample intervals use disjoint A edges and hence disjoint
vertices, also across chunks. No sign assumption on the individual
prefix increments was needed.

## 3. Robust interpolation

Start d=1 with the packed gains. Put R=floor(C/d). While some q
between 2 and R has

    sum of current gains not divisible by q d < C (4L(d-1) + 102R),

drop these gains, multiply d by q and recompute R. Each retained
gain is divisible by d. Old d values sum to at most C and old R
values to at most 2C, so total discarded weight is at most
C虏(4L+204).

For k in [a+E,a+2(b-a)/3-E] take any representative Y of its residue
modulo d missing at most h edges of A, if one exists. Suppress packed
cycles missing any A edge in Y. At most h cycles are suppressed,
costing at most 4LC虏. The remaining retained gains total

    S >= 2(b-a)/3 - C虏(8L+204).

After division by d, for each q in [2,R] at least 102R items are
nonmultiples of q, because before suppression the corresponding
original mass was at least C(h+102R). There are at least 100R
items in total even for R=1, since a nonempty target interval implies
2(b-a)/3 >= 2E. With y=w(Y), both k-y and S-(k-y) are at least
101C虏. The interval lemma in Section 2 of [integer.md](integer.md)
applies since 101dR虏 <= 101C虏. A subset of these gains sums to k-y,
and flipping those cycles in Y constructs the desired matching.

The proof also works with C replaced throughout by the maximum packed
gain (at least one for a nonzero width). A useful smaller-instance
test for a chosen modulus d is to keep all multiples of d. If at least
h+floor(C/d)-1 gains equal d and the kept total is T, the same argument
works already for h <= k-a <= T-hC. After suppression there are at
least floor(C/d)-1 unit coins in scaled coordinates. These fill the
interval as each other coin of size at most floor(C/d) is added.

## 4. Decision and the common period

Reject targets outside [a,b]. Exchange red and blue if necessary to
work from the nearer extreme A. If b-a >= 6E and k-a >= E, then
k-a <= (b-a)/2 <= 2(b-a)/3-E. Try every matching omitting at most
h edges of A by enumerating the removed pairs and re-pairing their
endpoints. A representative of the required residue suffices by
Section 3. If none exists Section 1 rules out k. Use subset-sum
dynamic programming to recover the cycle flips.

Otherwise k-a <= 3E. Enumerate partial matchings of at most 2(k-a)
edges and minimize the completion, as justified by the cited Theorem 9
since an attainable k has rank at most k-a+1 among distinct weights.
This proves the claimed runtime. The exponent can be impractical.

When both extrema pass, apply Section 3 from each side. For width
b-a >= 7E the two intervals overlap in width at least E/3, more than
the least common multiple of the two periods. In original red counts
the two residue tests agree on this overlap and hence everywhere as
periodic predicates. Their common predicate has the gcd as a period
by B茅zout. It is exactly the set of globally attained residues modulo
that gcd: each accepted class has an attainable representative in
the overlap and no globally attained value fails the predicate.

## 5. Optional faster interior search

Under the shortcut promise, finding the representative in Section 4
can be done in f(L) times a polynomial in n. The reference code also offers
direct enumeration via `use_colors=False`. Index the A edges in binary. Enumerate projections
to at most h(h-1)/2 bit positions as colorings. Any h or fewer edges
can be colored distinctly by retaining one distinguishing bit per pair.
The number of projections is bounded by a function of h times n since
(log n)^s <= c_s n for each fixed s.

For each coloring find disjoint alternating cycles using at most h
distinctly colored A edges. Use both orientations (u,v) of each A edge
as states, with transitions to (x,y) when vx exists and the underlying
edges differ. Charge the transition w(vx)-w(uv) modulo d. For each
start keep reachable last states, used color sets of size at most h
and residues, extending only to fresh colors. Close to the start with
one final transition. The resulting tables of cycle color sets and
residues combine by disjoint color-set union and residue addition,
including the empty choice. Distinct colors ensure distinct A edges
and disjoint vertices. Predecessors recover the cycles. This gives
the stated parameter dependence for interior targets, excluding the
brute-force verification of the promise.

## 6. Scope and tests

Take two complete bipartite diagonal blocks X_i to Y_i of size r per
side and join opposite blocks by the two diagonal cross matchings
only. Within each block color the identity blue and every other edge
red. Make the cross edges red. The internal identities and cyclic
shifts are extrema passing L=5 by block and orientation. A single
cycle has gain r. The third matching made of cross edges has a long
alternating path following

    X1_j, Y2_j, X2_j, Y1_j, X1_(j+1), ...

Its selected X1 to Y2 edges have no off-diagonal links between their
endpoints and no same-side chords. This illustrates why requiring
shortcuts at every matching can be more restrictive on this family.
Conversely a long bare cycle can fail our test at both extrema.

Run `python check_anchors.py` with NetworkX 3.x and the sibling
modules. [anchors.py](anchors.py) verifies its chosen anchor and
raises ValueError on failure. It accepts optional specified extrema
and does not search for better tied extrema. Tests cover small graphs,
long-cycle packing and an odd target requiring a change to the anchor
before using the supplied swaps. No Lean formalization or priority
claim is made. The unrestricted problem remains unresolved here.

