# Isolating a red count in a hidden union of products

Suppose that the target matchings can be covered by the red-count
slices of independent choices on disjoint sets of edges. The pieces,
edge partition and choices need not be given. This includes products
of long cycles in arbitrary edge order. The relevant parameter here
is the **span of the local red counts**, even if a choice changes
many edges.

**Theorem.** On $m$ ordered edges let there be at most $s$ pieces.
Each piece is a Cartesian product of finite sets of distinct local
edge subsets on disjoint blocks, with optional fixed coordinates.
Its slice at red count $k$ consists entirely of target matchings,
and the union of the slices is the target family. Other counts need
no promise. Use the bounds

* $b$ on the number of distinct directed incidence differences
  between options of the same block, over all pieces combined,
* $D\ge1$ on the difference between maximum and minimum red
  counts within any one block.

There is a deterministic list of nonnegative integer edge weights,
depending only on $m,b,s,D$, of length and maximum weight

$$
(m+b+s+1)^{O(1)}(D+1)^{O(\sqrt D)}.
$$

For each nonempty family satisfying the promise, some list member
has a unique minimum on that family. The list can be generated
within the same asymptotic time bound. In particular for polynomial
$b,s$ this gives a polynomial-time test up to
$D=O((\log m/\log\log m)^2)$. The successful list member can depend
on the target and the graph.

For products of cycles there are only two options per component.
The same theorem allows unbounded option counts when the difference
catalogue is small. In contrast, listing all primitive balanced
exchanges of length up to $2D$ can cost $b^{O(D)}$. For instance,
one binary choice of gap $D$ can balance any $D$ distinct unit
choices. We bound just the exchanges needed after an initial pricing.

This develops the [hidden cover method](cover.md). For background
on proximity and isolation see [Eisenbrand and Weismantel](https://arxiv.org/abs/1707.00481)
and [Fenner, Gurjar and Thierauf](https://arxiv.org/abs/1601.06319).
The additive input below is the homogeneous progression theorem of
[Conlon, Fox and Pham, Theorem 1.2](https://arxiv.org/pdf/2311.01416#page=2).
An alternative for known local variables and bounded individual
degree is [Shpilka, TR26-314 revision 1, Theorem 1.1](https://eccc.weizmann.ac.il/report/2026/314/revision/1/download/#page=3).
Here only the edge coordinates are available to the list generator.

## 1. Two facts about deviations

Let $t=t(D)$ be the first positive integer such that every $t$-element
subset of $[D]=\{1,\ldots,D\}$ has subset sums containing $2D+2$
consecutive multiples of some positive integer $d$. Include the empty
sum. At $D+1$ this holds vacuously. Applying the cited theorem inside
$[2D+2]$ gives $t=O(\sqrt D)$. No unknown constant is needed to
generate the list. Test successive sizes by enumerating the subsets,
computing their subset sums up to $D^2$, and checking progressions.
This takes $(D+1)^{O(\sqrt D)}$ time.

Consider a sequence of nonzero signed gaps of magnitude at most $D$,
with total of magnitude at most $D$ and no nonempty zero-sum
subsequence.

1. Its length is at most $2D-1$. If nonempty, append the negative of
   its sum to get a minimal zero sum. Start with a positive term and
   add a term opposing the running sum. The proper prefix sums,
   including zero, are distinct in $[1-D,D]$.
2. Fewer than $t$ distinct positive gaps occur, and likewise for
   negative gaps. Otherwise the distinct positives have subset sums
   containing $a,a+d,\ldots,a+2Dd$ with $a>0$, discarding zero if
   necessary. The total of the negative magnitudes is at least
   $a+2Dd-D$. Repeatedly take a nonempty group of at most $d$ of
   these magnitudes with sum divisible by $d$, until fewer than $d$
   remain. This is possible by prefix sums modulo $d$. The groups
   total at least $a$ even after discarding the remainder. Each costs
   at most $dD$. The first accumulated group sum reaching $a$ is
   therefore on the progression. This yields a forbidden zero sum.

Write $K=2t-1$. Including gap zero, the sequence uses at most $K$
different gap values.

## 2. First digit and a common reference

Let $r$ be the red incidence vector. Each digit has weights
$w_i=a^i\bmod p$ for $0\le i<m$, using $0^0=1$. To avoid $N$
specified nonzero inner products with integer vectors, it suffices
to choose a prime above $(m-1)N$ and the absolute coordinate bound.
Indeed each forbidden equality gives a nonzero polynomial modulo $p$
of degree at most $m-1$. Enumerate all seeds $a$ in the field.

For the first digit avoid zero and equal prices on distinct directed
moves. Also avoid zero price on every nonzero vector

$$
(r\cdot v)u-(r\cdot u)v
$$

for two moves $u,v$. There are at most $b+2\binom b2$ conditions
altogether and the coordinate bound is $2D$. In particular different
blocks in a piece cannot have equal slopes for transitions of
nonzero gap, because their supports are disjoint. This choice works
for every piece at once.

Fix a nonempty slice of a piece and subtract the fixed red count from
$k$. In each block minimize price minus $\lambda$ times red count.
As $\lambda$ increases from negative to positive infinity the minimizing
counts increase from local minima to local maxima. Ties between
different options of equal red count are impossible. At any breakpoint
only one block can tie. Choose a breakpoint where the two extreme
totals bracket $k$, and call that block exceptional. If there is
no breakpoint, the unique ordinary optimum already has count $k$.

In all other blocks take the unique reduced-price minimizers as a
common reference. Consider **any** first-digit minimum at the target.
Record its changes from the reference on the ordinary blocks. Each has
nonzero gap, since a more expensive choice at the same count could be
replaced. Their gap sum has magnitude at most $D$, since the exceptional
block brackets the required residual count. No nonempty subcollection
sums to zero. Reverting it would strictly decrease reduced price and
hence price at the same count.

By Section 1 fewer than $2D$ ordinary blocks change. For any given
nonzero gap, a change must be among the $2D$ cheapest offers of
that gap from the reference, retaining only the cheapest per block.
Otherwise there is a cheaper offer in an unchanged block. Reverting
the expensive change and taking the cheaper one preserves the count.
Consequently **all** first-digit winners in this piece use a common
pool of at most $C=\min(b,4D^2)$ ordinary changes. The reference and
the pool are only used in the proof.

## 3. Second digit and cycles on gap values

For each pool avoid a zero second price on every nonzero signed sum
of at most $2K$ distinct pool vectors. It is enough to consider sums
with coordinates in $\{-1,0,1\}$, since they will be differences of
two complete choices. Across all pieces this takes at most

$$
N_2=s\sum_{j=1}^{\min(C,2K)}2^j\binom Cj
$$

conditions. The second seed can depend on the first. The list tries
all pairs.

Two lexicographic winners in a piece with the same exceptional
option and the same multiset of nonzero ordinary gaps must coincide.
For each block where they differ, draw an arc from its gap in the
first winner to its gap in the second, using zero for the reference.
There are no loops since each local count has a unique cheapest
option. The directed multigraph is balanced, including at zero.
If nonempty it contains a simple cycle of length at most $K$.

On this cycle alone exchange the two winners' options. Each resulting
choice is legal and has the target count, since the gaps telescope.
The two price changes are opposite, so both vanish lexicographically.
Yet the change vector is nonzero by disjointness, and it uses at most
two pool vectors per arc, contradicting the second digit.

There are at most $D+1$ cheapest exceptional options, one per count.
The gap multiset has at most $K-1$ types with multiplicities at most
$2D$. Hence the number of distinct remaining global winners is at most

$$
H=\min\left(2^m,\ s(D+1)
\sum_{i=0}^{K-1}\binom{2D}{i}(2D)^i\right).
$$

A final digit separating their at most $\binom H2$ pair differences
isolates one matching. Identical edge sets in different pieces
count only once. A digit with prime $p$ can be appended by multiplying
the previous combined weight by $1+m(p-1)$ and adding the digit.
All primes, list sizes and weights have the claimed bounds by
Bertrand's postulate. The empty edge set can be handled directly.

## 4. A version with intersecting moves

Here is another sufficient condition, with a larger parameter cost.
For each target matching $P$ of each piece, suppose there is a list
of directed moves at $P$ with distinct nonzero incidence changes, each of
gap at most $D$ in magnitude, and each carrying a nonempty set of at
most $L$ tokens. Assume the following.

* Every subfamily with pairwise disjoint token sets gives a legal
  simultaneous change at $P$ by adding its vectors. When the gaps
  sum to zero the result is in the same target piece.
* Every other target in the piece is obtained by such a subfamily.
  The total catalogue of distinct vectors over all bases has size
  at most $b$.

At a first-price minimum $P$ we only need nonzero, distinct prices on
the catalogue. Any other first minimum decomposes into moves, which
can be grouped into minimal zero sums of length at most $2D$. Every
group has zero price by optimality and additivity. No zero-gap move
occurs. Within a group each move is the cheapest of its gap avoiding
the tokens of all other moves there. A cheaper one could replace it.

For a fixed gap list the moves occurring this way in increasing price.
Write $X_i$ for their tokens and $Y_i$ for the other tokens of one
witness group per move. Then $X_i$ misses $Y_i$ and $X_i$ meets
$Y_j$ for $i<j$. Pad the sets to sizes $L,(2D-1)L$ with private
tokens. The skew set-pairs bound gives at most $\binom{2DL}L$ moves.
Indeed assign distinct tokens Vandermonde vectors in dimension $2DL$.
Pair the exterior products for the two lists by wedging them to top
degree. The pairing matrix is triangular with nonzero diagonal, so
its rank is at most the dimension of the $L$th exterior power.

Thus $C'=\min(b,2D\binom{2DL}L)$ moves cover all first minima
from $P$, giving at most $2^{C'}$ winners per piece. Separate pairs
within each piece and then across its winners. This is fixed-parameter
in $D,L$ with polynomial dependence on $m,b,s$. For example disjoint
alternating cycles can use vertex sets as tokens, though both the
cycle catalogue and token bound may be large.

## 5. From isolation to Exact Matching

Put $z^{r_i}u^{w_i}$ on edge $i$ of the skew matrix. At a successful
trial the lowest $u$-degree at red count $k$ has coefficient $+1$ or
$-1$. A nonzero coefficient always certifies a target matching.
Recover one by retaining a nonzero coefficient while deleting edges
one at a time. Exact interpolation is polynomial in the degree bounds
and graph size. Alternatively set $u=2^{m+2}$ and extract the red
coefficient. Its balanced digits recover the signed weight sums.
Only the successful trial needs to isolate, and other weights may
cancel completely.

[moveprice.py](moveprice.py) implements the blind generators and
small checks, including a tie on the alternating six-cycle of
three blocks and three gap values. It also enumerates signed deviation
multisets through length $2D$ for $1\le D\le8$. The
function `product_weights` implements Sections 1–3. The simpler
`weights` implements Section 4. For products its optional
`blocks=True` uses a shortcut with one token per block. Between
two first minima, a minimal balanced group changes at most $2D$
blocks. Its direction is a difference of two subsets of size at
most $2D$ of the common pool at a fixed first minimum. Avoiding ties
on such directions suffices, since all groups between two winners
must have zero price. The conservative prime bounds can be large.
The tests are finite checks, with no proof-assistant formalization.

For an application see [positive filters versus hitting](signfiber.md).
No polynomial bound on the catalogue or number of pieces for general
Exact Matching is established here.
