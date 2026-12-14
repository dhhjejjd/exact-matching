# Localizing the crossing test, and a barrier to covering by faces

Two results concern the scalar search in [oddfacet.md](oddfacet.md).
First we weaken the hypothesis to a condition only at the requested
target. Second, even very local versions of the condition can
require linear dimension on an ordinary matching face, and going to
a family of smaller faces can cost exponentially many pieces.

## Only strict crossings matter

Use the TU projection Z and integer statistic w of oddfacet.md.
Among disjoint alternating flips at a perfect matching, consider
an inclusion-minimal nonempty group whose total Z change is zero.
Call it crossing if the two matching values before and after
switching the group lie **strictly** on opposite sides of k.

**Claim.** It suffices that every crossing group changes w by at
most two in absolute value. There is no restriction on other groups.
The same 2^O(h) poly(input length) bound holds with the same
[oracle IP dependency](https://hexagonmath.org/2612.01866v1)
as in oddfacet.md, for h projection coordinates.

Fix an integral projection value t. Suppose the continuous section
at t meets w=k but no matching there has that value. By integral
fibers there are matchings on both sides. Pick any pair straddling
k. As in [rootrow.md](rootrow.md), group their disjoint difference
cycles into minimal zero-sum groups for Z. The groups can be
switched independently. A group remains minimal after other groups
switch, and reversing the group negates all its columns together.

Orient this cube of group choices from its minimum w corner.
Let L be its largest step. There is a strict crossing of size L.
Indeed start at the minimum and take the other steps until first
strictly above k-L, possibly taking none. This occurs because the
maximum exceeds k. The resulting value is below k: the starting
value is below k, the last step if present was at most L, and
equality with k is excluded. Now take the reserved step.

Hence L <= 2. A unit step would fill the whole interval of the
cube by subset sums, so every nonzero step is two. The pair has
the same parity. Fixing either endpoint and varying the other shows
that **all** matching values at t have the same parity. This is
the only missing-value implication needed for the congruence
argument and convex tests of oddfacet.md. For search, run the
decision procedure with greedy edge deletions. Every difference
cube in a surviving subgraph was present before, so the local
promise persists. The global bounded-step endpoint search need
not be used here.

## A lower bound even for deep crossings

Let n >= 128 be even. In the complete bipartite graph with n
vertices per shore color exactly the off-diagonal edges red.
The target k=n/2 counts moved indices of a permutation. Fix any
integer 1 <= d <= n/32. Work inside an edge subgraph H. A deep
crossing is a single alternating flip from a count at most k-d to
a count at least k+d.

Let Z be an arbitrary real affine map on matchings of H. Suppose
its change is nonzero on every deep crossing, and its j-th
coordinate takes at most q_j distinct change values over such
crossings, with q_j >= 1. There is an absolute c>0 such that

    either   sum_j (q_j-1) >= floor(n/32),
    or       H contains at most exp(-c n) of all target permutations
             as a fraction of their total number.

In particular a TU projection satisfying the local test above
has h >= floor(n/32)/2 or covers only that exponentially small
fraction. Take d=2: a zero projected single flip crossing by at
least four would be a forbidden minimal group. Each TU coordinate
uses at most three values.

Thus even with different maps in different subgraphs, covering
all target matchings by such low-dimensional pieces needs
exponentially many pieces. This applies to ordinary faces of the
assignment polytope, which are specified by setting entries to
zero. It does not cover arbitrary subsets or impose a requirement
to cover all witnesses on a decision algorithm. This graph itself
is easy: moving any k indices in a single cycle suffices.
Compare the distinct [integer-test lower bound](midcuts.md).

## Density and a matching below the target

Call H dense if it misses fewer than n/16 diagonals and fewer than
n²/4096 off-diagonal entries. Otherwise a uniformly random target
permutation uses at least n/8192 missing entries in expectation.
This holds even for a fixed cycle type with k moved indices,
uniformly relabeled. Each diagonal is used with probability 1/2
and each other entry with probability 1/(2(n-1)).

Reveal the random relabeling one value at a time. Two outcomes at
a reveal have coupled completions by a transposition of labels.
Conjugation by that transposition changes at most four rows, so
the conditional expectation martingale has differences bounded
by four. Azuma's inequality bounds the probability of no missing
entry by exp(-n/(32·8192²)). Mixing the cycle types preserves the
bound. This proves the small-fraction alternative.

Now assume density and take a target permutation in H, if one
exists. An index is good if it misses at most n/32 off-diagonal
entries in each of its row and column. There are at most n/64
bad indices by counting missing entries. Reserve the good fixed
indices, at least 31n/64 of them.

We can fix exactly d more indices without touching the reserved
ones. At each step let pi be the current permutation. Choose a
moved i with available diagonal and good predecessor p and successor
q. At most n/16+2n/64 choices are excluded among at least k-d
moved indices. Choose another moved j distinct from i,p,q, with
u=pi(j) different from p and with p to u and j to q available.
This excludes at most 4+2n/32 choices. Replace

    p to i, i to q, j to u    by    p to u, i to i, j to q.

Only i becomes fixed. This works also when p=q. The resulting
anchor has weight k-d.

## A ring of independent path choices

On the reserved indices give arc i to j the vector cost of its
edge minus that of the diagonal at i, using the linear part of Z.
A directed simple cycle of length at least 2d is one deep crossing
at the anchor, so its vector sum is nonzero.

Build b=floor(n/32) disjoint four-vertex blocks. Each has two
paths from its entrance s to its exit t with unequal vector sums.
When choosing s after the first block require an arc from the
previous exit to s. Choose any fresh t. On fresh common out-neighbors
of s and in-neighbors of t choose a directed simple cycle C of
length 2d. If for each consecutive i,j on C the paths

    s to i to t,       s to i to j to t

had equal sums, the cost from i to j would equal the cost from i
to t minus that from j to t. Telescoping would give zero around C.
Keep one unequal pair and reserve only its four vertices, freeing
all other vertices of C.

Finally close the ring by a path from the last exit to the first
entrance through 2d fresh vertices. All choices above are possible
greedily. At most 4b+2d vertices are in use during a construction
step (the temporary cycle also fits this bound). Each new vertex
has at most four directed adjacency requirements, including the
last closing edge, each excluding at most n/32 choices among the
good fixed indices. The initial 31n/64 suffice.

Every choice of paths gives one directed simple cycle of length
at least 2d. Its change vector is a constant plus the sum of the
selected path costs. If coordinate j varies on m_j blocks, its
values include at least m_j+1 distinct numbers: start with the
smaller choice in each block for that coordinate, then switch one
at a time. Thus

    sum_j(q_j-1) >= sum_j m_j >= b.

The construction is algorithmic given the starting permutation:
a failed telescoping test exposes a zero crossing, and the ring
itself needs only a linear sequence of switches per coordinate
to exhibit the claimed number of values.

## Checks

[ringcut.py](ringcut.py) enumerates small subset-sum cubes, checks
the largest crossing identity when the target is missing, and tests
anchor repair and path packing with sampled dense supports. The
ring checks use positive scalar arc costs so the nonzero condition
is guaranteed. These finite checks do not formalize the proof or
implement the integer programming subroutine. The unrestricted
deterministic polynomial-time question remains open here.
