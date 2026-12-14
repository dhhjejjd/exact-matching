# Exact matching near full odd girth

Take a bipartite graph with n vertices per shore, a red target k,
and a reference perfect matching M of parity opposite to k.
Let g be the minimum number of M edges in an alternating cycle
whose flip changes red parity. No such cycle means no solution,
by decomposing differences from M.

**Theorem.** For L=n-g, deterministic decision and witness recovery
take 2^O(L) poly(n) time. In particular L may be logarithmic for a
polynomial bound. The parameter concerns the supplied matching.
We do not need a projection or a bound on the size of a red jump.

Number the shores so M is the identity. Arc i to j has red bit
w(i,j), and parity label w(i,j) XOR w(i,i). Keep the identity
loops. Permutations are directed cycle covers, and we need odd
total label. Every odd closed walk contains an odd simple cycle
by splitting at repeats. Thus g is obtained by BFS with a parity
bit from each vertex to its opposite copy.

If g <= 2L, n <= 3L and ordinary subset DP on used columns with
a red-count index suffices. Otherwise any odd cover contains a
unique odd cycle D, with all remaining cycles of length at most L.
The difficulty is to track those remaining vertices without guessing
an arbitrary L-subset.

## Two small memories

Let B(v) contain u if the two directed distances between u and v
sum to at most 2L. Every such ball has O(L+1) vertices. To see
this, fix a shortest odd simple cycle C. At most L vertices are
outside C. If g <= 4L the size bound is immediate. Otherwise any
two distinct ball members on C lie together on an even closed walk
of length at most 4L, by joining round trips through v. Cut this
walk and C at the two members and exchange return portions. The
resulting two closed walks have odd total parity, so one has length
at least g. The other has length at most 4L and contains one of
the two portions of C. Thus all ball members on C are within
cyclic distance 4L of any one of them.

Enumerate D by a walk DP rooted at its least vertex s. Start there,
allow only larger internal vertices, and close only at s. Store
length, current vertex v, parity, red count and two visited sets:

* H contains all visited vertices in B(s).
* U starts at {s}. On stepping to a new j set U to
  (U intersect B(j)) union {j}.

Reject an internal j already in H or U, before updating. On closure
require odd parity and length at most n. Every accepted walk is
simple. Otherwise split at a repeated internal vertex. One closed
portion is odd, so the other has length at most L. If the short
portion goes through the root, that repeated vertex belongs to
B(s). Otherwise the vertex stays in U throughout the short portion,
since a closed walk through two vertices bounds their round-trip
distance. Both cases contradict acceptance. Simple cycles are never
rejected by these tests.

Here is the stronger property we need. Let Q be any simple cycle
of length at most L. When an accepted D enters j on Q, any previously
visited i on Q belongs to the preceding H or U. For i distinct
from j, exchange return portions of D and Q at i,j. The shorter
bound on the non-odd portion is now n+L-g=2L. If that portion
contains the forward path on D from i to j, i stayed in U.
If it contains the wraparound path, i is in H. Thus a first visit
to Q is detectable even when earlier visits outside both memories
are forgotten.

## Counting the remaining cycles without signs in the answer

Use two copies of the exterior algebra of dimension L, tensoring
their products componentwise over the rationals. For vertex i
take the vector v_i=(1,i,...,i^(L-1)) at distinct positive integer
indices and put e_i=v_i tensor v_i. The e_i commute and square
to zero. Use equal bidegrees and call bidegree (j,j) degree j.
This is the squared determinant lift as in
[Brand, Dell and Husfeldt, Extensor-Coding](https://arxiv.org/abs/1804.09448).
In a product of j distinct generators the coefficient on the first
j basis indices in both factors is the positive Vandermonde square.
For L=0 use only the scalar algebra.

Write m_Q for the product of e_i around Q times a formal variable
raised to its red count. Initialize the DP at s with

    product over short cycles avoiding s of (1 + m_Q),

where short means length at most L, including loops. At each
internal step to j multiply by

    product (1 - m_Q)

over short cycles through j avoiding the previous H union U.
Add the resulting algebra elements at merged states. By the
first-visit property, along any accepted D this removes each cycle
touching D exactly once, since (1-m_Q)(1+m_Q)=1. Products of
intersecting short cycles vanish. Hence after closure, in degree
n minus the length of D, the surviving collections cover exactly
the remaining vertices. Read the first-index coefficient described
above, adding the red count of D to the exponent. Each cover has
one root and contributes a positive integer. Intermediate subtraction
therefore does not cause false negative answers. This computes
weighted support, not ordinary multiplicities.

These products are efficient. They are exponentials of the signed
sums of the m_Q, truncated at degree L. Compute those sums by
closed-walk DP multiplying the generator of each tail and the red
variable for each arc. Repeats vanish. For initialization root each
short cycle at its least vertex by restricting to no smaller vertices.
For removal root at j. This counts each simple cycle once. The
negative exponential here even reduces to one minus the sum because
all its cycles contain j.

There are 2^O(L) poly(n) states and each algebra operation fits that
bound by subset coordinates. Bit lengths are polynomial: a cycle
sum has at most n^O(L+1) terms with polynomial-bit products, an
exponential needs powers only through L with denominator dividing
L!, and any path multiplies at most n+1 factors. Summing over at
most n^O(n) walks still costs polynomial bit length per coefficient.
For recovery, delete edges greedily while retaining a positive test.
Keep the reference **for labels only**: after deleting an identity
edge, omit its loop but keep its old bit in the parity definition.
Every remaining permutation has the same relative parity rule.
The odd girth cannot decrease. This proves the search bound.

[longodd.py](longodd.py) implements both branches and witness recovery.
It compares large-girth weighted spectra to direct permutation
enumeration. The small-girth branch reports support only.
The checks are finite, not
a formalization. A small odd cycle can make L linear, and the
arbitrary graph case is not settled here.
