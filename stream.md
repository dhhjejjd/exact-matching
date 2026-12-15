# Reusable matching summaries by one-splice redundancy

Let G be any finite simple graph on 2n vertices with integer
edge costs w. A step flips one alternating cycle at any perfect
matching. Suppose at most s distinct nonzero **absolute** step
costs occur, with no restriction on their sizes. A splice takes
two matchings and chooses either side independently on every
component of their symmetric difference.

**Theorem.** For fixed s a stream of perfect matchings can be
reduced deterministically to at most C(s) of the input matchings.
From the retained matchings and G one can recover a witness for
every cost seen, in polynomial time. Other recovered costs are
also genuine but need not have been seen. Summaries for the same
graph and reference can be merged and reduced again, arbitrarily
often. No list of step costs or edge representation of the lifted
coordinates below is needed. The bound s suffices.

The key is a deletion certificate. In any sufficiently long list
three entries occur in order such that the middle **vector value**
can be recovered by one splice of the outer two. This works even
after either endpoint is replaced by any other witness of its
vector. We give a direct proof by integer rounding in a zonotope.

In particular some bounded number of perfect matchings generates
the whole spectrum by iterated splicing. This does not find those
seeds from G in polynomial time. Processing all perfect matchings
may take exponential time. The summary bound is between updates,
not a bound on recovery workspace or on the number of bits in a
matching. For fixed s the update work is polynomial per item and
recovery uses n^O(s) times a parameter-dependent factor and
polynomial bit arithmetic. Assume n>=1 and s>=1, as a constant
spectrum needs just one witness.

### Background

We use the path argument of [faces.md](faces.md). Related
bounded-vector interpolation appears in fermionoid's
[vector projection draft, Sections 1, 3 and 4](https://github.com/fermionoid/deterministic-exact-matching/blob/ec2b9d05da7a5ce402e22987cbb4cf948a3df806/research/vector-projection.md).
Their [BvN draft](https://github.com/fermionoid/deterministic-exact-matching/blob/ec2b9d05da7a5ce402e22987cbb4cf948a3df806/research/solid.md)
addresses finding solutions via edge-linear coordinates on
special graphs. Here the input to compression is a supplied list,
possibly partial. We use a common-chamber test on **raw** cycle
histograms and do not assume such linearity. The claims concern
matching support, independently of Pfaffian cancellations.

## 1. Latent bounded coordinates

Use a fixed perfect matching A, obtained by ordinary matching.
Index the actual positive step sizes by g_1,...,g_t, t<=s.
For M write H(M) for the signed histogram of flips from A to M
on their difference cycles, omitting zero changes. Counts are
positive for cost increases and negative for decreases.

Take a matrix with rows e_i+e_j-e_k for all g_i+g_j=g_k,
including i=j. Take an integer row basis of its rational nullspace
(only rational spanning is required), as rows of P. Pad with
zero rows to s. Entries can be bounded by D=s! 2^s by solving
on a nonsingular pivot minor and clearing that determinant.
The cost row g is in the row span. Thus V(M)=P H(M) determines
w(M)=w(A)+g H(M). We need not compute P.

On a step of signed cost ±g_i the V change is ±column i of P.
Indeed assign these labels to polytope edges and zero to zero
steps. Two-faces of a binary polytope are triangles or
parallelograms by injective projection to two coordinates on
their affine hull. Triangle sums vanish by the chosen relations,
and opposite steps cancel on parallelograms. Since the face
complex including the polytope is contractible, all boundary
walk sums vanish. Adjacent matchings differ by one cycle and
vice versa by the difference-cube argument in faces.md. The
path along A's difference cycles gives the stated V. In particular
for any endpoint witnesses their difference cycles give a list
of bounded vector steps with the correct total, and **every**
sublist sum is realized from the first endpoint by a splice.

## 2. A uniform box lemma

Let S be all nonzero integer columns of dimension s with entries
in [-D,D], including the coordinate vectors. There exist a finite
set of integer normals F and a positive integer L depending only
on s,D with the following property. Let x,y,z be integral vectors
congruent coordinatewise modulo L. Suppose for each f in F

    sign f(y-x) = sign f(z-y),                             (1)

with zero a separate sign. For **any** list of columns of S
summing to z-x, a sublist sums to y-x.

Take F to contain both primitive normal orientations to all
independent sets of s-1 columns of S, with ±1 in dimension one.
Put m=|S| and T=max |f v| over these normals and columns.
For any subset J of columns let V_J be its matrix. Choose C>=1
uniformly large enough that every integer residual in the lattice
V_J Z^J of infinity norm at most mD has an integer preimage
of infinity norm <=C. This is effective by finite enumeration,
testing lattice membership first by integer normal form.
Choose K>2mT+2. Take L divisible by all nonzero absolute square
minors of the full column matrix and larger than
mT(C K^m+2C).

Write u_v for the multiplicities in the list. Among m+1 disjoint
bins (B,KB] with B=C K^i, 0<=i<=m, one contains no multiplicity.
Retain J={v:u_v>KB}. The omitted columns have multiplicities
at most B. We claim

    y-x belongs to V_J product_{v in J} [C,u_v-C].          (2)

It suffices to check the intervals seen by F. Indeed adding
a tiny axis box gives a full-dimensional zonotope. Every facet
is generated in its direction by columns orthogonal to its normal,
including possibly axes, so its normal occurs in F. Pass to the
limit to cover rank deficiency as well.

For a positive sign in (1), f(y-x) lies between L and f(z-x)-L.
The original untrimmed interval contains both 0 and f(z-x).
Deletion and trimming move either endpoint by at most
mT(B+2C)<L. Negative signs follow by reversal. For zero sign
the total along f is zero. Either f kills all retained columns
or there are retained columns of both signs: a single sign
of magnitude at least KB could not be canceled by omitted terms
of total magnitude at most mTB. In the latter case the retained
untrimmed interval reaches at least KB on both sides of zero,
and trimming costs at most mTC on either side. This proves (2).

By (2) the vector y-x lies in the real span of J. It belongs
to its integer lattice as well by coordinate divisibility by L
and Cramer's rule on a full-rank minor of independent columns.
For rank zero take the empty sublist. Round a preimage from
(2) down coordinatewise. The remaining error has infinity norm
at most mD and belongs to the lattice, so add a correcting vector
bounded by C. All multiplicities stay between zero and u_v.
This proves the lemma.

## 3. Compression without knowing the lift

Choose R=sD max_{f in F} ||f||_infinity. For every ordered
pair of entries in list order color the pair by

* the histogram difference modulo L, and
* the signs of all integer forms with coefficients in [-R,R]
  on that difference.

Use the observed magnitudes as coordinates in increasing order,
padding to s with zeros. Unseen histogram slots are zero. The
color count is bounded solely by s. By the finite Ramsey theorem
a sufficiently long list contains a monochromatic triangle.
The three modular differences agree, so by addition they are
zero. For every f the pulled-back form fP restricted to observed
coordinates lies in the sign list. Thus in the latent coordinates
the three entries satisfy (1) and the congruences of Section 2.
The zero steps can be omitted. One splice from the outer entries
recovers the middle vector, for **any** witnesses of the two
endpoint vectors.

Search all triples and delete the middle of any passing triple.
One may test congruence and equality of the two successive sign
patterns directly. Repeat after each insertion or merge. The
Ramsey bound guarantees bounded list size, though the constants
are very large. Reindexing observed magnitudes does not invalidate
old certificates, since each was valid for the fixed true lift.

## 4. Recovery without a deletion log

Keep one witness per raw histogram starting with the summary.
For each pair in the current table, compute the signed histogram
of cost increments for every possible subset of its difference
cycles by subset-sum DP in at most s coordinates. Keep one
splice per increment histogram. Recompute each resulting witness's
histogram **from A** before insertion. Raw histograms need not
add along paths. Repeat until no new table key appears.
Both tables have at most (2n+1)^s keys. Zero steps do not affect
the lifted result. All retained objects are perfect matchings.

At saturation every pair of represented latent vectors has
actual endpoint witnesses in the table. Every subset vector sum
for this pair is represented, since equal increment histograms
give equal vector sums and equal reference histograms give equal
V. Reverse the conceptual deletions. Each erased middle vector
is recovered by Section 2 applied to the currently represented
endpoints. Induction includes all earlier merges, without storing
the history. Finally evaluate actual costs, retaining one witness
per cost. Deduplicating by cost instead of histogram **during**
the algorithm is not justified.

## 5. Small checks

[stream.py](stream.py) uses [faces.py](faces.py) for enumeration
and cycle decomposition. It specializes to the known two-dimensional
steps ±(1,0), ±(0,1), ±(1,1) on products of K4 blocks, including
a case with collisions in scalar costs. Here normals x,y,x-y
suffice and L=1 works: the sign condition puts the middle point
in the untrimmed zonotope, and an integral box preimage exists
by total unimodularity (at a vertex the non-bound columns are
independent). The tests check single-splice replacement, streamed
deletion and recovery. They also test a separate six-vertex
polygon summary on these examples. They do not implement the
huge general Ramsey constants, test all graphs or formally
verify the theorem.

