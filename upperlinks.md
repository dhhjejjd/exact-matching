# Crossing lists with one tight side

Let U and H be disjoint undirected graphs. For each of t slots we
are given a list of edges (u,v) from U to H. Choose one edge per
slot and complete to a perfect matching using only internal edges
of U and H. Lists may overlap. Write delta(U)=|U|-2 nu(U) for
deficiency, with nu the maximum matching size.

**Theorem.** Suppose delta(U)=t and the union graph G is
Birkhoff–von Neumann (BvN). Decision and witness recovery take
deterministic time 2^poly(t) poly(input size). The lower side H
can have deficiency strictly smaller than t, even zero. There is
no density or forbidden-pattern condition on the lists.

For example, to prescribe k red crossings among exactly t crossings,
take k copies of the red list and t-k of the blue list. Internal
edges are uncharged. Section 6 applies the result to **all** edge
weights under a restriction on the dual heights.

The motivation is the bipartite span argument in
[fermionoid, Sections 2–8](https://github.com/fermionoid/deterministic-exact-matching/blob/5eb8ff222a4c24ac3f570036ad039948b7d8f7a8/research/span.md).
Here the lower side can require a skew Pfaffian, and the upper
exposures need not come from a bipartition. Compare
[repairpairs](repairpairs.md) where both endpoints use a tight
exposure system, and [switchslot](switchslot.md) which imposes
a pattern bound. The key is that a failed Cartesian product of
samples can block lower links in **two** upper classes, but never
three. Both the product and the word "failed" matter.

## 1. Oracles

BvN means that every fractional perfect matching (nonnegative
edge weights of degree one) is a convex combination of perfect
matchings. Every integral regular spanning edge multiset thus
splits into perfect matchings. Normalize, remove a perfect
matching on the support and repeat. Copies can carry slot tags.
The promise survives edge deletions and fixing disjoint edges
then removing their endpoints, by extending a fractional solution
and restricting its decomposition.

The upper exposure matroid M has rank t. A set X is independent
iff nu(U-X)=nu(U). It is representable over a rational function
field, by Gallai–Edmonds and duality of transversal matroids
([details](repairpairs.md#1-the-exposure-matroid), valid also
for odd deficiency). Remove upper loops from every list. Fixing
s disjoint choices with independent upper endpoints leaves upper
deficiency t-s. Delete the endpoints on both sides and remove
incident choices from all remaining lists. Such calls use the
same theorem recursively. At t=0 test and recover internal
perfect matchings directly.

Set d=delta(H). Reject if d>t, t>|H| or the parity is wrong.
Pad H with d independent vertices Z adjacent to all of H, giving
a graph with a perfect matching. Let K be the inverse of its
generic skew Tutte matrix over a rational function field of
characteristic zero. On an ordered even tuple T put

    F(T) = Pf K[T,T].

This is zero on repeats. Otherwise Jacobi's identity and the
squared Pfaffian criterion say that it is nonzero exactly when
deleting T from the padded graph leaves a perfect matching.
In particular F(Z,v_1,...,v_t) tests the lower choices.

We use ranks of arbitrary rectangular restrictions of K and
row and column indices of nonsingular minors. These are exact
polynomial-time operations by pivot extension, Jacobi and
[Cunningham, Theorem 20](https://coral.ise.lehigh.edu/wp-content/uploads/coralseminar/ipsem/matroid/cunningham.pdf#page=22)
on perfect path-matchings, as in [slotpivot](slotpivot.md).
A support matching is insufficient. No numerical specialization
of the generic variables is made.

## 2. A cubic obstruction

Fix slots i,j and a context W of choices for all other slots.
Require disjoint edges, independent upper ends W_U and a perfect
matching in H'=H-W_H. The last condition concerns the **partial**
assignment. In the contraction of M by W_U, of rank two, regard
the contracted elements as loops. Two nonloops are independent
exactly when in different parallel classes.

With T=(Z,W_H), F(T) is nonzero. Put

    K' = K - K[:,T] K[T,T]^(-1) K[T,:].

The correction has rank at most d+t-2. A link K'[a,b] is nonzero
exactly when a,b are distinct surviving vertices and H'-{a,b}
has a perfect matching. This follows from the two-index Schur
complement, with repeated or already used indices giving zero.

Suppose **no pair** in A times B completes W, for two sublists
of slots i and j. For any pair with a nonzero lower link and
two upper nonloops, both upper ends must belong to the same
parallel class. Call classes arising this way bad.

**Lemma.** There are at most two bad classes.

Otherwise for s modulo three take a pair (u_s,a_s) in A,
(v_s,b_s) in B witnessing class s. Form an edge multiset from

* three upper maximum matchings, one exposing exactly W_U
  together with u_s and v_(s+1) for each s,
* three lower perfect matchings on H'-{a_s,b_s}, one per s,
* all six tagged sample copies once and each edge of W thrice.

The upper matchings exist by independence across classes.
Each missing incidence is replaced exactly once, even if names
repeat across the samples. This is a cubic spanning multiset.
Split it into three perfect matchings. Each contains W. Each
needs at least two further crossings by upper deficiency, hence
exactly two by counting. A mixed pair of tags would complete W.
So each uses an even number of A copies, contradicting three
such copies in total.

Two really occur. Take U isolated on 0,7 and H the path 1 to 6.
Use A={(0,1),(7,6),(7,2)} and B={(0,4),(7,3)}. Lower deletions
{1,4} and {6,3} work, but no mixed pair with distinct upper ends
works. Every edge is live. Disjoint odd cycles would have to use
one upper vertex each. The cycle through 0 contains 1 through 4
and meets every odd cycle through 7 avoiding 0. Thus G is BvN.
Indeed a fractional extreme point consists of isolated unit
edges and odd half-cycles. After stripping unit edges the support
has minimum degree two and independent incidence columns, hence
each component is a cycle, necessarily odd. Even total order
would require at least two odd cycles for nonintegrality.

## 3. Processing a partner

Focus on slot i=1. For each other slot j let V_i,V_j be the
sets of lower names in their current domains. Use threshold

    m = d+t-1.

If K[V_i,V_j] has rank below m, call j low and keep indices of
a column basis. Otherwise run the following local search for j,
with two initially empty upper spans per side. A candidate edge
is eligible if its upper endpoint is outside **both** spans on
its side. At a local node do the following.

1. If either eligible list is empty, end this local branch.
2. If the block on eligible lower names has rank below m, stop
   the local search for a global split, described below.
3. Otherwise take a nonsingular minor of size m. For each row
   and column name select one eligible edge realizing it. Pool
   these samples separately by side over the entire local search.
   Try fixing every as yet untried pair in the Cartesian product
   of the two pools, solving the remaining t-2 slots recursively.
   Return on success.
4. Recurse locally for each sampled edge and each of the two
   spans on its side, adding its upper endpoint to that span.

The local branching is at most 4m and depth at most 4t. In
step 2 branch **globally** into at most five children. For each
span restrict its slot to the edges whose upper ends lie inside
that span, skipping empty children. One more child restricts
both slots to their eligible lists. Restart processing at i in
each child. This covers all assignments. Each span restriction
lowers the upper rank of that slot since there is an eligible
edge and the span is generated from that domain. The last child
changes a high block to low. At fixed t all domains only shrink
and K and M stay fixed. There are at most t² upper rank drops
and t-1 high to low changes along a branch.

## 4. What a finished high search proves

Suppose the entire local search finished without a split or a
successful recursive call. For **every** context W of Section 2,
there cannot even be a pair in the full domains with independent
upper ends modulo W_U, regardless of its lower link.

Indeed the final pooled product fails for W by recursion. Take
its at most two bad classes. If an upper independent pair existed,
for each such class choose a side of that pair outside the class.
Assign to that side a test to avoid the corresponding flat
(the class together with the loops, lifted to M). Fill the two
test positions on each side that remain unused, if any, with
avoidance of the loop flat cl(W_U).

Follow the local search maintaining each span inside its assigned
flat. The putative pair remains eligible. If a sample violates
a test, take its branch adding that endpoint to the corresponding
span. Rank strictly grows, so eventually an entire sampled minor
passes all tests. Its rank m exceeds the rank of the correction
in Section 2, hence some sampled link in K' is nonzero. Both ends
upstairs are nonloops. They must witness a bad class of the final
pools, yet one side was required to avoid that class. This proves
the assertion. Using only pairs from the same local node would
not justify this argument.

## 5. Eliminating the focus slot

If all partners have been processed without a split or solution,
let C contain Z and all the low column bases, so |C|=O(t²).
Fix all other choices from a hypothetical solution. For a focus
choice (u,v) compatible upstairs, expand F(Z,v_1,...,v_t) along
its focus index. Every term pairing it with a finished high j
vanishes. A nonzero cofactor would give the partial lower perfect
matching of Section 2, contradicting Section 4 since the upper
pair is independent in that context.

The remaining expansion is a **single linear functional** g of
K[v,C] on upper-compatible choices. This uses the low column
relations restricted to V_i and includes the dummy terms.
All signs are retained. In particular a repeated lower name
cannot create a false solution. Upper compatibility itself is
nonvanishing of a functional f on the upper vector, since the
other t-1 upper vectors are independent. Neither functional is
needed explicitly.

Start with empty spans upstairs and on the restricted lower rows.
Pick any focus candidate outside both respective spans. If none
exists, end this branch. Try fixing it recursively. On failure
branch by adding its upper vector to the first span or its lower
row to the second. For the hypothetical solution at least one
branch keeps both spans inside the respective kernels, since
passing both tests would have completed that solution. Its focus
candidate stays available. Depth is at most t+|C|. This also
handles t=1 with no partners.

Induction now proves completeness. All successes are actual
matchings. Local trees, pool products and fixed-t global trees
each cost at most 2^poly(t) times polynomial work, counting
smaller-slot calls as unit operations. Nesting those calls at
most t times preserves the claimed bound.

## 6. Application to integer weights

Suppose integer heights b_x and reduced costs c_xy satisfy

    0 <= c_xy <= b_x+b_y,      D = sum_x b_x.

Assume **no edge with positive height sum touches a negative
vertex**. On a BvN graph all attainable reduced totals and one
witness each can be found in deterministic 2^poly(D) poly(N)
time for D nonnegative. A negative D precludes a perfect matching.
This covers heights in {-1,0,1}, among others.

To see the span interpretation, for original integer costs w
use optimal degree duals a and a' for minimizing w and -w,
respectively, assuming a perfect matching exists. BvN gives the
correct optima. Take

    b_x = -2(a_x+a'_x),     c_xy = 2(w_xy-a_x-a_y).

Then D is twice the span (maximum minus minimum perfect matching
cost), and a reduced total is twice the excess over the minimum.
Half-integral optimal duals suffice and can be found by rational
linear programming. Pin one root potential to zero per bipartite
component by opposite shifts on the two shores. At an optimal
vertex each tight connected component determines potentials up
to alternating signs of a root plus integers. It must contain a
pin or an odd cycle, which fixes the root to a half-integer.
The no-strict-drop condition is an **additional test** on the
chosen certificate.

Take U on all nonzero heights using only zero-sum edges, and H
on the zeros. Every negative vertex must be matched in U to a
positive vertex of opposite height. Reject if U cannot saturate
all negatives. Each level h>0 then has surplus k_h of positive
over negative vertices of magnitude h, and

    r = delta(U) = sum_h k_h <= sum_h h k_h = D.

Every other used edge is either an internal positive pair or a
crossing. Ignore edges of height sum above D. Enumerate p pairs
and t crossings **by their cost types** in 0 through D with
2p+t=r. A type specifies the full list of that kind and cost.

For each internal slot retain at most binom(r,2) edges by the
[flat search in repairpairs, Section 3](repairpairs.md#3-computing-the-sharp-list-bound-when-t1)
on the exposure matroid of U. Here is why that search applies
even with crossings. Fix all other marks and crossings of a
solution and the lower completion. Contract their r-2 upper
endpoints. Among failing internal edges with two nonloops there
is at most one parallel class. Otherwise take xy and zw failing
in different classes. Combine upper maximum matchings exposing
the contracted ends plus x,z and plus y,w respectively. Add xy
and zw once each, all fixed edges and the lower completion twice.
The degree-two multiset splits. Each part must take exactly one
of xy,zw by deficiency, impossible. Thus the loop flat and its
extension by the one class certify retention of the first
successful edge in this context by the cited search. Replacing
one slot at a time preserves a solution.

Enumerate the retained internal edges, discarding collisions
and dependent upper endpoints. Fix them. Upper deficiency is now
t and the crossing theorem applies. This proves the weighted
claim. If at most a fixed constant l strict drops into negative
vertices are needed, one may also guess those actual edges,
delete their endpoints and forbid all other such drops, with
an extra N^O(l+1) factor. This does not remove the restriction
for unbounded l. Neither [span compression](bvnspan.md) nor
this result gives unrestricted general-graph Exact Matching.

## 7. Reproduction and limits

Run `python upperlinks.py` with NetworkX and the neighboring
[slotpivot.py](slotpivot.py) and [repairpairs.py](repairpairs.py).
`solve` uses disjoint integer vertex names and simple graphs.
`totals` takes the integer certificate as input, without solving
the dual LP. Both assume BvN. The small test checks the promise
by odd-cycle partitions or known bipartiteness. It compares
against direct vertex recursion, checks witnesses, exercises
global splits and both high-search outcomes, and includes the
sharp example. The weighted test compares the entire set of
totals with enumeration. These are finite checks of the code.
The proof above is mathematical, with no proof-assistant claim.

