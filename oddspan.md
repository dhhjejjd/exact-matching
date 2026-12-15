# Two blossom passes for bounded matching span

Let G be a loopless undirected multigraph with binary integer costs
w. We want every perfect matching total and one witness for each.
Write l and h for the minimum and maximum, D=h-l. Reject an empty
instance by ordinary matching if there is no perfect matching.
The fractional span uses the same objective over nonnegative edge
vectors of degree one at each vertex, ignoring the odd cuts.

**Reduction.** On general graphs, two successive decompositions
by weighted matching blossoms suffice to reduce every final
instance to fractional span at most **2D**. The lower and upper
families need never be made laminar together. The first pass
bounds only the fractional minimum. For the second, take a new
upper dual in each local instance. This preserves the first bound.

The price is enumerating connected sets in blossom trees. Each
such set has at most D internal tree edges. If P counts the
sets generated across both passes, the deterministic time is

    (1+P) f(D) poly(N)

for input length N, using [foldspan](foldspan.md) on the leaves.
This gives FPT in D when the tree degrees in both passes are
bounded by a function of D times a fixed power of log(N+2).
No solidity promise or bound on the original fractional span is
needed. The tree condition concerns the actual dual choices
including those in the subproblems.

**Limitation.** Even on bricks with 0/1 costs, every choice of
optimal odd-cut certificates can force a star with binom(m,D)
different genuinely feasible exceptional sets, for arbitrarily
large m. Section 6 proves this for either order of the passes.
Thus enumerating every such set cannot give FPT in D alone.
This is a limitation of the enumeration, not a complexity lower
bound for Exact Matching.

## 1. Odd-cut certificates

For an odd shore S and a fractional perfect matching x write

    e_S(x) = (x(delta(S))-1)/2.

On perfect matchings this is a nonnegative integer. We use one
of the following certificates at a time, valid for **every
fractional** perfect matching:

    w(x) >= l + sum_S a_S e_S(x),                          (L)
    w(x) <= h - sum_S b_S e_S(x).                          (U)

In each certificate the positive coefficients are integers and
the shores are laminar. The coefficients can be taken from
ordinary primal-dual weighted blossom matching. To see the
normalization, maximize w for (U), or -w for (L). An odd-set
dual of value z for the internal edge bound (|S|-1)/2 leaves
slack z e_S(x) since 2x(E(S))=|S|-x(delta(S)). Sum the edge
inequalities and use the degree equations. Vertex potentials
can have either sign. One may add a common bonus dominating the
absolute sum of costs to force maximum cardinality, since all
degree-one solutions have the same total edge mass. Use a bonus
greater than twice that sum.

For background see the [Cunningham–Marsh discussion, Chapter 11](https://courses.grainger.illinois.edu/CS586/sp2022/main.pdf#page=137)
and the [weighted blossom implementation](https://networkx.org/documentation/stable/_modules/networkx/algorithms/matching.html)
for the integer odd-set duals and nested blossoms. Complement
shores to exclude one fixed vertex, merge equal cuts and omit
trivial cuts. This preserves laminarity after rooting because
the unoriented cuts are noncrossing. A proposed certificate
can be checked independently by minimizing its linear slack
over fractional perfect matchings via the assignment double
cover in [foldspan, Section 5](foldspan.md#5-obtaining-the-certificate).

Call an active cut exceptional for a perfect matching M if M
crosses it more than once. It then has e_S(M)>=1. For either
certificate, the sum of coefficients of exceptional cuts is
at most D.

## 2. One tree and its subproblems

Take the positive shores of just one certificate, with the
whole vertex set as root. Parent means minimal proper superset.
A node owns the vertices of its shore outside all its children.
The edge above a nonroot node represents its cut.

For a fixed matching remove from the tree all edges whose cuts
it crosses once. Each remaining component K is connected and
its internal edges have total coefficient at most D. We
enumerate connected node sets K satisfying the latter bound.
They can include cuts crossed just once. This relaxation is safe.

For a top node X of K, the lower frontier consists of the children
of nodes in K that are outside K. Their shores are disjoint.
If X is not the root there is one upper branch, the complement
of X. Each frontier shore and the upper branch will have one
crossing. No condition is imposed on a cut internal to K.

Process tops bottom up. At X store a table for each possible
unique outgoing edge f. Its keys are attainable totals of
matchings covering X internally except for the X endpoint of f,
**including f and its cost**. Keep a witness per key. Discard a
condition unless the outside vertices other than the endpoint of
f have a perfect matching, tested directly. The root has no
outgoing edge and no outside requirement.

For each enumerated K with this top and each retained condition:

1. Contract every frontier shore to its own marker. If present,
   contract the upper branch to a marker too and keep only f
   there. Keep the vertices owned by K individually. Drop loops.
2. For each surviving original edge g, at every lower marker
   incident to g take an entry of that child's table conditioned
   on g. If there is none discard g. Create a parallel alternative
   for every combination, with weight

       w_g + sum over incident lower markers (child total - w_g).

   This includes edges between two markers. Store the chosen
   lifts. The correction avoids counting g repeatedly.
3. Solve the resulting local perfect matching instance. Insert
   all returned totals and expanded witnesses in the table at X.

Every entry is genuine by gluing along identical crossing edges.
Conversely take any full matching through f under the single-crossing
condition at X. Starting at X follow all exceptional downward
edges until reaching single crossings. The resulting K occurs
in the enumeration. Each frontier restriction is present by
induction since the rest supplies its outside completion.
The local matching is therefore represented with exactly its
total. Replacing a child witness by another of the same total
and crossing edge is harmless. This proves completeness at X
and hence at the root.

A fixed outside completion at X translates **every** local
integer total to a global total by the same offset c, the cost
of its outside internal edges. At the root c=0. In particular
every local integer span is at most D and each table per
condition has at most D+1 keys.

## 3. Fractional lifting and the two passes

Consider any fractional perfect matching y of a local graph.
Send each parallel edge mass to the original edge once. Inside
each frontier shore add the internal part of its stored lift
times that mass. At the parent marker use the fixed outside
completion. Each marker has incident mass one. Thus on each
contracted branch the incidences, including the crossing, are
a convex combination of actual branch matchings. Edges between
markers cause no problem since both lifts use that very edge.
The result x is a global fractional perfect matching with

    w(x) = w_local(y) + c.

Every tree cut outside the internal edges of K has one shore
contained in a single contracted branch, possibly the whole
branch. For that shore the lifted cut value is at least one.
Indeed each branch matching covers every vertex of the shore,
so by odd parity sends at least one edge out. This works also
for ancestors of X by taking the complementary shore. Hence
the only negative terms in the active certificate can be on
internal edges of K. Each e_S(x) is at least -1/2.

Run the tree procedure with (L) first. All local fractional
costs are at least l-c-D/2. Their integer maximum is at most
h-c. Ignore local graphs without a perfect matching.

Now optimize (U) **afresh on each such graph** and run the
tree procedure there. Its integer span D_1 is at most D.
If the second outside offset is d, the same lifting argument
bounds every final fractional cost above by h-c-d+D_1/2.
Lifting to the first graph preserves the first lower bound,
so every final fractional cost lies in

    [l-c-d-D/2, h-c-d+D_1/2].

The interval has width at most 2D. This proves the reduction.
Exchanging the order works by negating costs. Notice that an
unbounded number of cuts may have disappeared in the first
pass. We only paid for the internal edges of **one** component
in each lift.

## 4. Enumeration and running time

Enumerate a connected set from its top by visiting the frontier
in a fixed preorder, either skipping a child permanently or
including it and opening its children. Stop before exceeding
the coefficient budget. A useful optional pruning test on a
partial set with internal cuts I is

    max_M sum_{S in I} |M intersect delta(S)| < 3 |I|.

This is one ordinary maximum weight matching computation.
If the test passes, the set cannot be contained in the genuine
exceptional component of any matching. Every prefix of a real
component survives. The test need not be sufficient. Count
**generated** sets in P, including those that later give no
solutions. Failed child tests cost polynomial work per generated
set. The code traverses the same search by choosing the next
included child and skipping all earlier candidates.

For maximum tree degree t, a tree with p nodes has at most

    p (D+1) max(1,t)^(2D)

connected sets of at most D internal edges, by recording the
top and a depth-first walk. Marker alternatives increase the
edge count by at most (D+1)^2 per pass. There are polynomially
many boundary conditions per top, the depth of nested calls is
two, and witnesses have polynomial bit complexity. The final
calls use the fractional-span algorithm with parameter at most
4D in its doubled convention. These bounds give the stated
time. In particular the product of the two degree factors when
t <= g(D) log^a(N+2) is absorbed in f(D) poly(N) for fixed a.
Tree edges of zero coefficient are never needed.

## 5. A high-degree case with few surviving sets

For the inflated odd wheels in [foldspan, Section 7](foldspan.md#7-why-the-fractional-parameter-matters)
the lower certificate can use the disjoint triangles with unit
coefficients. The proof is the identity below with one hub and
only the original rim edges. D=1, so even at the star center only
one exceptional edge is affordable. The fractional span of the
input grows without bound. The next family shows why increasing
the exception budget changes the enumeration problem.

## 6. A forced star even on bricks

Fix k>=3 and m>=3k of the same parity as k. Take m disjoint
triangles T_i on vertices p_i,l_i,r_i, together with k independent
hubs. Join every hub to every p_i. Join every pair of peripheral
vertices (the l and r vertices) from different triangles. Give
these new edges cost one and the triangle edges cost zero.
This is a simple graph on 3m+k vertices.

For a fractional perfect matching x let s_i be the total spoke
mass from p_i to the hubs. Direct degree counting gives

    e_{T_i}(x) = s_i - x(l_i r_i),
    w(x) = (m+k)/2 + sum_i e_{T_i}(x),        sum_i s_i = k.     (1)

For example, the two edges from p_i to its own peripheral pair
have total mass 1-s_i. Summing the two peripheral degree equations
then gives the first identity. For the second, sum the triangle
cut values counting a spoke once and a peripheral crossing twice.

In integral matchings each triangle has one or three exits.
Take k different triangles for the spokes. In j of them expose
both peripheral vertices to other triangles, and in the other
k-j pair them internally. In each nonspoke triangle match p_i
to one of its two peripheral vertices. The remaining m-k+2j
vertices have a perfect matching across the classes of size at
most two, by the complete multipartite matching criterion
(the largest class has at most half the vertices, so pair
opposite positions in a list grouped by class). This gives

    l=(m+k)/2,     h=l+k,     D=k,

and every intermediate total. The fractional minimum is k:
use the spokes, pair the remaining two vertices in each spoke
triangle, and put halves on the other triangles. The fractional
maximum is h by (1). Thus the fractional span is (m+k)/2.

**All lower certificates are forced.** For each i take the
half triangle T_i together with a half Hamiltonian cycle of
its complement. To construct the latter, arrange the m-1
other triangles in k nonempty segments of length at least
two. Join the segments cyclically through the k hubs. Within
each segment traverse the first triangle as p,l,r, each middle
one as l,p,r and the last one as l,r,p. Edges between successive
triangles exist by construction.

The two half cycles form a fractional perfect matching.
The cut of T_i has value zero, every other triangle cut has
value one, and the cost is l-1/2 by (1). Every nonempty proper
cut other than T_i up to complementation splits at least one
of these cycles, so has value at least one. Consequently (L)
forces a_{T_i}>=1, combining complementary copies. This holds
for every i. The k-spoke construction with all k exceptions
possible on any k sites forces equality at each triangle.
Subtracting (1), every additional positive lower cut would
have to be crossed once in **all** perfect matchings.

**There are no further nontrivial cuts, even at the upper
optimum.** Remove all edges l_i r_i, obtaining G*. Its perfect
matchings are precisely the maximizers by (1). G* is a brick.
Here are the details.

* The peripheral graph remains connected after deleting any
  two vertices. Many surviving p vertices with a surviving
  peripheral neighbor join it to every surviving hub. A p
  losing both neighbors there still has a hub. Thus G* is
  3-connected and peripheral triangles give nonbipartiteness.
* Delete any two vertices, with a deleted p vertices, b deleted
  hubs and c deleted peripheral vertices. Assign the k-b hubs
  to distinct remaining p vertices, including any p that lost
  both peripheral neighbors. Assign each remaining p to one
  own surviving peripheral vertex. There remain
  m+k+2a-2 peripheral vertices in classes of size at most two,
  admitting a perfect matching as before. Thus G* is bicritical.

By the classical brick characterization
([Zhang and Li, Section 2.1](https://arxiv.org/html/2612.07227v1#S2.SS1)),
G* has only trivial tight cuts. The original graph is also
3-connected, bicritical and nonbipartite, hence a brick. All
edges are live. In particular every upper certificate (U) has
only trivial cuts, since each positive one must be tight on
every maximizer. This also rules out every extra nontrivial
lower cut above.

The forced lower tree is a star up to rooting. Every k-subset
of the m edges really occurs as the entire exceptional edge
set of a matching, and is connected through the center. Even
an exact simultaneous feasibility test would retain all
binom(m,k) possibilities. Taking the upper pass first leaves
the entire instance for the lower pass. This rules out FPT
by D for explicit enumeration of all these components, even
allowing the choice of dual and pass order. The spectra of
these examples themselves are easy. A method aggregating
choices or exploiting other structure is not excluded.

## 7. Verification and limits

Run `python oddspan.py` next to [foldspan.py](foldspan.py).
The reference implementation takes edges as indexed triples
(u,v,w) with integer vertices from 0 to n-1. It returns one
tuple of edge indices per attainable total. It uses the Python
NetworkX 3.6.1 backend. NetworkX exposes the matching but does
not return its odd-set dual in the public API. The small
version-dependent adapter uses a temporary current-thread
profile callback on return from the matching routine to read
its blossom dual, then removes the callback. It refuses an
existing profiler. A replacement provider can supply the same
odd-shore dictionary. The solver checks laminarity and the exact
fractional inequality independently. Adapter failure is an
error, never a proof of nonexistence.

For a leaf of order at most 3D the implementation uses a direct
forward subset DP instead of the more expensive general span
routine. Each state stores the sums and witnesses on a covered
vertex set, extending at the first uncovered vertex. There are
at most 2^(3D) sets. Discard sets whose complements cannot be
matched before storing the sums. A common completion then bounds
the number of stored sums per set by D+1, even for parallel edges.

The tests compare complete spectra and lifted witnesses with
direct matching recursion on small graphs including parallel
edges, signed costs, a nested four-cut certificate on K12 and
sparse inflated wheels. They compare
tree generation with connected subsets of a separate small
tree. For k=3,m=9 they check the two-cycle certificates,
bicriticality and connectivity of G*, and build witnesses for
all 84 maximum exception sets. The code also rejects a missing
lower certificate on that example. These are finite checks,
with no proof-assistant formalization. The argument concerns
actual matching support. It makes no assertion about a signed
coefficient surviving variable identification. The general
deterministic polynomial-time problem remains open here.

