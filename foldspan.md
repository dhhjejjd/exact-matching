# Covering gammoid independence by products, and matching by weight span

Let G be a loopless undirected multigraph with binary integer edge
weights, possibly negative. Write A for the set of perfect matching
totals, s for its size and D for its span (maximum minus minimum).
Handle nonexistence by ordinary matching. Let D_f be the span over
**fractional** perfect matchings, nonnegative edge vectors of
incident sum one at each vertex.

**Theorem.** We can deterministically list A with a witness for
each total in the following parameterized times, for input size N.

* On arbitrary graphs, f(2 D_f) poly(N).
* On graphs with solid matching covered support, f(D) poly(N).
* On the same solid supports, g(s) poly(N), without knowing s.

Here and below functions of parameters are computable and can
change between bounds. Delete edges in no perfect matching when
taking support. The first bound can also use the fractional span
*after* such deletion. The third assertion uses the compression
theorem of [bvnspan](bvnspan.md). The other two do not.

In particular we handle all Birkhoff–von Neumann (BvN) graphs,
where the fractional polytope equals the perfect matching polytope.
We remove the restriction on downward steps into negative heights
from [upperlinks, Section 6](upperlinks.md#6-application-to-integer-weights).
Section 2 also removes the BvN promise altogether from that note's
one-tight-side theorem, with a different running-time bound.

The starting points are fermionoid's research drafts at commit
78be61b, specifically the boundary growth in
[gammoid, Sections 2–3](https://github.com/fermionoid/deterministic-exact-matching/blob/78be61babe75d62fee6ea8ae64d786938ade0d3d/research/gammoid.md)
and the assignment heights in
[span, Section 2](https://github.com/fermionoid/deterministic-exact-matching/blob/78be61babe75d62fee6ea8ae64d786938ade0d3d/research/span.md).
We give the needed arguments below. The change is to keep **whole
separators for single vertices**, test unions, and color their
names. This gives Cartesian products on which every tuple works.
At a height boundary the resulting independent choices turn into
ordinary dummy vertices at lower heights. No symbolic projection
theorem, determinant expansion or assumption on cancellation is
used. No priority claim is intended.

## 1. A product cover for a strict gammoid

Let B be a digraph of order n, S a set of sources. An ordered tuple
is independent if disjoint directed paths from S reach its entries,
one per entry, with free pairing. Paths may have length zero and
include their endpoints. Repeated entries fail.

**Product lemma.** Given k domains of vertices, the independent
tuples in their product are a union of at most

    f(k) (1+log(n+1))^f(k)

Cartesian products of subdomains. This cover is constructed
deterministically in f(k) times polynomial time. It is allowed to
overlap. In particular, having more sources than k is harmless.

For a vertex set W write P(W) for the vertices in W which are
sources or have a predecessor outside W. The rank r(X), the
maximum number of disjoint paths to distinct members of X, is

    r(X) = min {|P(W)| : W contains X}.

Every path must enter W at a boundary vertex. Conversely remove
a minimum vertex separator, allowing endpoints, and take the
unreachable set including deleted vertices. Its boundary lies
in the separator. This proves the formula by Menger's theorem.

The boundary size is submodular. Subtract from |W| the sum over
nonsources of the indicators that the vertex and all its
predecessors belong to W. Each subtracted indicator is
supermodular. Thus there is a largest minimizer cl(X). It
consists of exactly the vertices whose addition to X does not
increase rank, by the minimum formula. In particular it has
rank r(X). Its boundary C is a basis, since a linkage of size
r(X) to X saturates C and the prefixes reach C disjointly.
Also cl(C)=cl(X). For example, monotonicity of closure follows
directly by uncrossing the largest minimizers for nested sets,
and adjoining a set of equal rank does not change closure.

To compute C, split vertices into input and output with capacity
one, give other arcs capacity n+1 and connect a supersource to
source inputs and target outputs to a supersink with the latter
capacity. Use the residual reachable side of a maximum flow,
the smallest source side of a minimum cut. The vertices with
unreachable outputs contain X and have boundary within the
cut split arcs. They include every minimizer W since cutting
its boundary split arcs separates all its outputs from the
supersource. Thus these vertices form cl(X), and the cut split
arcs give C.

For a single v start at Q={v}. At each node take C=P(cl(Q)).
If |C|>=k, stop. Otherwise record C, including the empty set
when applicable. For each nonsource x in C branch to

    Q' = C union predecessors(x).

Rank increases because x has a predecessor outside cl(Q).
The family L(v) of recorded sets and its total number of names
are bounded by functions of k alone. Depth is at most k and
branching at most k. Each recorded C separates S from v.

**Simultaneous criterion.** A tuple (v_1,...,v_k) fails exactly
when for some nonempty set I of positions one can choose
C_i in L(v_i) for i in I with

    |union of the C_i| < |I|.                                    (1)

Such a union blocks the claimed linkage. For the converse take
a deficient subtuple with vertex set X and put F=cl(X), so
|P(F)|=r(X)<|I|. One can simply use the full failed tuple.
For each v in X separately follow growth with cl(Q) inside F.
Unless C is already inside P(F), some x in C is internal to F.
It is a nonsource with all predecessors in F. Growing at x
maintains the invariant. Rank increases but stays below k,
so eventually a **whole** recorded C lies in P(F). Take these
sets, reusing a choice at repeated positions. This proves (1).

Now hash vertex names. The profile of v is its family L(v) with
each set replaced by its set of hash values. Group each domain
by profile. Emit a product of groups exactly when (1) has no
violation on their hashed profiles, checking all position subsets
and set choices. Hashing can only decrease each union size, so
every emitted product is sound. For a successful tuple any hash
injective on *all names in its k families together* preserves
every union and gives a covering product.

For completeness let L bound this total number of names, for
example the sum of the per-domain maximum total cut sizes.
Use binary vertex identifiers and all projections to at most
L-1 bit positions (zero when L=0). Any L distinct identifiers
can be separated by these many bits, refining a nonsingleton
class at each step. One may pad the projection to exactly
min(width,max(0,L-1)) positions. The alphabet size and number
of profiles per projection depend only on k. There are at most
(1+log_2(n+1))^O(L+1) projections, absorbed in f(k) poly(n)
since any fixed power of log n is at most a constant depending
on that power times n. Empty domains and k=0 are immediate.

## 2. What a tight side buys

In a bipartite graph with shores P and Q, fix a matching saturating
Q. On P put arcs u to mate(y) for uy an edge with y in Q.
Use the unmatched vertices of P as sources. A tuple of
|P|-|Q| vertices of P can be exposed exactly when it is independent
in this digraph. Flipping assignments along the disjoint paths
frees their ends. Conversely the symmetric difference with a new
saturating matching gives the paths, including unchanged free
vertices as length-zero paths.

For an arbitrary graph U, the possible exposed sets of maximum
matchings have the same description on its Gallai–Edmonds
components. See [repairpairs, Section 1](repairpairs.md#1-the-exposure-matroid)
and [fermionoid, Section 5](https://github.com/fermionoid/deterministic-exact-matching/blob/78be61babe75d62fee6ea8ae64d786938ade0d3d/research/gammoid.md).
Use the factor-critical components as P and their outside
neighbors as Q. The neighbors must be assigned to different
components, and each unassigned component can expose any one
of its vertices. The rest matches internally. Lift each product
coordinate back to all eligible vertices in its components.

Consequently, given t lists of crossings from U to **arbitrary**
H with |U|-2 nu(U)=t, cover exposable upper tuples by products.
For one product the allowed lower ends in each slot form a unary
list, obtained by projecting edges whose upper end is allowed.
Add a new vertex per slot to H adjacent to its list. A perfect
matching chooses distinct lower names. Lift each independently
to an allowed crossing, then match U minus the chosen upper
ends. The product guarantees these ends work together. This
gives deterministic FPT in t with no restriction on the union
graph or the crossing lists.

## 3. Signed heights

We first solve a problem with a supplied integer certificate

    0 <= c_uv <= b_u+b_v,          B = sum_v b_v.

List the perfect matching totals for c, keeping witnesses.
Negative B precludes a matching. Call an edge strict when its
height sum is positive. In every perfect matching the sums
add to B, so at most B edges are strict. All other edges have
zero reduced cost and connect opposite heights of the same
magnitude, or two zeros.

For positive integers j put

    d(j) = number of vertices with b >= j
           minus number of vertices with b <= -j.

Every negative vertex of magnitude at least j consumes one
positive of height at least j. Thus d(j) is the number of
remaining positive incidences above this threshold. Reject a
negative demand. Since their sum is B, at most B thresholds
are active (positive demand). Compute these by sorting absolute
heights and taking constant intervals, expanding only positive
intervals after checking nonnegativity.

Order the ends of a strict edge by decreasing height, say h,g.
Then h>0 and h>=|g|. A used edge requires h active. For g>0
also g is active, and for g<0 so is 1-g, since the high positive
is paired below that threshold in magnitude. Ignore edges of
sum above B. Hence only f(B) types (h,g,c) need consideration,
even with binary input. Enumerate multisets of at most B types
with sums h+g totaling B. Give each occurrence a separate slot
with its full edge list. Ties at equal heights can be ordered
by vertex name. The chosen types already determine the total.

## 4. Eliminating a magnitude

Process magnitudes in decreasing order. The invariant is that
any slot with only its lower end unprocessed has just a unary
list of allowable lower vertices, with a lift to a previously
allowed edge for each name. Choices at all such ends are free
of any further joint condition from the processed levels.

At h>0 take vertices of heights h and -h and the zero-sum edges
between them. For every unary list landing here, insert a dummy
adjacent to that list. Place it opposite the sign of its targets,
which is fixed by type. Call the two resulting shores P (positive
vertices and dummies targeting negatives) and Q (negative
vertices and dummies targeting positives).

The positions still to be taken at this level are all on real
positive vertices. They comprise one end of each new downward
slot, and **both** ends of every (h,h,c) slot. Write k for their
number. Require |P|-|Q|=k and a matching saturating Q. Indeed,
after these positions are removed, all remaining vertices,
including every dummy, must be matched. The balance check is
equivalently that the signed incidences of all slots here give
the original level imbalance.

Apply Sections 1–2 to these k positions with their current
domains. For each product restrict the corresponding ends of
the edge lists. Skip it if any edge list empties. For a same-level
slot choose any surviving edge. For a downward slot project to
the other end, retaining a lift per name. Recurse on the next
level. Every later selection lifts simultaneously since the
chosen upper positions form an exposable tuple. On return use a
matching after removing those positions to read off all incoming
dummy choices, then lift them in turn. Conversely a real solution
belongs to some product and survives that branch. This proves
the invariant in both directions, including levels with k=0.

At zero there are only incoming lists. Insert their dummies
into the arbitrary zero graph and use ordinary perfect matching.
No bipartition is needed there. Levels with no incident slots
need just an internal matching.

At most 2B positions are processed across all products on one
branch. In particular the polylogarithmic factor in Section 1,
even multiplied across levels with adaptively changing graphs,
stays at most f(B)(1+log(N+1))^f(B). It is absorbed **once**
into f(B) poly(N). All remaining work per node is polynomial
times a parameter function. This explains the importance of the
cover size bound, as opposed to an arbitrary polynomial number
of products at each level.

## 5. Obtaining the certificate

Take the bipartite double cover with one left and one right copy
of every vertex and both orientations of every edge. Assignment
cost is the original cost w in either orientation. A fractional
perfect matching lifts by using its value in each orientation.
An assignment projects by averaging opposite orientations.
By bipartite integrality the minimum assignment cost is twice
the minimum fractional perfect matching cost, and likewise for
the maximum.

For minimization let a_v be the sum of the two integral assignment
dual potentials at v. Then a_u+a_v <= 2 w_uv, and sum a is the
minimum assignment cost. Compute a' the same way for -w. Set

    b_v = -a_v-a'_v,       c_uv = 2 w_uv-a_u-a_v.

These satisfy Section 3 with B=2 D_f. A reduced total q gives
original total (q+sum a)/2. A minimum assignment also suffices
to find the potentials directly. For a column j assigned to row
p impose equality there and the difference inequalities
x_i-x_p <= w_ij-w_pj on row potentials. Optimality precludes
negative cycles, so shortest distances from a new zero source
work. Restore column potentials by equality. Parallel copies use
the minimum cost for this calculation only.

Thus the general fractional-span claim holds. On a BvN graph
D_f=D. The double cover computes bounds and duals. A cover
assignment by itself does **not** certify a matching of the
requested cost in the original graph.

## 6. Solid supports

We use the tight-cut facts summarized by
[Zhang and Li, Theorems 2.1–2.3](https://arxiv.org/html/2612.07227v1#S2.SS1).
A tight cut in a connected matching covered graph is crossed once
by every perfect matching. Contract either shore, preserving edge
identities. The two projections glue exactly when their choices
of cut edge agree. Solidity means every separating cut is tight,
where separating means both contractions are matching covered.
It passes to the tight-cut factors, and a solid brick is BvN.
Bipartite pieces are BvN as well.

For clarity, a decomposition stopping at bipartite pieces or
bricks can be found with ordinary matching. In a nonbipartite
piece try deleting each pair of vertices.

* If some deletion leaves no perfect matching, take a Tutte
  barrier in the remainder by Gallai–Edmonds and add the
  deleted pair to it. The number of odd components after
  removing this enlarged set is at least its size, hence equal
  by existence of a perfect matching. Each odd component uses
  exactly one crossing in every perfect matching. There are
  no edges within the barrier and no even components, by
  matching coveredness and connectivity. Some odd component
  has size at least three by nonbipartiteness. Its shore is
  nontrivial since the barrier has size at least two and
  there is at least one other odd component.
* Otherwise the piece is bicritical. If a pair disconnects it,
  the remaining components are even. Take one component and
  one of the deleted vertices as shore. A perfect matching
  either matches the deleted pair together or sends both into
  the same component by parity. In every case the cut is tight.
  With no such pair the graph is 3-connected and hence a brick.

Parallel edges do not affect these tests. The sum of piece
orders minus two per piece is invariant under each split, giving
linearly many pieces. Treat different connected components
separately.

Here are details of the weight bookkeeping. A split creates two
paired marker vertices representing the contracted shores.
Further splits keep each old marker in one descendant. Joining
the pieces at paired markers gives a tree, since a split replaces
one node by two adjacent nodes and distributes its old neighbors.
Every piece edge retains its original identity. A family of local
perfect matchings agreeing on every tree link glues to one global
perfect matching and conversely, by undoing the splits.

Root the tree. For each nonroot piece and each edge f at its
parent marker store all possible subtree totals conditioned on f.
Count each original edge only once in the subtree. At a piece,
an edge e starts with w_e. For every endpoint which is a child
marker, independently take a child table value at e and add
that value minus w_e. Make parallel alternatives for all these
choices, including both corrections when both ends are child
markers. This is exact since the copies of any one original
edge form a connected path of pieces, so the only common edge
with a selected child across that link is the gluing edge.

For each parent condition discard the other edges at its marker,
keeping all alternatives for f. At the root there is no parent
condition. Parallel copying and edge deletion preserve BvN
by merging copies in a fractional matching and redistributing
copies in its decomposition, and by restriction to a face.
All totals in a fixed table translate into global totals by the
**same** additive constant. Indeed f is live, so fix a compatible
outside once and for all, subtracting the duplicated cost of f.
The same applies to components by fixing all other components.

Each local call therefore has span at most D and each child
table at most D+1 values per edge. With at most two child ends
per edge and polynomially many calls, Sections 3–5 give the
second bound. Store lifts and combine components by sumsets.
Finally [bvnspan, Theorem 2](bvnspan.md) supplies an integer
reweighting of span at most (2·6^s+1)^(s-1)-1 on solid support,
with a decoder from the new total to the original one. Apply
the second bound and decode the witnesses. This gives the
third bound without prior knowledge of s.

## 7. Why the fractional parameter matters

Even a matching covered brick can have D=1 and unbounded D_f.
Take an odd wheel with m=2k+1 rim vertices, k>=1. Replace each
rim vertex by a triangle, with distinct ports for its spoke and
its two rim edges. Give the old wheel edges weight one and
triangle edges zero.

Every perfect matching uses one spoke. Every triangle uses one
external edge, except that the spoke triangle may use three.
The totals are k+1 and k+2. Both occur by tiling the remaining
even rim path after taking the spoke alone or together with its
two neighboring rim edges. Rotation and the single-spoke tilings
show that every edge is live. A fractional perfect matching of
cost one uses a spoke, the remaining edge of its triangle, and
half on every edge of all other triangles. Hence D_f>=k+1.

The graph is a brick. Replacing a degree-three vertex by a
triangle with distinct ports preserves 3-connectivity. If any
port is deleted, the exterior is connected after at most one
other deletion and a surviving port attaches to it. Otherwise
contract the intact triangle to check connectivity. For
bicriticality consider deleting two vertices. If the hub and
one port disappear, match the two survivors of that triangle
and tile the even remaining rim path. If two different triangles
are damaged, pair their survivors internally. Of the remaining
two paths one has odd order, so use a spoke at its end and
tile both remainders. If only one triangle is damaged, its
surviving port uses its external edge. For a rim port put the
hub's spoke at the opposite neighbor of that triangle. Again
the remainder is even and can be tiled. Nonbipartiteness is
immediate. This obstruction survives ordinary tight-cut splitting.

Thus replacing fractional span by integer span in the general
bound would need another argument. Even an FPT bound in integer
span would not by itself give a uniform deterministic polynomial
algorithm for unrestricted Exact Matching.

## 8. Reproduction

Run `python foldspan.py` with NetworkX, SymPy and the neighboring
[bvnspan.py](bvnspan.py). The main matching routines take indexed
edge triples (u,v,w) on vertices 0 through n-1 and return a map
from totals to tuples of edge indices. The reference code uses
`spectrum` for general graphs, `solid` under the solid promise and
`few_simple` for the compressed variant on simple solid support.
Only the last needs the older module and SymPy. The promise is
not tested. The code favors explicit products over efficiency
for large parameters.

Tests compare the entire product cover against direct disjoint
simple-path search, and totals and witnesses against vertex
recursion. Cases include a cascade through negative heights,
parallel alternatives, large binary weights, all even orders
through six in the NetworkX atlas with one weight assignment
per graph, both tight-cut routines, and the inflated wheels
for k=1 through 4. These are finite checks. The arguments here
are mathematical proofs without proof-assistant formalization.

