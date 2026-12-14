# Constant pinning in the symmetric model, including small separators

Let H be a finite simple undirected graph. Take a row and a column
for each label of H, red identity edges and both blue directions of
each edge of H. Weight counts identities. Let A be a minimum-weight
perfect matching. Assume flipping any single A-alternating cycle
increases weight by at most two.

**Theorem.** If a perfect matching of parity opposite to the all-red
maximum exists, its optimum can be forced by an absolute constant
number of edges. This means that a partial matching of bounded size
exists such that ordinary maximum weight among completions equals
the desired optimum. No connectivity, density or bound on the
number of fixed labels in A is required.

The certificate size is the issue. The optimum value itself is
already n-g, where n is the number of labels and g is the shortest
odd cycle length in H. An odd number of blue arcs requires an odd
nontrivial permutation cycle. Conversely, orient any shortest odd
cycle C and fix all other labels to obtain an optimum Y. The proof
works for this particular Y. One can search its subsets in increasing
size using ordinary maximum matching and stop as soon as the value
n-g is forced.

## 1. A bag meeting every improvement

Use the signed multigraph K of [minor.md](minor.md). Contract the
swaps of A, leaving its fixed labels as singletons. These are all
its cycles because replacing a longer permutation cycle by identities
would gain more than two in one flip. Give opposite port bits to
the labels of each pair and bit zero to singletons. Discard the
swap edges. Each other edge has sign one plus the two port bits,
modulo two. A closed walk in H projects to a closed walk of the
same parity in K, counting sign sum in K. Indeed a swap edge has
bit zero by the same formula, and the port bits telescope.

A flip at Y increasing its weight has odd gain by optimality in its
parity. Two such flips cannot be disjoint, since their combined gain
would be positive and even. Project the row and column labels of
each such flip to K. Each support is connected, touches the projection
of C (some blue arc must be removed), and these supports intersect
pairwise.

Take a tree decomposition of the underlying simple graph of K with
adhesions of size at most two and bags whose simple torsos are
3-connected or have at most three vertices. Here the torso on B
joins different nodes when a path between them has interior outside
B. To construct the tree, split recursively at a smallest separator
of size at most two, making the separator a clique in each child
on one component plus the separator. Include empty separators for
disconnected graphs. Join the child trees at bags containing the
separator, which exist since it is a clique. A separator of size
two in a connected graph without a cut vertex has both ends adjacent
to each component, so each fill edge is realized through another
component. More generally, paths between surviving nodes can be
compressed across discarded components or expanded back through
them. Erasing repetitions gives the same torso adjacency at a final
bag. The bag sets containing each node stay connected by construction.
Every component outside a bag has at most two neighbors in it, since
it lives on one side of an incident tree edge and contacts the bag
only in the adhesion.

Bags meeting a connected support form a subtree. Pairwise intersecting
subtrees have a common node (root the tree and take the deepest of
their top nodes). Fix such a bag B. Every improving flip meets B.
If there are no improvements no pins are needed.

## 2. Balancing the torso with all route choices

For each torso edge uv allow the signs of **all simple K paths**
from u to v with interior outside B, including individual parallel
edges. Routes chosen for different edges have disjoint interiors:
a component outside B can serve only its one possible pair of
boundary nodes.

We claim there is a set X in B of size at most f(50)+6 and bits p
on B minus X such that every allowed sign off X equals p(u)+p(v)
modulo two. Here f is from [Reed's Escher-wall theorem, as stated
in Theorem 18](https://arxiv.org/pdf/1605.07082#page=14).
For small bags simply take X=B.

First choose one route per edge of the 3-connected simple torso.
No three disjoint odd cycles exist in this signed torso. Otherwise
each pair admits three vertex-disjoint paths by Menger, since each
cycle has at least three vertices. Lifting the cycles and each
pairwise linkage through the chosen subdivision contradicts the
three-ring obstruction in [rings.md](rings.md), Sections 1-3.
Linkages for different pairs need not be simultaneous.

Expand this chosen subdivision inside the parity subdivision G of
K used in [petersen.md](petersen.md). The resulting subgraph has
no three disjoint odd cycles, since any such cycles project to the
simple torso. It has no Escher wall of height 50 since G has none.
Reed's theorem supplies at most f(50) vertex deletions making it
bipartite. Replace each deletion internal to a subdivided torso
edge by one endpoint. In the surviving torso all cycles have zero
chosen sign sum. Summing along paths from a root in each component
therefore gives potentials p for the chosen signs.

Call an edge ambiguous if both signs are available. No simple torso
cycle contains three pairwise independent ambiguous edges. Indeed
two choices per such edge give eight simple cycles in K. Their
gains in [0,2] are sums of local transition costs. Switching one
route changes the parity and affects contributions only along that
route and at its ends. The changes are independent since the ends
are distinct. The range thus has width at least three, impossible.

By [Lovasz's three-edge theorem, Lemma 2.1](https://yu.math.gatech.edu/Papers/hajos6.pdf#page=4),
three independent edges of a 3-connected simple graph lie on a
common cycle unless their deletion disconnects it. Thus any triple
of independent ambiguous edges is a three-edge cut, by 3-edge
connectivity. Four independent ambiguous edges would yield two
such cuts sharing two edges. Their symmetric difference would be
a nonempty two-edge cut, impossible. Add the endpoints of a maximal
matching of ambiguous edges to the deletion set. This costs at most
six more nodes and proves the claim.

## 3. Pins and the boundary of a piece

Pinning a contracted node means requiring all Y arcs incident at
its labels, on either side. This uses at most three pins per node.
Indeed if both labels of a pair lie on C they are consecutive since
a shortest odd cycle has no chord. One Y arc is then internal to
the pair. With just one label on C its mate is fixed.

The projection of C, after suppressing internal swap steps, is a
simple cycle, possibly a digon. If it visits at most one node of B,
the rest lies in one component outside B. Pin that component's at
most two boundary nodes, including the visited node if present.
Any improving flip avoiding the pins must still meet B and change
a lap edge. Its connected support cannot do both.

Otherwise pin X. For each component W outside B with a Y lap edge
between W and X, pin all of its boundary nodes. At most two lap
edges leave any one contracted node and each such W adds at most
one node. Thus at most 3|X| nodes are pinned. The added nodes
remain in the domain of p. There is no recursive propagation.

Suppose a heavier completion respects these pins. One positive
cycle in its difference from Y gives, on its own, a heavier
permutation M respecting them. Its change support meets B.
For each W just treated, the entire change avoids W because it
cannot meet the pinned boundary. In particular every passage of Y
through W is unchanged. All direct arcs at X are fixed, and M
cannot introduce a new edge from X into an untreated component.

## 4. Why returning to the same node causes no parity leak

M uses at most g-1 blue arcs in total. Each nontrivial permutation
cycle is even. Within such a cycle any proper contiguous segment
whose endpoints project to the same K node has sign zero after
projection. Otherwise close it by a swap edge when the endpoints
are distinct labels of a pair, or by no edge if equal. This gives
an odd closed walk in H of length at most (g-2)+1, impossible.
A full cycle already has even parity. Consequently erasing repeated
nodes on a projected segment does not change its sign. Later erased
segments correspond to original intervals with previously erased
zero-sign intervals removed.

For Y and M separately, project permutation cycles visiting B and
split at consecutive visits to B, suppressing internal swap steps.
Cycles avoiding B have sign zero for M and there is no nontrivial
one for Y. A return to the same bag node costs zero sign by the
preceding argument for M, and Y has no such return because its
simple projected lap visits at least two bag nodes. Every passage
with distinct ends outside X has sign p(u)+p(v), by erasing repeats
and using Section 2. Every passage incident to X is identical in
both projections by Section 3.

The multiset of passage ends at each node has even cardinality
before removing the identical passages at X, since the projected
walks are closed. After removing them the two remaining endpoint
counts still agree modulo two at every node. Their potential sums
therefore agree. Restoring the identical passages gives equal total
parity for Y and M, a contradiction.

This gives at most 9(f(50)+6) pins. The bound is not intended for
practical enumeration. It relies on the cited graph theorems and
the finite rational check in [rings.py](rings.py).

## Reproduction and limits

Run [symmetric.py](symmetric.py) with [turns.py](turns.py) and
NetworkX 3.x. The audit constructs small torsos, enumerates all
simple route signs, finds a minimum balancing deletion by brute
force, locates common bags directly from single flips and checks
the pins against every heavier permutation. It includes a case
with a 3-connected torso and a parallel virtual alternative.
There is no Lean formalization or priority claim.

This settles the stated certificate question in the symmetric
red-identity model. The argument uses both blue directions and the
shortest odd lap. It does not give constant pinning for arbitrary
colors or solve unrestricted Exact Matching.
