# Forcing a modular optimum at a few tree nodes

Let G be an undirected graph with integer weights. Fix q >= 2.
Among perfect matchings of a specified attainable weight residue
modulo q, let Y have maximum weight. A set of pins is a subset
of Y required in all completions. We want the ordinary maximum
weight with these pins to equal w(Y), without a modular constraint.
Uniqueness of the completion is immaterial.

**Tree theorem.** Partition the vertices into bags at the nodes of
a tree T, allowing empty bags. Within each bag assume that every
even cycle has alternating weight sum zero modulo q. For a tree
edge e, cutting T there partitions the graph vertices. Suppose one
can fix exactly the crossing edges of Y on this cut by at most c(e)
pins. Put

    K = max over nodes v of the sum of c(e) over edges incident to v.

Then at most (q-1)K pins suffice. For parity, just the cuts incident
to one node suffice. In a general graph c(e) may be taken to be the
maximum matching size in the bipartite graph of edges across the cut.
Indeed, take a minimum vertex cover of that cut graph and pin the Y
edge at every cover vertex, even if that edge does not cross.
This fixes all crossing decisions by Konig's theorem.

The cut assumption is about *all* perfect matchings extending the
pins. The bag condition holds, for example, if the weight of each
internal edge is the sum of vertex labels modulo q. Bags may then
have arbitrarily many vertices. No restrictions are placed on the
weights of edges joining different bags.

## Proof by disjoint improvements

Call a connected node set improving if there is a strictly heavier
perfect matching differing from Y only on edges with both endpoints
in the union of its bags. This definition keeps every edge to the
exterior fixed, including edges that skip intervening bags.

There cannot be q disjoint improving sets. Pick one improvement for
each. They use disjoint vertex sets, so any subcollection can be
made simultaneously. Among q+1 prefix sums of the weight increases
two agree modulo q. The intervening improvements would preserve the
residue and strictly increase the weight.

Thus at most q-1 nodes meet every improving set. To see this directly,
root the tree. Among still unhit sets pick one whose shallowest node
v is deepest, mark v, and discard all sets containing v. Any remaining
set intersecting the chosen set would have its shallowest node on
the root path to an intersection point at depth at most that of v.
It would contain v. Consequently the chosen sets are disjoint.

The marks can also be found given Y without listing connected sets.
Process nodes from deepest to shallowest. At each node test the
remaining connected part of its descendant subtree containing the
node, excluding already marked nodes. Mark the node if this part is
improving. This tests the largest remaining candidate with that top
node. The test just fixes all edges of Y incident to the exterior
and maximizes on the remaining vertices.

Pin the cuts incident to all marked nodes. On deleting these tree
edges, each resulting piece is a single marked bag or contains no
mark. All graph edges between distinct pieces have fixed membership
because at least one pinned cut separates their ends. An unmarked
piece admits no improvement. A single marked bag also admits none because
a change inside it is a disjoint union of alternating cycles, hence
preserves the residue, so a strict improvement contradicts optimality.
Any heavier completion would improve at least one piece. This proves
the theorem, including the case with no marks.

The q-1 count of marks can be necessary. Take q-1 disjoint four-cycles
each with choices 0 and 1, with every vertex in a separate bag and
each four-cycle on its own consecutive segment of a path. At residue
zero the optimum is zero, and each segment improves independently.
At least one pin per cycle is necessary.

## A bipartite consequence with no degree bound

Index the two sides by the same labels using any reference perfect
matching. An edge from row i to column j gives an arc i to j of
cost w(i,j)-w(i,i). Every perfect matching is a permutation.
Suppose deleting k labels leaves a digraph in which every directed
cycle has total cost zero modulo q. Then

    at most 2k(q-1) pins suffice.

Split off the k deleted rows into a first bag and their k columns
into a last bag. In between use the strongly connected components
of the remaining digraph in topological order, putting both copies
of each remaining label together. This gives a path of bags. Within
each component the arc costs are potential differences modulo q because
two walks from a fixed root to the same vertex have equal cost
modulo q by appending a common return walk and decomposing closed
walks into cycles. Restoring the row offsets makes internal edge
weights sums of row and column labels. The end bags have no internal
edges.

At every path cut all edges crossing it run from a row on the left
to a column on the right. The left has exactly k more rows than
columns. Every perfect matching therefore crosses exactly k times.
Pinning the k edges of Y there fixes the entire cut. The tree theorem
applies with K <= 2k. This argument allows a completion to reorder
paths within a component.

For k=1 and q=2 the factor two is necessary. In the complete 3 by 3
bipartite graph give the diagonal weight one and other edges weight
zero. Relative to the diagonal, deleting one label leaves only
even-cost directed cycles. The best even weight is zero. Each edge
of a derangement belongs to a transposition with one fixed point,
so one pin fails. Two edges determine the derangement. At larger k,
the [cylinder family](cylinder.md) needs k pins at width k, and
deleting one entire column of labels leaves only even-cost cycles.

## Scope and algorithmic consequences

With a supplied pin bound s one may enumerate all partial matchings
of size at most s and maximize ordinary completions. Among returned
weights of the requested residue take the largest. The theorem gives
a deterministic N^O(1+s) algorithm for input size N, without needing
Y or a decomposition to run the search. Absence is conclusive only
under a valid bound. Negation gives minimization.

For context, [El Maalouly, Steiner and Wulf](https://arxiv.org/abs/2207.09797)
already give polynomial-time bounded correct parity matching on
bipartite graphs. Our question concerns the size of certificates
using only pins and unconstrained optimization. The tree statement
also applies to nonbipartite graphs.

For Exact Matching suppose a minimum matching A has single-cycle
gains at most two. If some matching of the target parity has weight
at least the target k >= w(A), so does the parity maximum. Relative
to A its positive cycle gains are ones and twos. Pair the ones,
leaving at most one singleton. Removing pairs or twos realizes
every lower weight of that parity down to the first such weight
at or above w(A). Thus q=2 gives exact recovery under the tree
bound. For larger local gains the [LCM descent](bypass.md) can use
the modular theorem with a larger q.

A local gain bound of two does not imply bounded deletion size in
the displayed bipartite construction. Consider arbitrarily many disjoint
two-label blocks with blue identities and transpositions having
one red edge. Relative to the identities one label per block must
be deleted to kill odd cycles. The tree theorem still handles this
example using small cuts. We do not know if the local gain bound
alone implies a constant number of pins. The unrestricted problem
is not settled here.

Run [pivots.py](pivots.py) with Python 3 and NetworkX 3.x. It checks
the constructed pins against all completions for small seeded tree
and split-path instances, including signed weights and moduli 2,3,4.
The arguments are human proofs with finite checks. No Lean
formalization or priority claim is made.

