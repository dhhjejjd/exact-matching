# Budgeted branching on odd components

This extends the [doubled walk algorithm](double.md) when its
degree-two update fails to split. The branching cost depends only
on certain low-cost obstructions. The algorithm does not need a
supplied deletion set or an oracle for the affine hull of cheap
matchings.

Let G be a loopless graph with integer costs c and additive abelian
group labels. Fix a budget B. Call a perfect matching affordable
when its cost is at most B. Seek a cheapest affordable perfect
matching avoiding one specified group sum. Assume polynomial bit
cost for the group operations on sums used below.

## Parameters and result

First check that an affordable matching exists. Consider all
spanning degree-two edge multisets F of cost at most 2B, allowing
doubled edges. Write O(F) for the union of the edge sets of their
odd components. Only nonempty O(F) matter.

* A hitting set X must meet each such O(F). Let r be the minimum
  affine dimension over Q of the affordable matching indicators
  restricted to X, minimized over hitting sets X. In particular
  r is at most the minimum number of hitting edges.
* On the affordable family identify two edge indicators if they
  agree everywhere or are complements everywhere. Ignore constant
  indicators. Let w be the maximum number of remaining classes in
  one O(F), taking zero for an empty family.

**Theorem.** Budgeted avoidance takes deterministic
(2w+2)^{O(r+1)} poly(input) time. Neither parameter is supplied.
For example w is at most the number of edges in the largest odd
part, but can be much smaller. Along a path of degree-two vertices
the indicators alternate between a bit and its complement.
The parameters need not be small on general graphs.

## 1. Answer or obstruction

Compute a minimum-cost perfect matching M of cost a. Reject if
absent or over budget. Return M if its label already works.
Otherwise use the mate digraph of double.md. Each transition
replaces the matching edge incident with the chosen neighbor by
a nonmatching edge. A simple directed cycle of cost d gives a
degree-two multiset F by applying those replacements to two copies
of M. Its cost is 2a+d.

If a negative directed cycle exists, use a simple negative one.
Its F cannot split into two perfect matchings by minimality of a.
It has cost below 2a. Return its odd part.

Otherwise find a least-cost directed cycle of nonzero label.
The two-label walk recurrence of double.md suffices: for each
start, endpoint and length through the vertex count, keep the
cheapest walk and the cheapest with a different sum. For any one
forbidden value at least one of two different sums avoids it.
This proves the recurrence by subtracting a fixed last-arc label.
Negative returns are detected by the cheapest entry and can be
decomposed into simple cycles. In the nonnegative-cycle case a
nonzero return has a nonzero simple component of no greater cost.

Any avoiding perfect matching differs from M by alternating
cycles whose individual excesses are nonnegative. At least one
has nonzero label change, giving a directed cycle. Hence reject
if no such directed cycle exists or if its minimum cost d exceeds
B-a. For a minimizing cycle we have

    c(F) = 2a+d <= a+B <= 2B.

If all components are even, split F by alternating edges. At least
one half avoids the forbidden sum, and neither half costs less
than a. Thus an avoiding half costs at most a+d, meeting the lower
bound. Otherwise return O(F). No unsplit update alone certifies
infeasibility.

## 2. Search with a depth allowance

When fixing an edge present, delete its endpoints, charge its cost
against the budget and subtract its label from the forbidden value.
When fixing it absent, delete just that edge. Ordinary minimum-cost
matching tests decide whether any prescribed statuses can occur
within budget. In particular they can recognize fixed bits and
equality or complementation of two bits by trying the two violating
patterns.

Run step 1 in the restricted instance. If it gives an answer, use
it. If the returned odd part contains an edge fixed across the
current affordable family, impose that status without consuming
depth and start again. These calls strictly shrink the graph.

Otherwise return UNKNOWN if depth is exhausted. With depth left,
try one representative from each current equivalence class on
the odd part. For a representative recursively solve both values
with depth decreased by one. A pair of certified answers, including
certified infeasibility, solves the parent by taking the better
feasible answer. If either answer is UNKNOWN, try the next class.
Return UNKNOWN if none worked. Start with zero depth and increase
it until certified. No branch reports a numerical optimum based on
an incomplete pair.

## 3. Why one representative works

Fix an optimal hitting set X for the original instance just for
the analysis. Add two copies of every previously forced present
edge to the residual obstruction. This restores a spanning
degree-two multiset of original cost at most 2B, even for negative
costs, and adds no odd component. Thus some edge e in the returned
odd part belongs to X. Restricting the affordable family cannot
split equivalence classes or make constant bits variable. Hence
at most w classes are tried.

After the free steps e varies. Branching on its representative
fixes e in both children. In the projection onto X each child
lies in a proper affine hyperplane section of the current hull.
Its dimension drops by at least one if nonempty. By induction
depth r suffices. At dimension zero a varying hit is impossible.
Free steps contribute only polynomial work between branching
nodes, and the depth search satisfies the claimed bound.

## 4. Consequences

For labels in Z/2 this optimizes a prescribed parity by forbidding
the other one. For the [affordable span problem](masksign.md),
start with one affordable reference and a span of known indicator
differences. For each rational basis vector of its orthogonal
complement clear denominators and use the resulting integer edge
labels, forbidding the reference sum. A witness increases dimension,
and if all queries fail the span is exact. Use the **same** costs
and budget throughout, so the parameters do not change. This takes
polynomially many calls. The integer case can also be encoded
modulo a number larger than twice the sum of absolute labels.

Combining with the affine layout method of masksign.md yields a
deterministic algorithm with running time

    (2w+2)^{O(r+1)} 2^{O(k^2)} poly(input)

for counting perfect matchings at every red count through B,
where costs are red indicators and k is the branch-width of the
true affordable difference space. Here k is measured on the full
span, without any pointwise comparison to a sampled span. The
layout search uses [Korhonen and Oum, v2](https://arxiv.org/abs/2601.04756v2).
Avoiding one label does not in general prescribe an exact count.
No unconditional polynomial bound for Exact Matching follows.

## Verification

Run `python oddhit.py` beside double.py with NetworkX 3.x. The
implementation covers simple graphs and cyclic labels. It compares
against direct enumeration on 220 seeded instances and ten prism
tests, including negative returns and disjoint copies requiring
search through depth three. Twenty further cases compare the affine
basis with enumeration using SymPy. Layout search is not implemented. These tests are
finite and there is no proof-assistant verification.
