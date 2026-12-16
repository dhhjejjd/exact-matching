# Exact Matching when every local choice survives at the target

An edge decision requires or forbids an edge. Call a list consistent
if some ordinary perfect matching obeys it. For a target K consider
the promise

    either there is no solution,
    or every consistent list of at most r decisions has a solution.

Here a solution is a perfect matching of exactly K red edges.

**Theorem.** For every fixed r≥1, general Exact Matching reduces
deterministically to one instance with this promise, including
witness recovery. The output is simple, connected, matching-covered
and subcubic. Its red edges form an induced matching. Bipartiteness
is preserved. For an input with 2n vertices and e edges the size is

    O(r e + r² (3 max(n,r)+1)^(r+1)).

In particular it suffices to distinguish a zero signed coefficient
from an **irreducible** one involving every edge variable. Swapping colors also preserves the yes/no and local extension
properties when the target is complemented.
For comparison, [mask](mask.md) concerns surviving projected tests,
not the existence of target completions of arbitrary local choices.

The promise gives no way to verify a negative answer by itself.
The companion [liveorder](liveorder.md) studies what can still
cancel on yes-instances of this kind.

## 1. Independent copies with limited corrections

Assume n≥1 and 0≤k≤n. Test for an ordinary perfect matching, check
the target against weighted extrema, and remove edges in none.
Trivial negative cases can use an all-blue square of target one.
Handle the empty positive case by a square of target zero.

Put b=max(n,r), D=3b+1. Conceptually use r+1 copies indexed
0,...,r with perfect matching red counts w_i. There are r additional
independent selectors. Each chooses one index i and contributes
c D^i for any integer c in [−b,b]. Require

    ∑ (w_i−k) D^i + ∑ c D^(chosen index) = 0.                (1)

If one knows an input solution one can copy it everywhere with
zero corrections. Conversely **every** solution has w_i=k in at
least one copy, even allowing carries.

To prove this, let a_i be w_i−k plus the corrections at i and
t_i their number. By (1) there are integer carries

    a_i = D h_i − h_(i−1),     h_(−1)=h_r=0.

Obtain them by successive division from the low end. For S the
indices with h_i nonzero,

    b ∑_{i in S} t_i ≥ (D−1) ∑ |h_i| − b |S| ≥ 2b ∑ |h_i|.

This uses |w_i−k|≤b. The indices incident to a nonzero carry
number at most 2|S|. If all copies were wrong, each index outside
this incident set would need a correction of its own. That would
take at least r+1 selectors. Thus decoding needs only inspection
of the copies.

## 2. Realizing (1) and connecting the pieces

Use nonnegative integer edge costs first. To avoid stretching
every red edge of a dense graph, let C count vertices incident
only to red edges after pruning. At each vertex seeing both colors
make two ports for the colors with a center between them. Old
edges go to their own ports. The center must match the unused
port. Exactly one old edge is used at each original vertex. Give
the edge between the blue port and center cost D^i in copy i.
Other edges have cost zero. The copy contributes (2w_i−C)D^i
since each red edge has two endpoints. Both center choices occur
by pruning. The replacement preserves bipartiteness.

Each selector has two terminals joined by r+1 private branches.
Branch i is an odd path of 4b+1 edges. Its first edge costs

    2b(D^r−D^i).

At each of the remaining 2b odd positions use two parallel edges
of costs zero and 2D^i. Even positions cost zero. Exactly one
branch is selected, using odd edges, and the others use their
even edges. With j expensive positions its contribution is
2b D^r + 2(j−b)D^i. Set the target to

    K = (2k−C) ∑_{i=0}^r D^i + 2rb D^r.

Subtracting constants gives twice (1). In a selected branch any
prescription fixing at most r individual bits still permits j=b,
since there are 2b bits and b≥r.

Connect all components as in [gaprank](gaprank.md). Choose an
edge ac in each component, using an entrance in a selector.
Add vertices p,q with a zero edge pq. Add pa of the cost of ac
and qc of cost zero in each component. Parity forces either pq
or both arms into one component. Project the latter choice by
restoring ac. Cost is unchanged. We call the choice of pq or the
particular pair of arms the hub mode. Each arm is supported since
its designated edge is. The old edges remain supported using pq.
Every edge is also avoidable: a forced edge in a connected
matching-covered component would be an isolated pair. Orient
the components consistently to keep bipartiteness when applicable.

Finally expand every edge of cost j into an odd path of length
2j+3 with j odd positions red and all other edges blue. This also
removes parallel edges. Selection and nonselection have unique
completions. Then replace **every** vertex of degree h by a blue
path on 2h−1 vertices, the incident edges using distinct odd ports.
Exactly one port is used externally, with unique internal completion.
All internal edges are supported by the first and last port choices.
Red endpoints are now ports with just one external incidence, and
no two such ports are adjacent except along their own external
edge. This proves the graph promises. There are O(r e + r² b)
edges before stretching (the pruned input has e≥n), O(rn)
potentially charged center edges and O(r² b) selector edges.
Each selector has only r+1 entrance charges of size O(b D^r).
Adding the arm costs and counting the other charges gives the
stated bound.

## 3. Why local decisions survive

Suppose the input has a solution. Start with any ordinary output
matching consistent with the decisions. Each decision in the
expanded graph can be recorded by keeping just one old edge state
or the chosen incidence at one old vertex. Indeed a port path
is determined by that incidence, and a degree-two vertex of a
stretch is determined by the state of its path. A decision at p,q
or along an arm is recorded as a hub decision.

Mark the copy or selector touched by each nonhub record. Keep
the hub mode, with one adjustment. If it uses arms into an
unmarked module and there is no hub record, close the hub and
restore its designated edge. Otherwise mark any such additional
module against a hub record. Now at most r modules are marked.
Keep the projected matchings on marked copies. In a marked
selector keep the selected branch. Each record there fixes at
most one bit, since distinct doubled positions have no common
ends. A displaced entrance fixes only the branch. Tune each
marked selector to zero correction without changing any record.

For each marked copy use one distinct unmarked selector with
correction k−w_i on its index. There are enough because the
number of marked copies and selectors together is at most r.
Put the known solution on all unmarked copies and use zero for
remaining corrections. Restore the chosen hub mode. This satisfies
(1) and extends every original decision. The proof is existential
on yes-instances. The reduction itself does not ask for an input
solution.

## 4. Algebraic consequence

In the skew Tutte Pfaffian give every edge a separate variable and
mark red entries by z. A target matching has its own monomial, so
at a yes-instance the coefficient of z^K uses every variable by
the one-edge promise. It is homogeneous of degree one in the
variables at each vertex. In a factorization each factor must be
homogeneous for each such grading, by comparing lowest and highest
degrees in a domain. All variables incident to one vertex must
therefore occur in the same factor. Connectivity propagates this
to the entire graph. This proves irreducibility even over an
algebraically closed coefficient field.

After any consistent p<r decisions every remaining ordinarily
possible edge still occurs in a target completion. In particular
the same argument applies if the remaining ordinary support after
forcing and deleting is connected and nonempty.

## 5. Scale of this encoding

Here is a limitation of independent copies corrected one at a time.
Take an input with attainable deviations exactly ±1,...,±n, where
n here denotes a deviation bound. Two terminals joined by private
odd paths can realize these values relative to target n, by giving
the paths selected costs 0,...,2n except n and idle cost zero.
Use paths long enough to realize each cost by red odd positions.

Suppose the copies have integer weights α_i and each of r
independent selectors can correct any one deviation on any one
copy or do nothing. If a nonzero relation ∑ u_i α_i=0 exists
with |u_i|≤n, set the copies in its support to those nonzero
deviations and remove the support. Repeat on the remaining indices.
If at most r indices remain, correcting them individually gives a
false yes. Hence at least r+1 indices remain with all sums using
digits 0,...,n distinct. Their range gives

    n ∑ |α_i| ≥ (n+1)^(r+1)−1.

This limits the packing scheme, not other reductions.

[livefiber.py](livefiber.py) checks the carry bound and small output instances, including physical edge
patterns against independent perfect matching enumeration.
The proof has not been machine formalized.
