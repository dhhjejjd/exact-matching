# When two prescribed edges force a residue

This note addresses a sufficient condition for the
[two-edge question of fermionoid, 搂1](https://github.com/fermionoid/deterministic-exact-matching/blob/f4415710f37af6d8bd70701f72655bafcb6008f6/research/two-pins.md).
That question asks whether a graph with only one or two perfect matching
sums modulo three always has a partial matching of size at most two
whose perfect completions all have the same sum. We give a test for a
particular pair and a necessary obstruction to its failure. The general
question remains open.

## Setup

Use a loopless undirected graph with weights in an additive abelian group.
Let H be an induced subgraph with a perfect matching, and P a matching
covering precisely the vertices outside H. Suppose vertex potentials
can make all edges of H and P zero. Adding the two endpoint potentials
to each edge translates all perfect matching sums by the same constant.
In particular the reference sum is now zero. In the modular application
these potentials are obtained by linear equations over the field of
three elements. We assume this normalization explicitly.

Choose uv in P and edges ua, vb into H, where A={a,b} has two elements
and H-A has a perfect matching. Let g be the sum on ua, vb after
normalization. Assume g has order l at least three, possibly infinite.
Both 0 and g are attainable.

Call a pair X of vertices of H removable if H-X has a perfect matching.
Let T be the vertices of H outside A with a neighbor outside H other
than u,v. Assume each two-element subset of T is removable.
Form a graph on A and those pairs of T, treating each pair as one node.
Two nodes X,Y are adjacent if disjoint and H-(X union Y) has no
perfect matching. Call these conflicts.

## Claim

Suppose only two perfect matching sums occur. If forcing ua and vb
does not fix the sum, then l is finite and the conflict graph contains
a clique of size at least l through A. Moreover the other nodes can be
realized by vertex-disjoint alternating paths through P, all of gain g.

In particular, modulo three, if A lies in no triangle then these two
edges force one residue or the original graph realizes all three.
It suffices that H remain matchable after arbitrary deletions of two
and four vertices. The triangle test can still work when some of the
four-vertex deletions fail. For integer weights with just two attainable
values the selected pair always forces a value under the setup.

## Proof

A completion with the prescribed pair and all remaining P edges has
sum g. If another sum occurs after prescribing the pair, it must be
zero. Take such a completion M. On the outside vertices other than u,v
overlay P minus uv with the edges of M incident to those vertices.
Cancel common edges. The components are alternating cycles outside H
or alternating paths with two distinct endpoints in T and interior
outside H. Each path starts and ends with an M edge. The gain of a
component is the sum of its M edges, since the P edges have weight zero.

A cycle can be used alone in the reference matching and also together
with the replacement ua,vb. Thus its gain c and c+g both belong to
{0,g}. Since 2g is neither 0 nor g, c=0. For a path with endpoint
pair X use its M edges, retain P away from the path, and complete
inside H-X. Removability implies its gain is 0 or g.

If t paths have gain g, then (t+1)g=0 by the sum of M. This is
impossible in infinite order and otherwise t is at least l-1.
Take the t paths together with the prescribed replacement. Using
any two of these t+1 objects alone would give sum 2g if the four exposed vertices could be simultaneously removed.
The objects are vertex-disjoint. Their pairs therefore form the
claimed clique.

## How to use the test

For a supplied H,P, try all replacements. Over the field of three
elements the hypotheses and conflict test take polynomial time using
ordinary perfect matching tests on at most O(|H|^4) deletions per
replacement. If a replacement passes, we have the following decision
procedure using the cited equal-weight routines.

1. Delete u,v,a,b. The residual graph has a perfect matching. If its
   matching sums vary, the claim proves all three original residues
   occur.
2. Otherwise the residual is an equal-weight graph. Apply the
   [vertex-deletion algorithm, Theorem 1 and Corollary 2](https://github.com/fermionoid/deterministic-exact-matching/blob/f4415710f37af6d8bd70701f72655bafcb6008f6/research/holes.md)
   with four removed vertices. Explicitly enumerate the matching edges
   covering those vertices. For each choice query the residual after
   removing the at most four endpoints used there, and add the
   enumerated weight.

This algorithmic consequence uses the linked research draft for
equal-weight recognition and deletion queries. The clique proof does
not depend on that draft. In step 1 the argument gives decision, without
claiming a witness for each residue from the test alone.

There is a way to obtain candidate cores without guessing a large set.
Start with any perfect matching as P and empty H. While moving both
ends of some edge of P into the induced H preserves the existence of
zeroing potentials there, move them. If P becomes empty all sums agree.
Otherwise the following extra condition suffices for the test to apply.
Assume every two and four vertices of the final H can be deleted while
preserving a perfect matching. For an edge uv left in P, after zeroing
H and P, a nonzero parallel alternative to uv immediately gives a
one-edge certificate under the two-value hypothesis, since a change
in the remainder would produce three values.

For a simple graph, a failed potential extension at uv need not yield
a usable replacement if one endpoint lacks external choices. A
sufficient additional condition is that both endpoints have at least
two neighbors in H and their union has size at least three.
Indeed the bipartite graph of choices at u and v, joined when the H
endpoints differ, is connected under this condition (it is a complete
bipartite graph minus a matching, excluding the two-by-two disconnected
case). If every allowed choice summed to zero, all weights at u would
be one constant and all at v its negative. Adjusting u and v would
then extend the potentials, a contradiction. It is enough for one
remaining uv to meet this neighbor condition. The greedy procedure
need not produce a core meeting these conditions.

## Why checking just pairs is insufficient

Take H to be the complete tripartite graph with parts A,X,Y of size
two, all edges zero. For each part add a private outside edge and
connect its two ends bijectively to the part. Give the two connecting
edges weights 1 and 0, the outside edge weight 0. A matching either
uses the outside edge or both connections. Every two vertices of H
are removable. For the three designated parts one can remove zero,
one or three whole parts, never exactly two. Hence the possible
integer sums are 0,1,3, giving only 0,1 modulo three.

Prescribing the two connections to A leaves both residues. The three
parts form a conflict triangle. This refutes dropping the conflict
condition for this chosen replacement. It does not refute the original
conjecture. Prescribing one connection to A and one to X already
forces all three parts to be removed.

Run `python pins.py`. It enumerates all labeled six-vertex simple cores
and nine gain assignments for two remaining private replacements with
the first gain fixed to 1. It also checks random examples with edges
between outside pairs. This is finite verification without a Lean
formalization. Residue reachability alone does not decide the exact
red count.

