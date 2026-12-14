# Long consecutive tests and small odd cuts can fail together

For an all-blue perfect matching M use the [transition graph](rigid.md).
A transition from u to v adds the nonmatching edge from u to the
mate of v and removes the matching edge at v. Cost counts red edges.
A window is a consecutive cyclic interval of transitions. A completion
is a perfect matching containing every added edge in that interval
and avoiding every removed edge there. Different intervals may have
different witnesses. No parity constraint is imposed on completions.

**Theorem.** For s >= 3 and even d >= 2 there is a simple brick
on n = 10s + 16d - 12 vertices with minimum odd cost 2d+1.
For every minimum M there is a simple directed cycle of cost one
with all of the following properties.

* Every window of at most s transitions has a completion costing
  at most d. One window of length s+1 has minimum completion cost
  exactly 2d+1.
* For D the total signed update, the degree-one vector x = M + D/2
  satisfies every odd-cut inequality with smaller side at most 2s.
  The smallest violating side has size 2s+1.
* All edges of the graph have completions of cost at most d.
  Additive changes preserving all perfect matching differences
  cannot change the cost or parity of the cycle.

Thus at the odd target d+1 the tests all pass at the stated radii
although the target is impossible. Taking s = d gives linear
window size, linear odd-set size and a linear cost gap simultaneously.

## Graph and optimum

Use five blue cliques numbered 0 through 4. The even indices have
size 2s, the odd indices 2s+2. Between each consecutive pair insert
a chain of d-1 private blue K4 blocks with d complete red joins
from one main clique to the next. Add a complete red seam from 4
back to 0. Also give each of the four chains one direct blue edge
between its main endpoints, called a shortcut. At 1 and 3 the two
shortcuts use the same vertex A of that clique. At 2 use three distinct vertices, two choices for the left
shortcut and one for the right. These two left alternatives still
share A at 1, so at most one is used. There are no further edges.

The complete joins form a cycle of even cliques. After deleting two
vertices connectivity persists. If they are in different blocks,
take one edge per join along a path between those blocks, using
distinct ends, then match internally. Deletions in the same block
need only internal pairs. This proves 3-connectivity and bicriticality.
Internal edges extend at zero cost. Any red edge extends with a
disjoint edge of the same join at cost two. Either choice is allowed. Any shortcut extends
with one edge per join of its chain at cost d, using distinct ends.

Within a chain all join multiplicities have the same parity by
even degree sum at intermediate blocks in a perfect matching.
Since d is even, odd cost means odd seam multiplicity. At each
main block an even number of vertices are matched externally.
Thus on every chain the join parity plus the shortcut indicator
is odd modulo two for an odd matching. At most two shortcuts can
be used because of 1 and 3. At least two chains therefore cost d
each or more. Equality with total cost 2d+1 is attained using the
two shortcuts incident to 2, one edge per join on both outer chains,
one seam edge and internal pairs. At zero cost no shortcuts can
occur since a nonempty subset of path edges has an odd degree.

## A cycle for any internal reference

Within each main clique choose an ordered list of states. Enter
at the mate of the incoming port and leave from the outgoing port,
in cyclic order 0,1,2,3,4,0. The four forward links use shortcuts.
For the seam choose endpoints in matched pairs different from the
shortcut pairs at 4 and 0.

At 2 choose a left port outside the matched pair of the right
port, possible by the two choices. In 0, 2 and 4 list one state
per matched pair with prescribed first and last states.

In 1 and 3 start at the mate of A, list one state from every
other pair, then end at A. Successive states from distinct pairs
give valid internal transitions. Concatenating via the four shortcuts
and the seam gives a simple directed cycle with just one red addition.

## Window completions

An interval of s transitions contains at most one interblock step
since each list has at least s states. Its additions are disjoint.
Indeed the only repeated matched pair within a list occurs at
the two ends in 1 or 3. Those states are s+1 positions apart,
while the interval visits at most s+1 consecutive states. At a
shared intermediate state the adjacent additions use opposite
vertices of its pair. Each removal is automatically avoided since
one endpoint is used by the corresponding addition.

Without an interblock step just pair remaining vertices internally.
With one such step, each touched block has used at most 2s-1
vertices, an odd number. For a seam step add a second seam edge
on free vertices. For a shortcut use the whole corresponding red
chain, taking one free end in each main block and two distinct ends
at each intermediate block. Internal completion now works. Shorter
intervals inherit these witnesses.

The s+1 transitions from the shortcut entering 2 through the one
leaving it use all vertices of 2, with exactly one external edge
on either side. No incident red join can be used. This forces
odd seam parity by the propagation rule, so every completion
costs at least 2d+1. The optimum construction above respects all
these prescribed pairs by using the specified internal edges at 2.

## Odd cuts and additive weights

In F = 2M + D every vertex has degree two. Within 1 and 3 the
pair containing A is removed twice. The two shortcut edges meet
at A, while the internal additions form, with one retained copy
of every other pair, a cycle from the mate of A through all other
pairs back to that mate. Its length is 2s+1. In 0, 2 and 4 one
copy of each pair and the internal additions give a spanning path
between the two ports. These paths, the two A vertices and the
five external edges give one even cycle on 6s+2 vertices. All
private blocks have doubled pairs.

Every cut of F has even size. Thus x violates x(delta(S)) >= 1
for odd S exactly when S is a union of components of odd total
order. Each side then contains at least one odd component, proving
both cut claims.

For additive rigidity use the [abelian-group argument](rigid.md).
For clarity, inside any larger clique subtract vertex weights
making all edges at a fixed vertex zero. Comparing the three
pairings on any four vertices containing that vertex makes the
remaining triangle constant, since all other vertices can pair
internally. Overlapping triangles give a common constant, which
can be extended to the whole clique by adjusting the fixed vertex.
The disjoint-edge comparison on complete joins and normalization
along the chain now apply unchanged. Once internal and nonseam
join values vanish, completing each shortcut along its own chain
forces its residual value to vanish. A matching using the seam
once fixes the last join. Thus all changes telescope on returns.

These are local tests. Two nonconsecutive shortcuts at 1 already
conflict. Testing arbitrary pairs, separating unrestricted odd cuts,
or requiring a shared completion goes beyond the claim. In particular
a full odd-cut test rejects this vector. This does not settle general
Exact Matching.

[windows.py](windows.py) uses NetworkX 3.x to minimize residual
completion costs for every length-s window and the designated longer
window on three instances with one reference each. It independently
forms F and checks the odd components. The optimum check enumerates
shortcut choices and join parities. A join used twice or more can
lose two edges by pairing their freed ends internally. The general
argument is by hand, without proof-assistant verification.

