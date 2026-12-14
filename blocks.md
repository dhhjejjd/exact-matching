# Minimum damage for a change of matching label

The [periodic interval construction](atlas.md) reserves disjoint alternating
cycles. A matching changing the residue may destroy several of them. Here
we minimize the **total penalty of the destroyed blocks**, charging each
only once regardless of how many edges leave it.

## Statement

Let A and B be perfect matchings of a simple undirected graph. Their union
partitions the vertices into blocks, each a common edge or an alternating
even cycle. Give edges additive labels in an abelian group with efficient
operations and equality, and blocks nonnegative integer penalties p_i.
A matching breaks a block if it uses neither full side there. Seek a
perfect matching of label different from A at minimum broken penalty,
or certify none exists. If a single block changes label under a flip, the
answer is immediate at cost zero. Assume henceforth all flips preserve label.

Select t exceptional blocks to leave expanded. In every other block
collapse the two alternating color classes to two terminals joined by
a default edge. Keep every edge outside the union as a distinct link,
with endpoints mapped to their terminals or original expanded vertices.
Keep all union edges inside expanded blocks. Require no loops (expand
a block containing a same-side chord). Parallel edges are allowed.

**Theorem.** If this quotient is Birkhoff-von Neumann (BvN), the problem
takes 2^t times polynomial work. Here the property used is that every
spanning degree-two multiset of edges splits into two perfect matchings.
This follows from integrality of the fractional perfect matching polytope
as explained in [the doubled matching argument](double.md). In particular
t = 0 works on bipartite graphs. The promise concerns the quotient.

## Proof

Subtract vertex potentials from edge labels, one at each endpoint, making
all union edges zero. Pick the first potential in each block arbitrarily
and propagate by subtraction. Equality of the two side sums closes each
cycle consistently. Every perfect matching loses the same sum of potentials.
Label the links by these reduced labels and the defaults by zero.

Enumerate the set S of exceptional blocks allowed to break. Remove links
touching exceptional blocks outside S. The splitting property survives
edge deletion. Budget the full penalty of S. On a link charge p_i per
endpoint in a collapsed block i and zero per expanded endpoint. All other
edges cost zero. Use [double.py](double.py) to find a cheapest nonzero
quotient matching, if one exists. A zero-cost reference M consists of
defaults and expanded A edges. Thus among the cheapest representatives
of two distinct labels returned by that algorithm a cheapest nonzero one
is available whenever possible.

Every quotient matching lifts. At a collapsed block using links, precisely
two original vertices on opposite sides are occupied. Removing them leaves
even paths, possibly empty, which can be matched internally. An unused
block takes A. An internal opposite-side chord parallel to a default acts
as a link and occupies both ports. The lift preserves reduced label and
breaks exactly the collapsed blocks using links among collapsed blocks.
Its penalty is at most the budget plus half the quotient cost.

For the converse, let Y be an original nonzero matching and let S be
exactly its broken exceptional blocks. Remove the edges of Y inside
collapsed blocks that belong to the union, mapping everything else to
the quotient. At each collapsed pair the two remaining incidence counts
are equal, since every removed edge used one of each side. At expanded
vertices the counts are one. Discard copies of M edges, preserving
equality at mates. Pair incidences across each mate pair arbitrarily.
Following edges and then such pairings partitions the multiset into
closed walks of arcs x -> mate(y) for retained edges xy. Their label sum
is nonzero. Cutting at repeated vertices produces a simple directed cycle
of nonzero label among the pieces.

For this cycle start at 2M, adding xy and subtracting the M edge at y
for each arc. Degrees remain two by flow balance. No mate edge loses
more than two copies by simplicity. Split the result using the promise.
At least one half has nonzero label, and its links are a subset of those
projected from Y. Thus it activates only collapsed blocks broken by Y.
This **subset** argument matters because the directed cycle itself can
visit both terminals and pay twice. The budget plus half the optimum
quotient cost in this branch is at most the penalty of Y. Taking the
best lift over all branches proves the claim, including infeasibility.

## Consequence for red counts

Take minimum and maximum red matchings A and B. Measure gains from A,
write W for total gain and suppose each block gain is 0 or 2. Use red
parity as label and block gains as penalties. All even gains from 0 to W
are attained. If no odd witness exists, this is the full spectrum.
Otherwise let D be the minimum penalty above. Reset intact blocks of the
witness to A, obtaining gain h. Optimality of A and B gives
1 <= h <= D-1 since h is odd and the broken region admits both original
sides. Flipping intact blocks gives **every odd gain from h to h+W-D**.
In particular all integer gains in [D-1,W-D+1] are attained when this
interval is nonempty. D = 2 gives the whole spectrum. This optimizes
the length of the progression from one odd witness and intact flips,
without claiming that its endpoints are globally extreme odd gains.

## Two checks on the hypothesis

* Take cycles 0123 and 4567 (closed cyclically), adding 04,14,25,35.
  The triangles 014 and 235 with doubled 67 violate splitting in the
  original graph. The four-terminal quotient is loopless and splits
  because two disjoint odd cycles need at least six vertices. With
  red edges 12,30,56,74 only, the matching 04,35,12,67 has odd count.
* Take cycle 0123 with paths 0-4-5-2 and 1-6-7-3. Use common edges
  45,67 and both sides of the square as the reference pair. Color
  12,30,04 red. The matching 04,52,16,73 has odd count. Collapsing
  the square produces two triangles joined by the default bridge.
  The only quotient matching uses that bridge and misses the odd
  witness. Expanding just the square works. Every odd cycle uses
  exactly one of the added paths and at least three square vertices,
  ruling out disjoint odd cycles.

[blocks.py](blocks.py) implements cyclic labels and compares with direct
enumeration. Run with Python and NetworkX 3.x alongside double.py.
It assumes the splitting promise and does not recognize it. These checks
are finite, with no proof assistant formalization. There is no bound here
on the number of required expansions, nor a general reduction from a
prescribed exact count to avoiding one label.
