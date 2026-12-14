# Exact Matching at the midpoint with unique extrema

The [port example](ports.md) forces repeated visits to an alternating
cycle. Here we put the **entire input problem** in a single residue
class of a new graph. We then give a separate obstruction with much
smaller cycle gains. All assertions concern actual perfect matchings.

## Midpoint reduction

Given a simple red-blue graph on even m >= 2 vertices, a target
0 <= K <= m/2 and an even parameter k >= 4, one can construct a
connected simple red-blue graph of maximum degree three with:

* unique minimum and maximum red perfect matchings A and B, of counts
  0 and 2H, explicitly known,
* exactly m cycles of symmetric difference, all of gain (5k-2)q except
  one of gain (5k-1)q, where q = 2m,
* a bijection between input matchings of red count K and output
  matchings of red count H.

On **every** difference cycle every midpoint witness has at least 2k
vertices matched by edges outside the union of A and B. The size is
O(k m^2 + |E|). Thus a deterministic polynomial algorithm under these
promises alone would solve general Exact Matching. Fixing k suffices.
The reduction preserves the number of target witnesses, without any
claim about signs in a Pfaffian.

### Weighted construction

Use nonnegative integer edge weights first. Replace a weight w edge
by a private path of length 2w+1, coloring just the first w odd
positions red (positions start at one). The unique off state uses the
even positions, the unique on state the odd ones. No mixed state is
possible. This preserves counts and degrees at old vertices.

Set h = (5k-2)/2. Make one cycle 0,...,2k-1 in local numbering per
input vertex. The side A starting with 01 has weight zero. Each edge
of the opposite side B has weight q except that the wrap and the edge
between 1 and 2 each weigh 2kq. Add another q to just the first
module's wrap. Include zero-weight chords from 2i-1 to 2i+2 for
1 <= i <= k-2. Join vertex 2 of each module to 0 of the next,
cyclically. Give K of these joins weight (h-1)q and the rest hq.

The two remaining outputs of a module are x = 2k-3 and y = 2k-1.
Pair all y vertices in an arbitrary fixed matching with weight one
per edge. The x outputs carry the input graph, one edge of weight
1+q for a red input edge and one of weight 1 for a blue edge.

Here is the degree reduction used before converting to paths. At
degree d in the input, append a path x = x_0,...,x_(2d). Place one
input incidence at each positive even position. If x is matched on
the cycle then no incidence can be used. Otherwise exactly one is
used: deleting two positive even positions would leave an odd gap,
and deleting none leaves an odd path. All remaining path edges are
forced. To save size, assign each red input edge to one endpoint
and sort its charged incidences last at each vertex. Set every input
edge to weight one. If the charged suffix starts at position 2a,
give edge x_(2a-2) x_(2a-1) weight q. All other selector edges have
weight zero. This edge is used exactly when the chosen incidence
lies in that suffix. This implements the same weights with at most
one surcharge per vertex. The resulting graph has the asserted size,
is connected through the ring, and has maximum degree three.

### Proof

Let j be the number of joins selected. Locally, cycle edges and chords
use one even and one odd vertex each. Joins occupy even vertices and
outputs occupy odd ones. Thus in each module the number of used join
ends equals the number of used outputs, and globally there are exactly
j selected output edges, counting both kinds. This does **not** force
all joins or none: a module may have one join and one output.

With no joins, selecting 01 forces the A side: vertex 2 must take 3,
and inductively the possible chord into each next even vertex starts
at an already used odd vertex. Hence zero cost forces A uniquely.
With no joins the maximum uses all B edges uniquely. With j positive,
each join removes two distinct heavy B edges, and all these losses
are disjoint. The loss is at least 4kqj while the added weight is at
most (hq+q+1)j, strictly less. Thus B remains the unique maximum.
Both extrema use identical idle selectors. Their difference cycles
are the subdivided module cycles, of the stated gains. In particular

    2H = (2mh+1)q,       H = mhq + m.

The weight modulo q equals j. Since 0 <= j <= m, weight congruent
to H forces j=m. Now every output is used. In each module vertices
0 and 2 are occupied, so vertex 1 must use the first chord. This
forces each successive chord in turn. The y edges are fixed and
the x edges form an arbitrary input perfect matching. Every input
perfect matching has exactly one such completion, and for red count
r its weight is

    (mh-K)q + m + rq = H + (r-K)q.

This proves the bijection, in fact for the whole residue class.
All original cycle vertices use joins, chords or output connections
outside both extreme matchings, also after subdivision. If the input
has a perfect matching and every input edge is allowed, every output
edge is allowed too: the extrema and the full-join completions cover
the skeleton, including both selector patterns by taking the last
incidence. Subdivided edges have an off state in at least one of
these matchings as well.

## Separate obstruction with gain two

The reduction above has large gains. The following family shows why
small gains alone do not justify bounding the number of ports, even
with free choice of extrema. It does **not** encode arbitrary inputs.

Take odd m,k >= 3. Use the same module cycles, now coloring just
the wrap and the edge between 1 and 2 red. Give each join weight
k-1 using the path rule. In place of each chord and also between
2k-3 and 2k-1 use a private square abcd. Link the first endpoint
to a and b to the second. Color bc and da red. Of the external
links only the link from vertex 1 in each module is red. There are
no other outputs.

Each square uses either both links or neither. With both it takes
cd, with neither it chooses a side. Each module therefore uses zero
or two join ends, forcing all joins or none. Without joins the final
square cannot use its links by even/odd balance. The cycle either
uses the A side with no links, or takes the wrap and one more red
edge at vertex 1. Consequently the unique minimum uses A and all
blue sides, while the unique maximum uses B and all red sides.
Their mk difference cycles each have gain two. With all joins, the
same forcing from vertex 1 activates every square including the last.
This gives a unique matching of weight m(k-1)+m = mk.

Thus the spectrum consists of every even count from 0 to 2mk, by
independent flips, and just the odd midpoint mk. That witness uses
all 2k ports on every main cycle. No fixed port cap can work even
when all gains are two and the extreme pair is unique. This rules
out a representation, not a polynomial algorithm for that promise.

## Checks

[midpoint.py](midpoint.py) implements both constructions. Run beside
[ports.py](ports.py) with Python 3. It compares the target multiplicity
against input enumeration on 200 instances, checks extrema and ports,
tests the path rule separately for weights 0 through 73, and enumerates
the expanded square example at m=k=3. The large reduction tests enumerate
the weighted skeleton, not the entire expanded graph. These finite
checks are not a formalization.
