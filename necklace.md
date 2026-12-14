# Sixteen pins independent of the number of fixed labels

Use the symmetric assignment model of [turns.md](turns.md). For an
undirected simple graph H take red identities and blue arcs in both
directions along each edge. Weight counts identities. At a minimum A
assume every single alternating flip gains at most two. Contract its
swaps in H, retaining fixed labels as singletons, to obtain K.
Discard the swap edges and retain the ports of every remaining edge.
Use the underlying simple graph for degrees and connectivity only.

**Theorem.** If K is 6-vertex-connected and has average degree at
least 264, deleting at most eight labels makes H bipartite. If the
opposite parity to the all-red maximum occurs, at most sixteen pins
force its optimum. Neither bound depends on the number h of fixed
labels in A. In particular 264-vertex-connectivity alone suffices.
The density threshold is only sufficient.

The proof uses a balanced subgraph and the packing theorem for
nonzero paths. It does not require a spanning connectivity theorem.
The result concerns pin certificates. Finding the optimum itself
in this model already reduces to finding a shortest odd cycle.

## A signed graph and three forbidden choices

As shown in Section 1 of [turns.md](turns.md), A has only swaps
and fixed labels. At each swap give the ports opposite bits and
at each singleton give its only port bit zero. Sign each edge by
one plus its two port bits modulo two. On a simple cycle the sign
sum is the parity of the integer

    g = number of same-port turns at pairs - number of singletons.

Indeed each pair visited at opposite ports cancels one edge unit.
Following the cycle in H, using a red identity at the unused mate
of each turn and removing the singleton identities, gives one
alternating flip at A. Thus 0 <= g <= 2, also for digons.

There cannot be three disjoint odd-sign cycles, each with two
distinct terminals, joined in a ring by three disjoint links:
each link joins the second terminal of one cycle to the first of
the next and otherwise avoids all three cycles. To see this, choose
either terminal-to-terminal route on each cycle. All eight results
are simple cycles. Switching one choice changes g by an odd integer,
since the two routes differ in sign. The change is independent of
the other choices because only internal contributions and the two
terminal contributions can change, with the incident links fixed.
The range of g thus has width the sum of three absolute odd changes,
at least three. This contradicts the local bound.

## Building the core and applying the path theorem

Switch signs by adding a vertex bit at each end of every edge.
Cycle signs are unchanged. Choose one edge per adjacent pair and
take independent uniform vertex bits. In expectation half these
edges become zero, so some switching gives at least 66 |V(K)|
zero edges. By Mader's theorem (the 2kn form recalled in
[Yuster, Section 1](https://arxiv.org/pdf/2403.15599#page=1))
they contain a 66-connected simple subgraph J. Write U for its
vertices. Only the edges of J are required to have zero sign.

Suppose there were three vertex-disjoint paths with distinct ends
in U, interiors outside U, and odd switched sign. For each path,
request an alternative route in J between its ends, plus links
joining the three paths in cyclic order as above. These are six
requests, each of the six terminals used twice. Choose twelve
distinct neighbors in J outside the terminals, one for each end
of each request. This is possible greedily by minimum degree 66.
Removing the six terminals leaves a 60-connected graph. By the
[Thomas-Wollan 10k linkage bound](https://yu.math.gatech.edu/Papers/nonseparating-submit.pdf)
it is 6-linked, so the twelve neighbors can be joined in their six
prescribed pairs by vertex-disjoint paths. Extend to the terminals.
The three odd paths with their zero alternatives now form exactly
the forbidden configuration.

The [nonzero A-path theorem of Chudnovsky, Geelen, Gerards, Goddyn,
Lohman and Seymour](https://www.math.uwaterloo.ca/~jfgeelen/Publications/paths.pdf)
over the two-element group gives a set X of at most four vertices
meeting every odd U-path. If paths with internal U vertices are
allowed, split at U and take an odd piece. Parallel edges can also
be handled by subdividing each edge once, preserving its sign sum.
Disjoint paths project back, and a subdivision vertex in a hitting
set can be replaced by either endpoint.

## From paths to pins

K-X remains 2-connected. Every cycle in it has zero sign. Otherwise
take an odd cycle C. If C meets U at least twice, split at those
vertices to get an odd U-path. If it meets U just at v, connect
C-v to U outside C in the graph with v removed, truncating the
connector at its last cycle vertex and first U vertex. One of the
two routes from v around C followed by the connector is odd.
If disjoint, use Menger's theorem for two vertex-disjoint connectors
between C and the surviving U vertices. Trim their interiors off
both sets. The two ways around C again give opposite signs. All
cases contradict the hitting property.

Undo the switching. The original signs on K-X are therefore
differences of vertex potentials modulo two, obtained by summing
along paths from a root. Delete from H the at most eight labels
represented by X. Color each remaining label by its contracted
potential plus its port bit. Swap edges and all other surviving
edges join unlike colors.

For an optimal opposite-parity permutation Y, pin every arc of Y
entering or leaving a deleted label. This uses at most sixteen pins.
On all remaining arcs, the blue indicator equals row color plus
column color modulo two, also on identities. The unused rows and
columns are fixed sets, hence every completion has Y's parity.
Ordinary maximization now attains its weight. The small deletion
set can also be found by enumeration and bipartiteness tests.

## A family with both h and the parity gap unbounded

Start with 2r+1 layers of width w, numbered 0 through 2r, and
complete joins between consecutive layers. Add one edge between
chosen vertices of the first and last layers. Attach one private
leaf to each even-layer vertex to obtain H. Use A swapping each
leaf with its parent and fixing the rw odd-layer vertices.

Every permutation moves at most twice the number of even-layer
vertices, since the other labels form an independent set. Thus A
is minimum. A flip confined to a single swap gains two. In any
other single flip a leaf cannot use a different blue neighbor.
Consequently a visited pair must turn at its parent, using the
leaf identity, and cannot be revisited. The projected cycle has
gain equal to the number of special edges traversed, since each
ordinary step changes layer parity. This is at most two, including
a possible traversal in both directions on a digon.

The contracted graph has (2r+1)w vertices and 2rw^2+1 edges.
Deleting fewer than w vertices leaves every layer nonempty and
the graph connected. For r >= 3 and w >= 160 both hypotheses hold.
The shortest odd cycle uses the special edge and has length 2r+1,
which is exactly the loss from the all-red maximum to the best
opposite parity. This family illustrates applicability, not tightness.

Run [necklace.py](necklace.py) with NetworkX 3.x for finite checks
of the independent-route arithmetic, signed lifting and layer
examples. The graph theorems above are cited inputs. No Lean
formalization or priority claim is made. Sparse contracted graphs
and general Exact Matching remain outside this conclusion.
