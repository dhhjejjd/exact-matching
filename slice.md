# Projecting a matching face at a target weight

Let w count red edges of an undirected graph, k the target and
P the perfect matching polytope. Choose a polynomial-size list of
integer edge statistics f, of polynomial absolute magnitude. One
automatic list uses a cheapest completion for each edge. Group
supported edges by the excess of their cheapest completion over
the global minimum, and take one indicator per group. Keep this
list fixed throughout the algorithm.

**Theorem.** The following deterministic polynomial-time filter
either certifies impossibility or returns a face containing every
target matching. Exhaustive filtering gives the same face in
any order. For every constant h there are connected matching
covered bipartite instances where the automatic filter rejects,
although after every consistent prescription of at most h edge
bits the ordinary weight interval still contains k and the gcd
of weight differences is one. The filter is incomplete.

## One step

Start at P, rejecting if empty. On the current nonempty face F
project each matching to (w,f). Let C be the convex hull of
these pairs and L their **affine integer lattice**, consisting of
integer combinations whose coefficients sum to one. Compute

    U = C intersect L intersect { (k,y) : y arbitrary }.

Reject if empty. Otherwise take the smallest face of C containing
U and restrict F to its preimage within F. This includes tilted
supporting lines, not just minima or maxima of f. With a segment
or point use relative faces. Stop after a pass without changes.
If w is constant k on the surviving face, any vertex is a witness.
In other cases this test can return undecided.

All actual targets survive by definition. If G is a subface of
F, both its convex hull and lattice in projection are contained
in the respective larger ones. Intersecting the selected face
of C with the smaller polygon gives a face containing the smaller
candidate set, unless that set is empty. Thus each operation is
monotone under inclusion, with rejection treated as the empty
face. Each strict restriction drops dimension. Any common fixed
point below P stays below every iterate, so the result is the
greatest common fixed point. This proves order independence.

The polygon is available by linear optimization. Its coordinates
are polynomially bounded integers at vertices. For instance try
all integer normals in the range of rotated vertex differences
and the coordinate axes. These suffice for all edges, including
the affine line in dimension one. Intersect the tight supporting
lines common to U by adding their minimizing objectives. Earlier
face objectives have lexicographic priority, implementable with
polynomial-bit integer scaling over at most |E| strict drops.

For a base pair and projected difference generators (a_i,b_i),
let g be the gcd of the a_i. If g is positive, Bezout gives a
combination (g,b). A displacement (x,y) belongs to the difference
lattice exactly when g divides x and

    y - (x/g)b belongs to gcd_i(b_i - (a_i/g)b) times Z.

Indeed subtract the first-coordinate part from each generator.
For g zero require x zero and use the gcd of the b_i directly.
A zero step permits only zero displacement. Test all polynomially
many candidate y values at k.

## Obtaining the lattice on an arbitrary face

For a whole matching covered graph use [Silina, Theorem 1.1,
arXiv:2511.03863v1](https://arxiv.org/pdf/2511.03863v1#page=2)
to get a polynomial-time lattice basis consisting of perfect
matchings. Subtract any one base matching to generate differences:
coefficients representing a matching sum to one by the degree
at a vertex. Disconnected graphs combine by fixing other components
at a base matching. Parallel copies can be represented by one edge
and single-copy swaps using a matching through the representative.

Here is the face reduction needed before applying that result.
Expose F by minimizing c and discard unsupported edges by forcing
each in turn. If maximizing c over this support gives the same
value, the whole-graph procedure applies. Otherwise let Y be a
more expensive matching of the support.

Find an affinely spanning list of s matchings of F by starting
with one and maximizing and minimizing a basis of linear forms
constant on the current list, adding an escaping vertex whenever
possible. Let x be their average and put

    z = (1+epsilon)x - epsilon Y,   epsilon = 1/(2s|E|).

Every supported edge is positive in x by affine spanning, so z
is nonnegative. It has degree one and beats the optimum. By the
perfect matching polytope description it violates an odd cut,
found by polynomial odd-cut separation. A cut slack positive at
x is at least 1/s, while the loss is at most epsilon times |E|.
Hence the violated cut is tight at x and throughout F. It is
nontrivial since degrees remain one. These steps use the standard
matching polytope and odd-cut tools, see also [Silina, Sections
2 and 5](https://arxiv.org/pdf/2511.03863v1).

Contract either shore in turn, retaining crossing edge identities.
Each projected family of matchings is an optimum face of the
contracted graph. Charge the original costs internally and charge
a crossing edge its cost plus the optimum internal cost on the
opposite shore after removing its endpoint. This exactly prices
the best completion across that edge. Every combination of optimal
projections using the same crossing edge belongs to F.

For every crossing edge e choose compatible base projections A_e
and B_e. Lift the recursive generating matchings from either side
by the opposite base for their edge. Include the base pairs too.
These generate F affinely over the integers: completion by a fixed
opposite base per crossing is a linear lift on incidence vectors
since the crossing coordinates select the base. For any compatible
pair the identity

    (A,B) = (A,B_e) + (A_e,B) - (A_e,B_e)

then proves generation. Subtract a global base and project the
differences. The measure |V|-2 splits additively into two positive
parts at every nontrivial cut. The lists grow by addition and
polynomial overhead, and each recursive cost is a sum of at most
a polynomial number of earlier costs, with polynomial bit length.

## A rejection missed by bounded edge prescriptions

Fix h >= 0, set t=q=h+2, d=t+2 and b=2q+2. Use a bipartite
assignment graph with blue identities. Add disjoint directed
cycles in three groups:

* t cycles of length two with one red arc each,
* t all-red cycles of length d,
* b all-red cycles of length d squared.

Add a hub label with its own identity and a blue two-way connection
to one designated label per cycle. This graph is connected and
every edge occurs in a perfect matching. A permutation uses only
whole cycles, identities and possibly one hub swap. The hub cannot
enter and leave a cycle via different labels. Thus the weights are

    x + d y + d^2 z,   0 <= x,y <= t,   0 <= z <= b,

with all combinations attained. Take k = q d^2 + (t+1)d.

For any consistent prescription of at most h required or forbidden
edges, start with a completion. Keep its choices on all cycles
touched by a prescribed edge and on the cycle used by its hub
swap, if any. At most h+1 cycles are frozen. The free choices
include a unit cycle, giving gcd one. Turning all free cycles off
costs at most (h+1)d^2. Turning them on costs at least
(b-h-1)d^2. These bounds straddle k. In particular branching on
a fixed number of edge bits followed just by interval and gcd
tests cannot reject.

The automatic statistic for excess one is x. At the target its
lattice forces x divisible by d, hence zero. On that face the
excess-d statistic is d y. Projected integer combinations at k
now require y congruent to t+1 modulo d, impossible in [0,t].
This argument uses two successive tests, so it also applies when
other statistics are present by monotonicity.

## A stopping example

Take three independent all-red directed cycles of lengths 5,7,8
with blue identities. Target 9 is absent. Each individual positive
layer counts the length of one cycle times its selection bit.
The other two lengths are coprime, so both bit choices pass the
lattice test. Both pass the convex test as well, since the other
two cycles can fractionally supply the remaining weight. The
segment between these points meets the polygon's relative interior.
The zero layer is the matching size minus w. Thus no automatic
layer shrinks the face. One extra statistic, counting one marked
arc per cycle, suffices: at 9 its convex range lies between 9/8
and 9/5, containing no integer. Finding sufficient statistics
in general remains open here.

## Verification

Run [slice.py](slice.py) with Python 3.10+ and NetworkX 3.x.
The bipartite implementation uses alternating fundamental cycle
vectors on the supported graph. They generate its difference
lattice: any integral degree-zero vector can be made nonnegative
by adding enough copies of the sum of all matchings, then split
the regular bipartite multigraph into perfect matchings. Subtract
the added matchings. Fundamental cycles generate the integer
kernel by eliminating nontree coordinates. Optimal bipartite
faces consist of all matchings of their support, since only
degree and nonnegativity constraints are needed. The code finds
this support by zero-cost alternating cycles around an optimum.

The general-graph checker uses enumeration in place of the
polynomial face-lattice construction. The tests compare both
orders of a statistic list on 600 small targets, compare the
bipartite solver to enumeration, and exercise the cascade and
stopping examples. The general algorithm is a hand proof drawing
on the cited lattice result, without proof-assistant verification.

