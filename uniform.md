# Midpoint Exact Matching on equal alternating cycles with blue paths

The earlier [midpoint reduction](midpoint.md) leaves common edges at
the extrema, and one cycle has a different gain. Both features can
be removed. The new encoding puts weights into **positions** on
identical cycles. It also gives a limitation on reducing the gain
further by this method.

## Reduction theorem

Given a simple red-blue graph G of even order m >= 2 and a target
0 <= K <= m/2, let q = 8m. In quadratic time we construct a simple
graph F on N = 2q(2m+1) vertices with the following simultaneous
properties.

* The red edges are a perfect matching B. The blue subgraph consists
  solely of paths on two or four vertices. Its unique perfect matching
  is A. In particular the maximum degree is three or less.
* A and B are disjoint. Their union consists of 2m+1 cycles of length
  2q. Each flip has gain q. The remaining edges are blue links,
  with at most one link incident to either end of any given A edge
  in total.
* For H = N/4, the perfect matchings of F with red count H are in
  bijection with those of G with red count K. Every midpoint witness
  uses links on **every** cycle.

More precisely, writing p_X(s) for the number of perfect matchings
with s red edges (zero out of range), for every integer r we have

    p_F(H + q(r-K)) = p_G(r).

Thus one residue class encodes the entire input spectrum with
multiplicities. The construction is a reduction, not a deterministic
polynomial algorithm for deciding that spectrum.

## Cycles and ports

Number each cycle locally from 0 to 2q-1. Edges starting at an even
index and going forward one step are blue A edges. The other cycle
edges, including the wrap, are red B edges. Ports are the even
vertex 0 and a selection of odd vertices 2t+1, with 1 <= t < q.

A perfect matching uses either no links on a cycle, or a link at 0
and one at an odd port. Indeed, each remaining cycle edge uses one
vertex of each parity. An idle cycle contributes either 0 or q red
edges. An active cycle with odd port 2t+1 has a unique completion:
the path from 1 through 2t uses t red edges and the remaining path
uses only blue edges.

Make one vertex cycle for each input vertex numbered 0 through m-1.
For input edge u < v of red bit z put

    d = (u+v) mod m,       a = q/4 + 2 + z q/2.

Join the odd port with parameter a+d of u to the odd port with
parameter a-d of v by a blue link. The parameters lie in
[m+3,3m+1] for blue and [5m+3,7m+1] for red. At each vertex the
unsigned offsets are distinct as the neighbor varies. Thus the
signed offsets cannot collide within either color. The contribution
of the two active endpoint cycles together is q/2 + 4 + zq.

## Coupling the vertex cycles

Fix any pairing of the input vertices and designate K pairs for
a discount. Each pair gets two auxiliary cycles with one odd port
apiece, both of parameter

    t = q/4 + 2   for a discounted pair,
    t = 3q/4 + 2  otherwise.

In the first pair only, change the two parameters to t-1,t and
append a third auxiliary cycle with parameter 1. The sum is unchanged.
All parameters lie in [1,q-1].

For each pair connect the even port of its first vertex cycle to the
even port of its first auxiliary cycle. Connect each auxiliary odd
port to the next auxiliary even port, and the last auxiliary odd
port to the even port of the other vertex cycle. All links are blue.
Activity therefore propagates along the whole chain in both directions.
There are m vertex cycles and m+1 auxiliary cycles.

All link ends occupy distinct A edges: parameter zero was excluded
and odd ports never repeat. Consequently adding links to A creates
only disjoint four-vertex paths and untouched edges. This proves
the blue subgraph assertion, and B is the entire red subgraph.

## Counting without cancellation

Suppose j pairs are active, of which b are discounted. The 2j active
vertex cycles use exactly j input edges, a matching on those vertices.
Write r for its red count and f for the number of idle cycles using B.
Adding the vertex and auxiliary contributions gives

    w = (q/2 + 4)j + qr + (3q/2 + 4)j - qb + qf
      = q(2j + r - b + f) + 8j.

Since 0 <= 8j <= 4m = q/2 and H = mq + q/2, membership in the
midpoint residue class forces j = m/2. Thus b = K, f = 0, and
w = H + q(r-K). Conversely each input perfect matching determines
all active ports, and the completions are unique. This proves the
coefficient identity by direct counting. No signed Pfaffian
specialization is used.

The output need not be connected for arbitrary pairings. If G has a
perfect matching and each edge is in some perfect matching, the same
edge coverage holds in F by the two extrema and full completions.
In this case one can also arrange connectivity: for two or more
components, reserve two vertices per component and pair them around
a ring between components, then pair the rest internally. Each
component has positive even size. Relabel before calling the code.

## Why independent switches need growing gain

Consider more generally a union of alternating cycles of common
gain g > 0 with extra links, where the two full reference matchings
A and B are global extrema. Suppose a target matching uses links
in c disjoint groups of cycles, no used link between groups, each
group incident to at least one used link. Include every cycle
touching a used link. If c >= g, there is another matching of the
same weight with fewer used links.

Indeed, measure each group's weight from its local A side. On a
group of s cycles this lies in [0,sg], since either extreme side
can be replaced by the group's matching in the corresponding
global extremum. Among g+1 prefix sums some two agree modulo g.
Their difference gives a nonempty collection of groups of total
gain lg with l between zero and the total number of their cycles.
Reset them to A and flip any l of their cycles to B. This preserves
weight and removes links. This is the equal-gain version of the
residue pruning argument in [extrema.md](extrema.md).

In particular take a monochromatic blue complete input and K = 0.
The input matching equal to the chosen pairing yields m/2 separate
groups in the full completion. In any variant retaining this
independent pairing structure, equal gains, and the requirement that
**every** midpoint solution be fully active, one must have g > m/2.
So the linear gain here is order-optimal for that mechanism.
The argument does not rule out a different reduction with gain two.

## Checks

[uniform.py](uniform.py) includes the construction and a vertex-deletion
counting recurrence used only on small instances. It checks the entire
midpoint residue class on the actual output graphs for 208 instances,
including every coloring and target on complete graphs of orders two
and four, plus sparse and infeasible examples. It also checks the cycle
layout, link endpoints, degree and unique extrema. These are executable
checks, not a proof-assistant formalization.
