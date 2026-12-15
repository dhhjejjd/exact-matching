# Undoing the half-size switches in linear time

The [bounded-pin construction](pinhalf.md) hides an arbitrary
Exact Matching instance inside a marked cubic graph. The extrema
and congruences there survive many edge decisions. How much of
this disguise survives one global congruence with a large modulus?

**Inverse theorem.** Given just a marked graph in the image of
pinhalf, in arbitrary vertex order, recover the original simple
red-blue graph up to color-preserving isomorphism and its target k
in O(N) word operations and space. No parameters, splice list,
original labels or witnesses are supplied. The inverse works even
when the original graph has no perfect matching. It preserves all
multiplicities in the encoded band, including holes.

The algorithm also applies after contracting the red three-vertex
paths of the corresponding Exact Matching instance as in
[short.md](short.md). The promise concerns the input to this
inverse. We do not give an image recognition algorithm.

## A general pruning rule

On a weighted multigraph with 2s vertices, choose a scale L>0,
vertex potentials a_i and nonnegative budgets c_i. Write A=sum a_i,
C=sum c_i. For each edge ij of weight w set

    q = ceil((w-a_i-a_j-1)/L),
    d = w-a_i-a_j-Lq.

Thus 1-L < d <= 1. Suppose the following tests pass for an
integer r >= 0:

    d >= -c_i-c_j on every edge,
    C+r < L,    s < L.

For all perfect matchings in the band A+LQ+[0,r], with Q a fixed
integer, the sum of q is Q. Indeed their total residual lies in
[-C,s]. A quotient above Q requires residual at most r-L,
and one below Q requires at least L. Consequently **delete every
edge with d < 1-s**. Even with s-1 other edges of residual one
such a matching cannot reach residual zero. For a single residual
target j in the band one can instead delete d < j+1-s.

Usually one must retain the quotient constraint. If on surviving
edges q is a sum of endpoint labels totaling Q over the vertices,
it drops out entirely. The residual instance is then equivalent
throughout the band, edge for edge. These tests use neither
matching optimization nor an enumeration of possible pin sets.

## Finding the data from marks

Follow marks to the mutual pairs. Separate the two roots in
each pair and keep the incoming rooted trees. Number depths
from one. As in [live.md](live.md), create one compressed vertex
per root, a weight-zero edge for inactivity of each pair, and
one edge per unmarked link with weight the sum of endpoint
depths. A packing corresponds uniquely to a perfect matching:
in an active tree the path from the root ends at exactly one
chosen link, and the mutual edge activates the two roots together.

Let W be the largest tree height. The trees of height W are
exactly the module chains. To see this, in the notation of
pinhalf the core heights sum to at most D+n, since padding
is shorter than the guard and a bottom gains at most one level.
This is below W by D+r <= 17bP and W=64bP. Count 2b tall trees
and n remaining trees. Set

    r=n/2,  s=r+b,  P=8n²,  delta=4P+1,  L=W/2.

In each core tree i take B_i to be **one plus the greatest
depth of a vertex with two children**. The full binary bottom
has at least two levels. Its last forks are one level above
its ordinary last level. The red and parity extensions are
unary, and all backbone forks are higher up the tree. Thus B_i
is exactly its baseline depth. In particular D=sum B_i and

    k = N/2 - bW - D - b delta.

Use (a_i,c_i)=(B_i,B_i) on the core and (delta/2,delta) on
each module root. Take Q=2b. Then A+LQ=N/2-k and

    C+r = D+r+2b delta <= 17bP+2b(4P+1) < L.

Also s<L. Half integers can be represented by doubling.

## What survives

Here are the quotients and residuals. In each case the stated
residual is at least minus the two budgets and at most one.
Since C+r<L this puts it strictly above 1-L when r>=2,
so the ceiling rule indeed selects the stated quotient.

* Core edges, including inactivity, have q=0. Real links have
  d equal to the original color bit. An auxiliary link has at
  least one endpoint short of baseline by at least r+40b,
  since the guard has length r+240b and padding length is at
  most 200b. The other end gains at most one. Inactivity loses
  both baselines. Thus all these unwanted choices have d<1-s.
  Nonnegative weight gives the lower budget bound.
* A module rung or hub-leaf link has q=2 and d=w-W-delta.
  The distinguished rung has d=0. All others have d<=-2P-1
  by the second-weight bound in pinhalf, and every such d
  is at least -4P-delta >= -2 delta. Terminal links have q=4
  and inactivity q=0, both with d=-delta. Only distinguished
  rungs survive.
* A hub-core link has q=1. Its residual is the core depth
  minus baseline, plus the hub depth minus W/2 minus delta/2.
  The first term lies between -B_i and -r-40b. The second
  lies between -P-delta/2 and P-delta/2, inside [-delta,0].
  These links are deleted too.

On the survivors the quotient labels are zero at core vertices
and one at module vertices. Remove the b forced distinguished
rungs with their endpoints. The remaining graph is precisely
the input graph with its color bits, even retaining original
edges that occur in no perfect matching. Each remaining perfect
matching lifts uniquely by reinstating the forced edges and
expanding paths. No enumeration of the internal grid is needed
beyond reading the graph. Root labels and depths can be assigned
by a forest traversal, and the remaining passes are linear.

## Scope and checks

The pruning rule applies beyond this family whenever its numerical
tests pass. Finding useful potentials in general and deciding the
residual instance remain open here. In particular this inverse
can leave an arbitrary Exact Matching instance. It explains how
a global statistic overcomes the specific local obstruction.

[unscale.py](unscale.py) consumes relabeled streams from
[pinhalf.py](pinhalf.py) and checks all local inequalities,
colored isomorphism, target recovery and brute-force spectra
of the small originals and recovered graphs. It includes an
empty graph, a hole at the requested count and a dense input.
It does not enumerate the large packings or formalize the proof.

