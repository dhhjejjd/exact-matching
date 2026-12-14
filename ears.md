# Small modular changes lift to integer edge weights in bipartite graphs

This settles the bipartite case of the coupled triple in
[hexagon.md](hexagon.md), including unbounded ratios of the gains.
We use a more general lifting statement.

## Lifting theorem

Let G be a simple bipartite graph with a perfect matching A. Give
the edges integer weights w and take integers d >= 1 and m > 6d.
Assume that on **every** single alternating cycle flip between
perfect matchings, the weight change has a representative in
[-d,d] modulo m. Write [t] for this representative when it exists.

**Claim.** There are integer edge weights z such that for every
single flip M to N,

    z(N)-z(M) = [w(N)-w(M)].

Such weights can be found in deterministic polynomial time.
In particular the small representatives can be optimized as
ordinary linear matching costs. The promise concerns all flips,
not just flips at A.

Number the two shores so A is the identity. Represent a nonmatching
edge ij by the directed arc i to j, of cost w(ij)-w(ii). Every
directed simple cycle C has a label h(C) equal to the small
representative of its arc cost, since it can be flipped at A.
A matching is a collection of disjoint directed cycles with fixed
points elsewhere. Define H on matchings by summing their labels.

For clarity, H has the correct increments even before we prove
linearity. As in [faces.md](faces.md), the two-faces of the matching
polytope are triangles or parallelograms. Small signed increments
sum to zero around triangles by congruence and 3d < m, and cancel
in opposite pairs on parallelograms. Hence their sum along a path
is independent of the path by contractibility. Starting from A and
taking the disjoint cycles gives exactly H. In particular adjacent
matchings have H values at distance at most d. Path independence
alone does not supply edge weights.

## Extend along a directed ear

Ignore arcs not in any directed cycle. Work in each strongly connected
component, starting with a single vertex and adding directed ears:
a path with old endpoints and new internal vertices, possibly closed.
While vertices are missing, take an excursion from the old set back
to it through new vertices, using strong connectivity. Then add
remaining arcs singly. Each intermediate digraph is strongly connected.

Suppose integer arc values z already sum to h on every old directed
simple cycle. A closed ear creates just its own new simple cycle, so
extend by prescribing its sum. For an open ear T from t to s we need

    z(T) = h(T + W) - z(W)

for every old simple return path W from s to t. Here + denotes
concatenation up to cyclic order. Every new simple cycle uses the
whole ear. It suffices to prove that the right side is constant.

Any two return paths are linked by changes of one detour at a time.
Follow the desired path from the first divergence until it first
rejoins the current path, then retain the old suffix. Simplicity
prevents rejoining the common prefix, and the agreed prefix grows.
Write one such pair as

    W = I + P + J,       W' = I + Q + J,

where P,Q go from u to v and have disjoint interiors. Their union
with I,J is a directed acyclic graph K. Choose a simple old return
R from v to u minimizing the number of arcs outside K.

## The chain on a return path

Consider C = T + W. We prove

    |z(P) + z(R) - h(C)| <= 3d.                         (1)

List the contacts of R with P in traversal order on R. If two
contacts occur in forward order along P, the intervening part of
R lies entirely in K: otherwise replacing it by the forward subpath
of P and erasing loops strictly saves outside arcs. In K the only
alternative to that subpath would use Q between u and v, impossible
since R starts at v and ends at u. Thus forward contacts follow P
literally. The maximal shared forward blocks, including isolated
vertices, occur in strictly reverse order along P. The first is the
singleton v and the last the singleton u. By the same shortcut
argument any contact with J beyond v lies on an initial segment of
R following J, and any contact with I before u on a final segment
following I. No interior vertex of T is old.

Between consecutive blocks let R run from the end of the earlier
block to the start of the next. Close this segment by going forward
on P back to its start. The resulting simple cycles F_1,...,F_k
have these properties:

* Their arc multisets sum to P plus R. Each shared forward block
  occurs twice, once on each neighboring cycle.
* Odd-indexed cycles are vertex-disjoint, as are even-indexed ones.
  The P intervals of non-neighbors are disjoint and the connecting
  segments of R have no internal contacts with P.
* Each F_i intersects C in one contiguous common directed path.
  This is its P interval, possibly extended along J at the first
  cycle or I at the last, or both for a single cycle.

For either parity take the matching made of those disjoint F_i.
It differs from the matching made of C by a **single** alternating
cycle. Indeed each common path is retained and the complementary
part of F_i runs from its end back to its start outside C. In the
bipartite representation, contract shared matching edges, or trace
the symmetric difference directly: the remaining arcs of C link
successive shared paths around C, and each reversed complementary
part joins the two exposed ends at its own path. Internal vertices
off the shared paths use identity edges on the opposite matching.
This gives one circuit. With an empty parity class it is just C.

Consequently each parity sum of h(F_i) differs from h(C) by at most
d. Adding and using |h(C)| <= d proves (1), since all F_i are old.
The same argument on Q uses the very same R. Both expressions

    z(P)+z(R)-h(T+W),     z(Q)+z(R)-h(T+W')

are congruent modulo m: the old cycle sums on P+R and Q+R agree
modulo m with their original arc costs, and the common pieces cancel.
Their difference is at most 6d in absolute value, hence zero.
This proves consistency of the ear extension.

Put the prescribed ear sum on one new arc and zero on the rest.
Set identity edges and unused arcs to zero. Matching sums now give H,
as required. The chain argument is only for correctness: the algorithm
needs one return path per ear. Each extension increases the largest
absolute coefficient to at most d plus the vertex count times its
previous maximum, giving polynomial bit length.

## Application to a coupled triple

Suppose the absolute changes are in {0,a,b,a+b}, 0<a<b. Let
g=gcd(a,b). If b/g <= 6, all changes divided by g are bounded by 11.
Use the single-class algorithm in [factor.md](factor.md) with scale g.
This also handles doubling. Otherwise choose an integer t with
ta congruent to g modulo b. Apply the theorem to tw, modulus b and
d=g. The small representatives on positive changes a,b,a+b are
respectively g,0,g. Relative to a minimum A this lifts exactly gx
of [hexagon.md](hexagon.md). Since w-w(A)=ax+by on matchings, both
x and y are affine. Two ordinary weighted matching optimizations
give the extrema of x-y. The hexagon construction then produces
the full red-count spectrum and witnesses in deterministic polynomial
time. For arbitrary binary integer weights the hexagon part still
has polynomially many points, as each coordinate counts at most
half the vertices.

This does not handle arbitrary gain sets or prove the lifting claim
for nonbipartite graphs. The directed-cycle representation is crucial.

## Checks

[ears.py](ears.py) enumerates return contact orders on two model
detours, checks the arc identity and tests adjacency by comparing
permutations. Separately it enumerates small matching families,
checks the modular promise and verifies affine consistency by exact
rational elimination. These finite tests do not formally verify
the proof or implement the entire optimization algorithm.
