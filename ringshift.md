# Exact Matching at half size in marked cubic expanders

In a simple cubic graph mark one incident edge at each vertex.
A legal packing is a union of vertex-disjoint cycles using the
marked edge at each visited vertex. An edge may be marked at
either, both, or neither of its ends.

**Reduction.** General Exact Matching reduces deterministically
to a legal packing visiting exactly N/2 vertices of a marked
cubic graph of order N divisible by four. The graph is
3-vertex-connected and has edge expansion bounded below by an
absolute positive constant. For an input of order n it has
N = O(n²) vertices. For a chosen input target k, simultaneously
for every j between 0 and n/2 there is a bijection

    perfect matchings with j red edges
       <--> legal packings of size N/2 + j - k.

The reverse reduction is immediate from [short.md](short.md).
Replace each vertex by a red three-vertex path, putting the marked
port in the middle, and join corresponding ports by blue edges.
The blue edges are a perfect matching. Setting a bit to one when
a blue edge is absent, the two unmarked bits must sum over the
integers to the marked bit. Every visit contributes one red edge
and has a unique completion. Connectivity and expansion in this
note refer to the cubic graph before this replacement.

This separates the role of the marks from ordinary cycle packing.
Without marks [cubicband.md](cubicband.md) guarantees the even
half-size target on these graphs for all sufficiently large N.
The expander edges below can be unusable in legal packings.
The result does not assert expansion after removal of forced
edges or a complexity lower bound for decision.

## 1. Equalizing the core

Start with a simple graph on n=2r positive vertices, m edges,
w of them red, and no isolated vertices. Assume 0 <= k <= r.
Other decision cases are immediate. Use the binary trees of
short.md with heights

    h_v = max(2,ceil(log2 degree(v))).

There are 2^h_v - 1 vertices per tree, each with a marked parent
port and two unmarked child ports. Assign each incidence a separate
outlet at the bottom and keep the rest as spares. A relay has a
marked input, an unmarked output and a spare. All spares will
carry zero, so a relay copies its bit.

Link each original edge's outlets by a chain of two relays for
blue and three for red. Pair the roots arbitrarily. Set

    M = n + 2 max_v h_v + 4,       D = r M.

Link the marked root ports of each pair u,v by a chain of
M - 2 - h_u - h_v relays. This is at least four. The common
root bit equals the number of selected incidences at each of
the two vertices. In particular an active root chooses exactly
one incidence and visits h_v tree vertices. The chosen original
edges form a matching whose covered vertices consist of whole
root pairs. With l active pairs and j red choices the visit count
is exactly

    l M + j,       0 <= j <= l <= r.

Indeed the original-edge chains contribute 2l+j and the trees
and root chains contribute l(M-2). The bits are uniquely fixed
by these choices.

Let C0 be the order so far. Add p in [0,M-1] vertices so that
the resulting order C satisfies

    C - D - 2k = r+1 (mod M).

To add one vertex, take a spare of the last root chain and join
it to an unmarked port of a new vertex. Its two remaining ports
are spares. Repeat using the new marked spare. The last marked
spare will be zero, forcing both unmarked ports to zero, and so
on backwards. This padding adds no visits.

## 2. Two rings and the target

Let S be the number of remaining spares. Put

    delta = 2(D+k) - C,        s = (S-delta)/2.

Attach s spares to the first ring and S-s to the second, at
distinct ring vertices. Each core component must attach to both.
Here is the arithmetic justifying this choice. Write P for
sum_v 2^h_v and H for sum_v h_v. Direct counting gives

    C = P-H + 2m+w + D-4r + p,
    S = C+2r-2m,
    s = P-H + m+w-3r+p-k,      S-s = D+r-m+k.

Since P-H >= 4r and r <= m <= r(n-1), both allocations are
at least r. There are at most r core components, each containing
a root chain with at least three remaining spares. First give
each component one attachment on each ring, then distribute the
rest arbitrarily.

Take q = ceil(sqrt(C)), increasing by one if needed to make
D+k+5q²+s even. The ring lengths are

    A = 5q²+s,      B = 5q²+S-s.

Every ring vertex marks the edge to its successor. Use the free
third port for a spare attachment or a cross-ring link as described
below. Summing the local equations around a ring shows that all
third-port bits are zero and every ring bit is the same. Thus the
two rings independently contribute either zero or their full
length. This also proves the spare assumptions above.

Now B-A=delta, so N=C+A+B=2(A+D+k) is divisible by four.
For size A+D+j, omitting both rings is impossible since A>C.
Taking both is impossible since B>D+r (use S>=0, q²>=C
and C>=D, the latter also follows from the core count).
Taking B alone requires a core count C-D-2k+j with residue
r+1+j in [r+1,2r+1], disjoint from [0,r] modulo M.
Taking A alone forces l=r and the prescribed red count j.
This proves the bijection, including its converse. The trees
use O(m+n) vertices, root chains O(n²), and all other overhead
is linear in C.

## 3. Wiring the cross-ring links

Index q² consecutive intervals on each ring by pairs (x,y)
modulo q in lexicographic order. Each interval has five link
vertices and at most one attachment vertex, possible since
S <= C <= q². Link the five vertices of each first interval to
the corresponding positions of second intervals indexed by

    (x,y), (x+2y,y), (x+2y+1,y), (x,y+2x), (x,y+2x+1).

Each map is a permutation. Different positions use distinct
physical endpoints even for coincident images. This gives a
simple cubic graph.

Each pair of equally indexed intervals is connected by its
identity link and has at most twelve vertices. Contracting these
cells and retaining the other four link families gives the
[Margulis–Gabber–Galil expander, Theorem 8.2 of Hoory, Linial
and Wigderson](https://webusers.imj-prg.fr/~julien.marche/Ref_GL_GT/LinialHooryWigderson_expander_survey.pdf#page=65).
The four forward maps and their inverses give its eight
incidences, counted with multiplicity. Write h>0 for a uniform
edge expansion bound.

For any cut of size b, at most b cells are split. Of the two
sets of whole cells the smaller has size at most 9b/h: its
boundary in the contracted graph goes to split cells on at
most 8b incidences and across the given cut on at most b.
Choose the side with fewer ring vertices, say R of them.
Then R <= 12(1+9/h)b, by bounding the side with fewer whole
cells first.

On this side let J count core vertices with at least one spare
attachment. Then J <= R+b by distinct ring endpoints. The other
T core vertices on this side induce a forest. Indeed every core
cycle must pass through at least two chains between distinct
trees, each still carrying spares; padding is pendant. Thus
at least T edges leave these T vertices, and T <= 3J+b.
The side has O(b) vertices. This proves uniform expansion.

## 4. Connectivity

A cut of size at most two cannot split both rings. If one ring
splits, both cut edges lie on it. Every intact core component
attaches to the unsplit ring, and every vertex of the split
ring has a third edge either there or to a core component.
This is impossible. Two unsplit rings cannot be on opposite
sides because of the cross links.

A nonempty side containing only core vertices also has at least
three outgoing edges. If it induces a forest this follows from
cubic degrees. Otherwise a cycle uses at least two entire linking
chains, since contracting the original trees gives a loopless
multigraph and the padding is pendant. Each chain has at least
two ring attachments even after padding. This rules out every
edge cut below three.

In a simple cubic graph this implies 3-vertex-connectivity.
A cut vertex would give a bridge. If deleting two vertices
disconnects the graph, each resulting component requires at
least three edges to the deleted vertices. Thus there are two
components, the removed vertices are nonadjacent, and each
has neighbors in both components. Adjoining one removed vertex
to the component where it has two neighbors gives a two-edge
cut, a contradiction.

## Verification

[ringshift.py](ringshift.py) constructs the marked and expanded
graphs. Its verifier branches on edge bits, propagating only
the three allowed local states. It compares decoded witnesses
and all shifted multiplicities to direct enumeration in the
input, and checks connectivity after vertex removals on the
smaller examples. Expansion is proved above, not estimated from
these finite runs. No formalization or priority claim is made.

