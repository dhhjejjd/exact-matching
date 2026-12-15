# Expanding only odd cuts with internal cost and multiple crossings

Consider a loopless undirected graph with nonnegative integer edge
costs. Parallel edges are allowed. Suppose a perfect matching exists,
and let K be the **true maximum** perfect matching cost. We want
all attainable costs with one witness per cost. For Exact Matching
these are the red counts.

Use a laminar upper certificate from weighted matching. For every
fractional perfect matching x (nonnegative, degree one at each
vertex) it satisfies

    w(x) + sum_S z_S e_S(x) <= K,
    e_S(x) = (x(delta(S))-1)/2.                              (1)

The shores S are odd with positive integer z_S. See
[oddspan, Section 1](oddspan.md#1-odd-cut-certificates) for
normalization and verification. Keep one orientation per cut,
rooted away from a fixed vertex, and drop trivial cuts.

Call a shore S **mixed** here if some single perfect matching
simultaneously

* has at least three edges crossing S, and
* uses an edge of positive cost with both ends in S.

Test this by fixing each positive internal edge in turn and
maximizing the number of crossings on the remaining graph by
ordinary weighted matching. Make the inclusion tree with the whole
vertex set as root. Let b be the largest number of mixed children
of any node. Other children do not contribute to b.

**Theorem.** For this choice of certificate the deterministic time
to list the spectrum and witnesses is at most

    (1+b)^O(K)  2^(2^O(K+1))  poly(input size).

In particular, the maximum K suffices as parameter if b is bounded
by a function of K times a fixed power of the logarithm of input
size. The total branching degree and depth can be unbounded.
An alternative bound replaces the first factor by the actual
number of rooted connected sets traversed below.

For example a positive triangle shore never counts toward b,
even with arbitrarily many positive internal edges. Section 4
gives two families with arbitrarily large odd shores where
the distinction is forced by **every** upper certificate. Both
have unbounded upper relaxation from [colorpoly](colorpoly.md)
at fixed K. One family has b=0 with a hub root. The other
shows the remaining enumeration barrier.

## 1. The local solver

On a graph with nonnegative integer costs define L by maximizing
the cost over fractional perfect matchings subject to the extra
condition that the restriction to cost-zero edges is in their
matching polytope. This means a convex combination of matchings,
which need not be perfect. We only need an upper bound on L.

On an instance where every integral perfect matching costs at
most K, discard edges costing more than K. Replace an edge of
cost c>0 by a private path of length 2c-1 with colors alternating
from red to red. Keep cost-zero edges blue. Perfect matchings
use either all red positions of a path or all blue positions
of it. The number of reds is exactly the old cost.

On the two-color relaxation of
[colorpoly](colorpoly.md), all red positions on one path have
the same fractional value by the internal degree equations.
Project that value to the original edge. The result has degree
one, and its old zero edges are a restriction of a mixture of
blue matchings. Thus the two-color maximum U is at most L.
The algorithm of [sparebox](sparebox.md) gives the local
spectrum and witnesses in double exponential parameter time
for L=O(K), including the polynomial path expansion cost.
No relaxation of a mixed odd cut to a support permutation is
used.

## 2. One pass over the upper tree

For each nonroot node A and each original edge f crossing A,
store all costs of covering A with f as sole exit, including
f and its cost. Keep an actual matching per value. Skip the
condition if outside A, after removing the outside endpoint
of f, there is no perfect matching. The root asks for the
unrestricted answer. Process nodes from small to large.
Every stored solution extends to a full matching by the
outside test, hence there are at most K+1 keys per condition.

At each top A enumerate connected sets C containing A in
its descendant tree by following **only mixed child edges**.
The sum of the z values on edges inside C must not exceed K.
Include the singleton C. Let the frontier consist of all
children of nodes in C which do not belong to C. The
frontier shores are disjoint. Each gets one of two modes.

1. Contract it to a marker with exactly one exit. Use its
   computed table for the choice of exit and cost.
2. Keep the entire shore open, deleting its positive internal
   edges. Allow any number of exits.

For each pattern build a local graph. Retain every vertex
of A outside contracted shores. If A is proper, represent its
complement by one marker with only the edge f. Omit loops
after contraction. For an original surviving edge g, combine
one table entry from each incident contracted child with
exit g. Make one local edge per combination. Its lift is the
union of the chosen partial matchings and g. Price it by the
cost of that union, counting g just once. In particular edges
joining two markers are allowed. Discard costs above K.

Solve this graph by Section 1. Each answer lifts by the
stored matchings. Each contracted marker uses one edge,
so lifts meet only at the agreed crossing edges. The outside
test lets us retain these answers in the table for A.

### Why few prescriptions suffice

Take a full matching M for a desired table entry. Starting
at A follow a child exactly if M crosses it at least three
times **and** pays inside it. All followed edges are mixed.
By (1) they fit the budget, since e_S(M) is at least one
on each and nonnegative everywhere.

On the resulting frontier prescribe contraction at a shore
crossed once with positive internal cost. Prescribe the open
mode on every shore crossed more than once. These have zero
internal cost by construction. The remaining shores have one
exit and zero internal cost, so either mode works for M.
On contraction the relevant table entry exists by induction,
using the rest of M for the outside test.

The first prescriptions number at most w(M) by disjointness
and integrality. The second number at most K-w(M) by (1).
Thus **at most K** binary prescriptions suffice together.
Use distinct binary identifiers for the frontier and try
all projections to at most K-1 bits and all binary maps on
the resulting labels. For K=0 use just the open pattern.
Some projection separates any K specified names, by
successively splitting nonsingleton classes. Therefore an
enumerated pattern realizes all the prescriptions. This proves
completeness at each top, and soundness followed by lifting.

## 3. Why the local relaxation stays small

Take any feasible point for L of Section 1 in a local graph.
Lift each local edge mass to every edge of its chosen lift,
counting the original crossing edge only once. On the
complement of A use a fixed outside completion at f, if
needed. This gives a fractional perfect matching x in the
original graph. At each contracted marker the incident mass
is one, so its branch including the crossing is a mixture
of actual partial matchings. The lifted cost is the local
cost plus the nonnegative cost of the outside completion.

For every active tree edge outside the internal edges of C,
one of its shores lies in a contracted branch, in the fixed
outside, or in an open frontier shore. This includes the
frontier cuts themselves and cuts above A, using complements.
In the first two cases the internal edge mass on that odd set
is at most half its size rounded down by the actual matchings.
In the third case **every retained edge internal to the odd
set is an original cost-zero edge**, with unchanged endpoints
and no table surcharge. Its mass comes from a restriction of
the zero-edge matching mixture, so the same inequality holds.
Consequently all those e_S(x) are nonnegative.

For the remaining cuts use e_S(x) at least -1/2. By (1),

    local cost <= w(x) <= K + (sum of internal charges)/2
                         <= 3K/2.

This is the point of restricting just the zero edges to their
matching polytope. Degree equations alone would let every open
odd block contribute a loss, even when no money is spent there.

Each connected set uses at most K internal edges. For one top,
record a depth-first walk with return steps and child indices
among mixed children only. This gives at most
(K+1)(1+b)^(2K) possibilities. A preorder search can generate
them with polynomial work per set. The patterns cost at most
2^(2^O(K+1)) times (1+log N)^O(K) for input size N. Absorb
the latter factor into a parameter function times N. Edge
alternatives use at most two tables at once. The tables are
computed once per node, so the two enumeration factors and
the local solver cost multiply only once. This proves the
theorem.

### Arbitrary signed weights

Let H be the integral maximum for arbitrary binary integer
weights and l_f the minimum under the degree equations.
As in [foldspan, Section 5](foldspan.md#5-obtaining-the-certificate),
assignment on the bipartite double cover gives integer p_v
with p_u+p_v at most 2w(uv) and sum p_v = 2l_f.
Apply the theorem to costs 2w(uv)-p_u-p_v. The new K is
2(H-l_f). Decode by adding the potential sum and halving.
Measure b on the reduced instance. Negating the original
objective gives the other orientation. In particular, when
the fractional minimum equals the integral minimum this uses
twice the true span. No bound on the fractional maximum
is needed.

## 4. Two forced families

Fix even h at least two and even m at least 2h+6. Use m sites
of odd size q=2d+1 at least five, each labeled 0 through 2d.
Inside a site the negatives are 0,2,...,2d-2. The positives
are the other d+1 vertices. Take all blue edges between these
two classes and one red edge (2d-1,2d). In particular we have
the cycle in label order. Join positives from distinct sites
by all blue edges. Add h independent hubs.

* In the first family every hub sees vertex 0 of each site.
* In the second every hub sees vertices 0 and 2 of each site.

All hub edges are blue. Write s_i for hub mass entering site
i and r_i for its red mass. Subtract the negative degree sum
from the positive one inside a site. The mass sent from
positives to other sites is 1+s_i-2r_i, so even fractionally

    e_i = s_i-r_i,             w = h - sum_i e_i.              (2)

Thus unit charges on the sites work. Achieve h by assigning
the hubs to vertex 0 in h distinct sites, using their red
edges, and pairing the remaining internal vertices there.
Each other site can expose one arbitrary positive. Pair these
across sites. Hence K=h.

In the first family a red forces s_i=1 and e_i=0. No site
is mixed. In the second take any j sites, 1 through h/2.
Assign two hubs to each at 0 and 2, use its red edge, and
expose positive 1 to another site. Give h-2j other sites
one hub and a red edge each. All remaining sites expose
one positive. The number of positives to pair is m-h+2j,
one per participating site. This realizes h-j and exactly
the j chosen multiple crossings. In particular **any**
h/2 sites can occur together as mixed children of a witness.

In both families U is at least h+(m-h)/2. Keep the h
single-spoke red sites of the maximum construction and take
halves around the other site cycles. The blue portions of
those cycles are half paths, each a mixture of two alternating
matchings. All red edges are disjoint. This is feasible for
the separate color polytopes. The gap grows at fixed h.

### Forcing the certificates

Fix i. Use half of its cycle and half of a Hamiltonian cycle
on the complement. To construct the latter, put the h hubs
in circular order and partition the other sites into h
ordered segments of length at least two, one between each
successive pair of hubs. Traverse the first site in each
segment in order

    0, 2d, 2d-1, ..., 1,

the last in reverse order of this list, and each intermediate
site in order

    2d-1, 2d-2, ..., 0, 2d.

The connections use only the given edges. This fractional
point has e_i=-1/2 and all other site excesses zero, giving
cost h+1/2. Any proper nonempty cut other than site i up to
complement splits at least one cycle and has mass at least
one. Thus every certificate (1) must charge site i at
least one.

For a matching with site i alone exceptional, the second
family uses the j=1 construction. In the first, send one
hub to vertex 0 there, expose 1 and 2d to other sites and
pair the rest internally. Use the other h-1 hubs in distinct
single-spoke red sites. The m-h remaining sites each have
one free positive. Pair two with the exceptional site and
pair the rest. This too achieves h-1. Hence every site charge
is exactly one. By (2) every additional positive cut would
be tight, meaning crossed once by **every** perfect matching.

For clarity we exclude such additional nontrivial cuts directly.
Laminarity with the forced site cuts allows either a proper
subset inside a site up to complement, or a union of whole
sites and hubs. A proper odd subset of one site of size at
least three leaves at least two vertices there. Two disjoint
internal blue edges can be chosen across this split: if both
parts meet both classes, use opposite directions. If one part
is monochromatic, use two vertices there and two of the
opposite class outside. Complete to saturate the negatives,
leaving one positive to pair across sites. This extends to
a full matching by assigning hubs to other distinct sites
and pairing the free positives. Thus this cut is not tight.

Contracting whole sites for the second case gives a clique
of m site vertices and h independent hubs complete to it.
Every perfect matching of this graph lifts via single exits.
For a nontrivial odd cut choose the side with at least m/2
sites. Match any three vertices of the other side to three
such sites. At least m-6 sites remain, enough for the
remaining hubs. Pair the remaining even number of sites.
The lift crosses the cut at least three times.

With a hub as root, all m forced cuts are therefore siblings.
With a site vertex as root the other m-1 are still siblings
under the complementary shore. Changing the certificate
cannot eliminate the second family's large branching. For
a hub root the first family has b=0 and the second b=m.
The construction separates the methods, not the complexity
of the underlying decision problem. In particular, enumerating
all genuine sets of simultaneous mixed children can require
binom(m,h/2) choices. This is not a lower bound for general
Exact Matching.

## 5. Checks and remaining problem

Run `python mixedtree.py` alongside [oddspan.py](oddspan.py),
[colorpoly.py](colorpoly.py), [sparebox.py](sparebox.py) and
their dependencies. The code returns matching edge indices.
As in oddspan the default NetworkX dual adapter is version
dependent and checks the certificate separately. The local
driver uses heuristic price proposals with exact integer
bounds. The theoretical running time uses polynomial-time
separation for optimal prices. On graphs with at most 2K+2
vertices the reference routine uses direct subset DP.

Tests compare full spectra and witnesses with vertex recursion,
including signed costs, parallel edges, nested cuts and the
two hub patterns, and check the half-cycle certificates in
the dense families. These finite tests are separate from
the proof. There is no proof-assistant verification.

An algorithm in K alone would still need to cope with
unbounded numbers of mixed children or circumvent this
decomposition. Unrestricted deterministic polynomial time
would require an additional advance beyond that.

