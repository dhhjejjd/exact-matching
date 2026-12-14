# Averaging before odd-cut separation loses parity

Fix a minimum perfect matching M. In the [transition graph](double.md)
a step u to v adds the nonmatching edge from u to the mate of v
and subtracts the matching edge at v. A simple directed cycle C
has signed update D and gives a degree-two multiset F = 2M + D.
Cost counts red edges. Throughout this note M is blue.

For an individual candidate, all odd cuts of F/2 have value at least
one exactly when every component of F is even. Indeed a cut of F
has even size, so only unions of components can violate the bound.
In the even-component case alternating edges split F into two
perfect matchings. If F has odd cost, one matching is odd and costs
at most as much as F.

**Theorem.** For every even m >= 6 there is a simple brick on 10m
vertices with minimum cost zero and minimum odd cost m+1. For every
minimum reference M there is a distribution on simple directed
cycles all of cost exactly five such that

    x = average of F/2

is positive on every edge and is a convex combination of perfect
matchings of cost at most four. All the cycle costs and parities
survive arbitrary additive changes preserving the corresponding
differences on all perfect matchings.

Thus one can restrict to the exact target cost before averaging.
At budget five even separation over the entire convex
hull of cheap perfect matchings on the averaged vector cannot certify
the absence of an odd matching. Each candidate fails some odd cut,
but no single inequality valid for that hull excludes the mixture.
This concerns a relaxation for bounded correct parity matching.
It makes no claim about signed Pfaffian coefficients.

## A ring of Petersen graphs

Use the Petersen graph with edge set E given by the union of the
following six perfect matchings. Branching on the partner of 0
gives two completions per choice and exhausts the list.

    P0  01 23 49 57 68
    P1  01 27 34 58 69
    P2  04 12 38 57 69
    P3  04 16 23 58 79
    P4  05 12 34 68 79
    P5  05 16 27 38 49

Color 01, 57 and 69 red. The first three matchings cost two and
the others zero. Every edge occurs twice. The local obstruction
uses the Petersen phenomenon in [Lovasz's matching lattice work](https://www.sciencedirect.com/science/article/pii/0095895687900219)
as in the [earlier example](relabel.md). We give explicit integer
identities below, so no structure theorem is needed.

Take m copies in a ring. Join 0,1 of each copy to 5,7 of the next
by all four red edges. The Petersen graph is 3-connected and
bicritical, directly checkable by deleting each pair of vertices.
Two deletions can break at most one join, so connectivity persists.
For deletions in distinct copies choose one edge per join along an
interval between them, avoiding deleted ends. Each affected copy
has two vertices unavailable and can match the rest. Two deletions
in the same copy need only internal matchings. Thus the ring is a
brick.

In a perfect matching the join counts all have the same parity.
If even, replace each doubled join by the two internal red port
edges 01 and 57. This preserves cost and yields internal matchings
of even cost. Otherwise every join contributes one red edge. In a
copy with 0 and 7 unavailable either of the following is possible.

    N  12 34 58 69
    Q  16 23 49 58

Use 0 to 7 throughout, with N in one copy and Q elsewhere. This
gives m+1, the least possible odd cost. Every minimum consists of
independent choices among P3, P4 and P5.

## Local cycles and a splice

Activate one copy j. For i = 3,4,5 let F_i be E minus P_i there
and 2M elsewhere. Its cost is three. Each local complement consists
of two 5-cycles. When the local M differs from P_i they share
one edge, so its four
other edges lie two per 5-cycle. The shared edge links their exposed
vertices. After cancelling common edges of F_i and 2M, traverse one
5-cycle starting and ending at its exposed vertex, cross the linking
matching edge, traverse the other 5-cycle and cross back. The
5-cycles start and end with additions. Reading the state just
before each addition gives three distinct states per side, hence
a simple directed cycle.

If the local M equals P_i, the following cyclic state orders for
i = 3,4,5 respectively give the same claim. Each lists all states
once, and taking each state with the mate of its successor gives
exactly E minus P_i by direct substitution.

    0654782913
    0245936718
    0639174528

Every F_i here contains 01 as an addition. In the next copy k the symmetric
difference of P0 and the local M is one alternating 8-cycle, by
the list. Remove 57 from that cycle. Replace the addition 01 by
a join edge, this alternating path starting and ending with M
edges, and the other join edge. Either bijection B between the
port pairs works. The four new states are distinct and in k,
so the new return is simple. In edge-vector notation its multiset is

    J_(i,B) = F_i + P0(k) - M(k) - 01(j) - 57(k) + B.

It costs five. Here M(k) denotes the restriction to k.

## Two decompositions of the same vector

For fixed j take the six spliced returns uniformly, one per pair
(i,B). We give twelve perfect matchings whose sum equals the sum of
the six degree-two multisets. First ignore the splices, using two
copies of each F_i. Outside j take M throughout. At j use

    P0   P1   P2   P3   P4   P5
     3    3    3    1    1    1

since twice E is the sum of all six matchings. In every P0 and
P1 row switch k to P0 and replace 01(j) and 57(k) by one of the
two bijections, using the first for P0 rows and the second for P1.
The change per row is exactly J_(i,B) minus F_i, independent of i.
The switched rows cost four, the others at most two. Division by
twelve proves the convex identity.

Finally take j uniformly over the ring. Every join edge occurs in
a splice. All internal edges other than 01 occur in at least one
active complement after splicing since every edge belongs to only
two local matchings. Edge 01 occurs in the next block k via P0.
Thus every coordinate is at least 1/(12m).

## Why additive changes cannot repair the mixture

Directly from the list, as integer edge vectors,

    E = N - Q + P0 + P3 + P5.

The difference N minus Q in a single copy is a difference of two
global perfect matchings by the through construction above. Thus
E minus P_i minus twice the local M is an integer sum of global
matching differences. For example group the other terms as P0
minus P_i, P3 minus M and P5 minus M, extending both sides of
each difference identically elsewhere. The splice correction is
itself a matching difference by the switched rows. Hence
every displayed update is in the integer lattice of perfect
matching differences. Any change of edge weights into an abelian
group vanishing on those differences vanishes on every update.
This includes real costs and binary labels separately.

The construction leaves open methods retaining information about
which edges coexist in each candidate. In particular it does not
defeat odd-cut separation on each individual multiset or imply
a lower bound for general Exact Matching algorithms.

Run [mixture.py](mixture.py) with Python 3.10+ and no dependencies.
It enumerates local matchings, checks the lattice identity, recovers
simple returns by search from signed counts, and checks both
decompositions and full support with integer arithmetic. Tests
cover all adjacent minimum-reference types on six copies and a
mixed eight-copy example. The general proof is by hand.

