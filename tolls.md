# Optimal cost transfers for nonzero matching walks

We study the cheapest perfect matching avoiding one prescribed
additive label. A [doubled walk](double.md) gives a useful lower
bound until it encounters an odd component. How far can one push
this bound by redistributing costs using **any** linear inequality
valid for all perfect matchings and tight at the reference matching?

The best such bound is computable in deterministic polynomial time.
It can improve the original finite bound by an unbounded factor.
Its own gap is also unbounded, even on six vertices. This limits a
way of avoiding the branching in [oddhit.md](oddhit.md).

## The relaxation

Use integer costs c and abelian group labels with efficient operations
and equality. Remove edges in no perfect matching by forcing each
edge and testing ordinary matching. Fix a minimum-cost perfect
matching M of cost a. Only the case where its sum is forbidden
needs work.

Write m(v) for the mate of v. For each nonmatching edge uv put
arcs u to m(v) and v to m(u). Each adds uv and subtracts the
matching edge at its second endpoint before taking the mate.
The arc label is the corresponding difference. For a simple directed
cycle C let D_C be the signed update and h_C its vector of added
edge multiplicities. Use only cycles with nonzero label in the
following program. If none exist avoidance is impossible.

    maximize t
    w >= 0 on nonmatching edges, zero on M
    w(Y) <= c(Y)-a                 for every perfect matching Y
    w dot h_C >= t                 for every nonzero cycle C.

The optimum is a lower bound on the true excess. An avoiding
matching differs from M by disjoint alternating cycles, at least
one nonzero. Its alternating traversal gives a directed cycle
and nonnegative tolls let us discard all other added edges.
Consequently a+t above budget certifies infeasibility within
budget. An actual avoiding matching at a+ceil(t) proves optimality.

Matching constraints are separated by minimizing c-w. For cycles
use the two-entry recurrence of double.md with nonnegative tolls:
for each start, length up to the vertex count and endpoint retain
the cheapest walk and the cheapest of another label. This preserves
the minimum avoiding any single label by translating that label
through the last arc. A nonzero closed walk contains a nonzero
simple component at no greater toll. All surviving edges occur
in some matching, so the tolls are bounded by the original cost
range over matchings. Restrict t to the interval from zero to
the vertex count times that range. Coefficients have polynomial
encoding length. The standard rational separation-optimization
equivalence (Groetschel, Lovasz and Schrijver, *Geometric Algorithms
and Combinatorial Optimization*) gives the polynomial algorithm.

## Why arbitrary signed transfers give no more

Allow a signed edge vector d with

    d(Y)-d(M) <= c(Y)-a    for every perfect matching Y.

Equivalently c-d gives a valid lower bound tight at M. Require
that the mate digraph with arc costs d_uv - d_{v,m(v)} has no
negative cycles, as needed by the walk bound. This is the precise
class of transfers considered here.

Take shortest-path potentials p from a new zero-cost source so
each arc cost plus p(tail)-p(head) is nonnegative. Give edge uv
the average of the resulting two opposite-choice arc costs,
and give matching edges zero. These nonnegative tolls preserve
the d-cost of **every closed walk**. Indeed reversing a walk and
taking mates of its states interchanges the two choices. It adds
the same edges and subtracts the same multiset of matching edges,
since tails and heads have the same multiset on a closed walk.
Potentials cancel on both walks. By decomposing Y versus M into
alternating cycles we obtain w(Y)=d(Y)-d(M). Thus the program
loses nothing. Conversely each feasible w serves as d directly.

An upper certificate on the program value consists of a probability
mixture of nonzero directed cycles and nonnegative weights on
perfect matchings. If the weighted matching incidences off M
dominate the mean added-edge vector, then the weighted sum of
matching excesses bounds t above. This is also the LP dual,
by using a free t before adding redundant bounds.

## Improvement and obstruction

Write ij for an undirected edge. In the triangular prism take
triangles 012 and 345 and rungs 03,14,25. Give 02 cost one,
03 and 14 cost L>1, and all others zero. Put parity labels one
on 02,03,14 only. The unique optimum is M={01,25,34}. The
directed cycle (2,1,5,4) has cost one and odd label. No cheaper
odd return exists. But the indicated parity equals membership
of 12 on matching differences, by the cut of {0,1}. The same
holds on directed updates by zero degree. A matching using 12
must use 03 and costs L. Charging L on 12 alone therefore proves
the exact excess L.

For the reverse gap take the following graph, L >= 7:

    edge    01 02 05 12 13 14 25 34 35 45 03
    cost     0  1  1  1  1  2  0  0  1  0  L

Label 34,35,45 by one, other edges zero, and forbid sum one.
This works over the integers and modulo two. The six matchings are

    M  01 25 34      0
    A  02 13 45      2
    B  02 14 35      4
    C  05 12 34      2
       03 12 45      L+1
       03 14 25      L+2

Only the last avoids the forbidden sum. Every edge occurs within
budget L+1. The two directed cycles (0,5,1,4) and (0,5,4,2)
change the label by -1 and +1. Their signed updates sum to
A+B+C-3M in indicator notation. Averaging gives t <= 4, while
the true excess is L+2. Even a perfect choice of linear transfer
cannot certify rejection at budget L+1 for large L.

## A gap without fixed or equivalent affordable bits

On K6 in lexicographic edge order take costs

    0,3,5,2,6,1,2,3,5,0,4,6,1,2,0.

Use label -x_02+x_13+x_14 on matching indicators and forbid zero.
M={01,23,45} has cost zero. At budget eight all edge indicators
vary, no two agree or are complements on the affordable family,
and every three-versus-three cut can be crossed three times.
Nevertheless the minimum avoiding cost is nine. The update of
{05,14,23} versus M and that of the directed cycle (0,3,5,2)
have opposite nonzero labels. Their sum is the sum of the updates
of {02,14,35} and {05,12,34}, both costing eight. Thus t <= 8.
All finite claims here can be checked on the fifteen matchings.
The example does not exclude stronger preprocessing using joint
compatibility of several edge choices.

## Checks and limitations

Run `python tolls.py` with NetworkX, SymPy, double.py and oddhit.py.
It solves the tiny LPs by explicit constraint enumeration and exact
simplex, then checks the tolls by matching and walk separation.
The prism and gap families use L=7,31,1001. The six-vertex gaps
are checked modulo two and seventeen (the latter distinguishes all
relevant integer sums). The LP optima for the two gap examples
are four and eight. The code does not implement the ellipsoid
algorithm or a proof-assistant formalization. None of these results
removes the general width dependence of oddhit.md or resolves
general Exact Matching.
