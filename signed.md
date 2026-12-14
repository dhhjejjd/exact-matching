# Avoiding one group value in integral signed incidence systems

Let A be an integer matrix with column l1 norms at most two. Consider

    P = {x : Ax = b, 0 <= x <= u}

with binary-encoded integer data and finite nonnegative upper bounds.
Assign integer costs c and labels g in an abelian group to the columns.
Both are linear in the multiplicities. We assume polynomial-time
operations and equality on the sums used below, including binary
multiples by repeated doubling.

**Theorem.** If P is integral, a cheapest integer point whose label
differs from a given value can be found deterministically in polynomial
time. This includes minimum cost at prescribed parity. The algorithm
uses one ordinary minimum-cost flow problem, at most one doubled
residual search, and Euler tours of linear size. It need not test
integrality in advance. On other inputs it either gives a correct
answer or exhibits a nonempty face without integer points.

In particular this works on arbitrary graphs for capacitated exact
degree factors when all demands and capacities are even. There is no
assumption on the number or arrangement of odd cycles, and capacities
are not expanded in unary. Costs and labels may be unrelated.

The starting point is the [two-entry search for BvN graphs](double.md).
Here a simple cycle can use two copies of a variable, even if only
one unit of slack remains. Splitting must respect upper bounds,
multiplicity and incidence signs. For context see the [bounded
correct parity matching problem](https://arxiv.org/abs/2207.09797)
and [congruency constraints for TU systems](https://arxiv.org/abs/2109.03148).
Avoiding one label in a larger group does not prescribe a residue.

## Two endpoints

First assume each column e has two endpoint occurrences (v,s),(w,t)
with signs s,t in {+1,-1}. Endpoints may coincide. Its contribution
to Ax is s times x_e at v and t times x_e at w, added if necessary.
A zero column can have two opposite occurrences at one vertex.

For columns of norm one add a common dummy vertex and give each
such column a second occurrence of sign +1 there. Add a dummy
variable y with both signs negative there, zero cost and zero label.
Let h in {0,1} be the parity of the original sum of b.
The dummy equation is

    sum(single-end variables) - 2y = -h.

The sum on the left before subtracting 2y has parity h for integer
solutions by the original equations. Thus y is nonnegative on the
real polytope and integral on its integer points. Give y upper bound one plus the sum of the single-end capacities.
The extension is an affine bijection preserving integer points in
both directions. Use right side zero for even data and an even
upper bound rounded up if necessary. In the rest of the proof
we work with the two-endpoint system.

## Splitting an integer vector F in 2P

In each coordinate leave r_e copies as follows.

    F_e = 0 or 2u_e                  r_e = 0
    strictly between, F_e odd        r_e = 1
    strictly between, F_e even       r_e = 2

Give each output (F-r)/2 initially. Even assigning every remaining
copy of one column to the same output respects both bounds. The
multigraph of the remaining occurrences has even degrees, since
Ar is even modulo two. Its support contains every strictly interior
coordinate of F/2.

For a component S, let b' = b - A(F-r)/2. If the face fixing all
coordinates at the bounds attained by F/2 contains an integer point,
the sum of b' over S is even. Indeed subtract the initial allocation
from that integer point. The difference is supported on interior
columns and each contributes an even sum inside its component.
But Ar = 2b', so the parity of that sum is exactly the parity of
the number of remaining copies with equal endpoint signs in S.
If this count is odd, the stated face contains F/2 but no integer
point. For even b and u the count is automatically even, since
bound columns contribute only zero or an even upper bound, and
interior columns in S contribute an even total to the initial
allocation's incidence sum over S.

Otherwise traverse an Euler tour in each component. Assign each
occurrence a sign +1 for the first output or -1 for the second.
At each passage through a vertex require the signed incidence of the
incoming copy times its assignment sign to cancel that of the outgoing
copy times its assignment sign. Starting with either assignment and
propagating around the tour is consistent. The product of the
propagation factors is the product of -st over all copies, hence +1.
The output difference has incidence zero, and the sum is F, proving
the split. There are at most two residual copies per column.

## An ordinary flow gives the first optimum

Use nodes (v,+1),(v,-1) with required net outflow b_v and -b_v.
For column e put in two arcs, each with capacity u_e and cost c_e,

    (v,s) -> (w,-t)        (w,t) -> (v,-s).

Any x in P sends x_e on each arc. Conversely sum the two arc flows
per column to obtain F. Subtracting the two balance equations per
vertex gives AF = 2b, so F/2 lies in P. Thus the flow optimum is
twice the LP optimum. Use a polynomial-time integral min-cost
flow algorithm. Infeasibility proves P empty. Otherwise apply the
split to the optimal F. Both outputs are optimal since their mean
is optimal. Choose one as M.

This also proves an equivalence. P is integral exactly when every
integer F in 2P splits. The forward direction follows from the face
argument. For the reverse, expose any vertex by an integer objective
(for instance penalize moving away from each of its bound coordinates).
Its optimum is unique, so both outputs must be that vertex.

## Finding a different label

Return M if its label is allowed. Otherwise for each column and each
d in {+1,-1} with M_e+d in bounds, insert the two arcs

    (v,ds) -> (w,-dt)       (w,dt) -> (v,-ds)

with cost d c_e, label d g_e and recorded change d on e.
A simple directed cycle has total update D satisfying AD = 0 by
cancellation. Each sign of change uses at most two arcs per column,
so F = 2M + D belongs to 2P. Consequently every cycle has nonnegative
cost by LP optimality of M, even before splitting.

Conversely for any integer feasible X, take the signed copies in
X-M. At each vertex pair positive incidence occurrences with negative
ones, counting the change sign in the incidence. Following pairs
and copies gives closed directed walks in the residual graph. This
is an existence argument only. Their decomposition into simple
cycles accounts for the total cost and label change. If the label
changes, some nonzero-label cycle costs at most the excess of X.

Find the cheapest nonzero-label return as in [the two-entry
algorithm](double.md). From each start, for each exact length through
twice the number of vertices, retain at each endpoint the cheapest
two distinct labels with witnesses, or fewer if necessary. Any
continuation forbids only one prefix label, so truncation is exact
by induction. This takes O(n^2 m) extensions for n vertices and
m columns, apart from witness and arithmetic costs. No return
proves infeasibility of avoidance. Extract a nonzero simple cycle
from a cheapest qualifying return. It has the same cost by
nonnegativity and minimality.

Split its F. The two outputs have nonnegative excesses summing to
the cycle cost. Their label differences sum to the nonzero cycle
label, so one output changes label. That output attains the lower
bound above. A failed split at either stage gives the explicit
nonintegral face certificate, never an inference of infeasibility.
For the dummy extension the certificate projects to a face by
the affine bijection.

## Scope and checks

Even data also allow separable convex piecewise-linear costs with
integer slopes and even breakpoints, by making parallel segments
of even widths and identical per-unit labels. Cheapest-first filling
for a given total preserves the label and realizes the cost.
Ordinary unit-demand matching on a general graph need not have an
integral degree relaxation. Doubling the demands changes the feasible
objects and does not resolve general Exact Matching.

Run [signed.py](signed.py) with NetworkX 3.x. The function best
handles two-endpoint systems and cyclic labels. Its first solution
is optimal and its optional second solution is cheapest with a
different label. The implementation uses the NetworkX capacity-scaling flow routine.
The audit independently enumerates integer points and pair sums
on small signed instances including loops, compares the solver
with exhaustive optimization and tests a capacity of 2^100.
These are finite checks of a hand proof, without formalization
or a priority claim.

