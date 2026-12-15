# When time expansion gives the exact static rank

Let a finite directed acyclic graph have one source s, observed
sinks X, independent arc variables x_e over the rationals and
nonnegative integer delays d_e. For each sink take the path sum

    F_v(z) = sum over paths s to v of product of x_e z^d_e.

Let h be the rank of these polynomials over K=Q(x_e), equivalently
the rank of their coefficient rows. Let D be the set of observed
total delays. Delete vertices off observed paths. Internal
observations can be made private sinks by adding one zero-delay
arc each, which only rescales rows.

In the time expansion use vertices (v,t) with t a possible remaining
delay to a sink, and arcs (u,t+d_e) to (v,t) for e=uv. Each copy
has the **same** weight x_e. Let l be the maximum number of
vertex-disjoint paths from distinct (s,t) to distinct (v,0)
for v in X.

**Sharp support criterion.** For a finite nonnegative integer
set D, equality h=l holds for every such instance with that
total delay set if and only if D contains no four distinct numbers

    a, a+p, a+q, a+p+q       (p,q positive and unequal).

In particular three delay values always suffice for exactness,
whereas four consecutive values already permit cancellation.

**Algorithm beyond the criterion.** Call a vertex upstream if
at least two different remaining delays are possible. If every
upstream vertex has at most two distinct prefix delays from s,
then h and a row basis are computable deterministically in
polynomial time, even when l overestimates h. Delays can be
given in binary. This condition holds automatically under the
displayed exclusion.

These are results on a restricted transfer model. The diagonal
matching construction in [swapgap.md](swapgap.md) translates it
to one-input deletion coefficient rank on matching-covered
bipartite graphs: make one left and one right copy per vertex,
put in blue diagonal edges and one edge per arc, and add blue
returns from sinks to s. Deleting the right copy of s and a
left sink leaves the forward paths. The matching signs are
absorbed by negating the rescaled arc variables. Integer delays
can be expanded into unit steps for the red-blue interpretation,
with size proportional to the delays. The example below already
uses delays zero and one. We make no priority claim for the
general use of dynamic graphs or path determinant arguments.

## 1. A cut with single-delay suffixes

The coefficient matrix transposed is a path matrix of the time
expansion. By the Lindström–Gessel–Viennot argument, h<=l:
in a determinant cancel intersecting families by exchanging
tails at their first intersection, choosing a fixed topological
order and a fixed pair there. This preserves weight even with
tied variables. Disjoint families can still cancel each other.

For the reverse direction and the algorithm, assume at least
two observed delays. The cases of zero and one give ranks zero
and one. The downstream vertices, with unique remaining delay
b_v, form a forward-closed set. Every observed path crosses
exactly one cut arc from upstream to downstream. For each such
arc e=uv put

    P_e = z^(d_e+b_v) F_u(z).

Let H have column e equal to the vector of unmarked path sums
from v to the sinks. Then the coefficient matrix factors as

    H diag(x_e) rows_of_coefficients(P_e).

The two outside factors use no cut variables. By Cauchy–Binet,
h is the maximum size of a set of cut arcs independent on
both sides: different subsets use distinct squarefree cut
monomials. Independence in H means the heads can be linked to
distinct observed sinks by vertex-disjoint downstream paths.
Indeed ordinary arc variables there are independent, so a
disjoint family is determined by its edge multiset and terminals.
Repeated heads give repeated columns. This is an ordinary flow
test with unit vertex capacities.

## 2. An exact independence test for the prefix rows

Assume the two-prefix hypothesis of the algorithm. Compute
prefix delays in topological order. For a two-term prefix
polynomial, call its high coefficient divided by its low
coefficient the ratio. Assign labels as follows.

* If all incoming shifted predecessor polynomials have two terms
  and their labels agree, inherit that label.
* Otherwise give this two-term vertex its own new label.

Monomials need no label. A cut shift does not alter a ratio.
An inherited row has the same ratio and same gap between
exponents as its predecessor. Also every path to a labeled
vertex passes through the vertex that introduced its label.
The suffix delay from that introducing vertex to the labeled
vertex is fixed, since two different continuations would turn
two prefix delays into at least three.

The different label ratios are algebraically independent over
the rationals. Induct along the topological order. On creation
of a new label the incoming two-coordinate vectors are not all
proportional: singleton and doubleton supports differ, two
different singleton slots differ, and distinct earlier labels
already represent distinct ratios. The ratio of the two sums
with fresh incoming edge weights is then a nonconstant rational
function of those weights. It is transcendental over the field
of earlier edges. This proves the induction, including that the
inheritance test detects all equalities.

Represent a singleton row by a pin at its delay. A two-term
row with slots i<j and label L imposes

    y_i = -rho_L y_j

on a vector in the right kernel. In each connected component
of this multigraph, propagate from a root along a spanning tree,
keeping a sign and a vector of integer exponents of the ratios.
One pin or any inconsistent cycle forces the entire component
to zero. Otherwise there is exactly one free scalar. Algebraic
independence makes the comparison of signed exponent vectors
exact. Subtract the number of free components from the number
of used slots to obtain the row rank.

This and the downstream flow test give two independence oracles
for [matroid intersection](https://math.mit.edu/~goemans/18433S11/matroid-intersect-notes.pdf).
The downstream condition can be recognized by propagating
suffix costs backward, retaining only whether there is a unique
value and what it is. Prefix propagation upstream can stop on
the third value. There is no dependence on the numerical delay
range. A row basis follows by greedy rank increases on subsets
of sinks, using the same cut and restricting H. This proves
the algorithm.

## 3. Why the exclusion suffices

Any prefix and any suffix at a vertex concatenate. When both
have multiple delays, choosing unequal positive gaps would
give the forbidden four values. Thus both sets must be pairs
with a common gap. In particular every two-slot cut row is
one of the consecutive pairs in a three-term arithmetic
progression in D.

Take a maximum disjoint family in the time expansion. From
the cut onward it projects to vertex-disjoint paths, since
every downstream vertex has just one time copy. Hence the cut
arcs are distinct and downstream independent. On the prefix
side the family assigns each row a distinct slot, its starting
delay. Take the square submatrix on those slots.

To see that its determinant is nonzero, repeatedly expand at
a row or column with just one entry. A perfect support matching
persists. If anything remains, every row and column has degree
two by counting incidences. The components are cycles on the
remaining slots, with parallel pairs allowed.

For a simple cycle of length at least three, two rows of the
same label have the same positive gap. Any two distinct pairs
in D with the same gap must share an endpoint by the exclusion.
Thus if two such edges occur on the cycle they are consecutive
and traversed in the same numerical direction. No third distinct
edge with that gap can meet both. Consequently each occurring
label has a nonzero net exponent in the cycle comparison. Its
two determinant products cannot cancel.

For parallel pairs cancellation requires the same label. But
both prefixes then pass through the common introducing vertex.
Its two prefix delays, shifted by the fixed remaining delay
along each chosen cut route, give the same two slots. Thus the
remaining delays there are identical. This violates vertex
disjointness in the expansion. This eliminates the last possible
cancellation and proves h=l.

## 4. Four delays and an exact loss of one

Given the forbidden quartet, make two channels from s with path
polynomials P and Q supported on {0,p} and {0,q}. Use two private
branches per channel. Give each channel two private continuations
to distinct sinks. Up to nonzero row scalings and a common shift
by a, the rows are

    P, z^q P, Q, z^p Q.

Writing P=P_0+P_p z^p and Q=Q_0+Q_q z^q, the identity
Q_0 P + Q_q z^q P = P_0 Q + P_p z^p Q gives rank at most
three. The first three rows are independent by inspecting the
slots p, p+q and then 0. But the four routes can take distinct
total slots 0,p+q,q,p respectively before adding a. Within
each channel they have distinct remaining delays at the join,
so the linkage has size four. Any extra values in D can be
added by private source-to-sink paths, increasing both ranks
by the same amount. This proves necessity.

[timelift.py](timelift.py) implements both oracles, shortest
augmentations, and an independent determinant expansion grouping
terms by original edge multiset and permutation sign. It checks
the unit-step example and finite small DAGs. The explicit time
expansion is for testing only. These checks are not formal
verification. No general deterministic polynomial-time algorithm
for Exact Matching follows here.
