# Exact Matching with a frontier for opposite orientations

Let M be a supplied perfect matching of a simple graph on 2n vertices,
with red count of opposite parity to the target. Write u* for the
mate of u. For each edge uv* put in the arc u to v and its mate
reverse v* to u*. Use the red bit of the edge as weight and its XOR
with the red bit of uu* as parity label. Keep loops from M.

Let g be the shortest **unrestricted** odd-label closed walk length
in this digraph. Parity BFS computes it. If g exceeds n there is no
solution. Otherwise set L=n-g.

**Theorem.** Deterministic decision and witness recovery take
2^O(L+w) poly(n) time, where w is the polynomially computable width
below. In particular this is polynomial when L+w is logarithmic.
For a bipartite graph w is zero. Even on connected nonbipartite
graphs with L=2, w can grow linearly.

This extends the [bipartite walk method](longodd.md). A cycle is
regular if its states use distinct M-pairs. Regular cycles partitioning
the pairs represent perfect matchings: each arc uses its tail and
the mate of its head. Conversely the alternating components with M
give exactly these cycles, with two orientations per component,
including the two possible loops for an unchanged pair. Reversing
and taking mates preserves total weight and parity. An odd solution
therefore requires an odd regular cycle. The converse for unrestricted
walks is not assumed.

For g <= 2L use ordinary subset matching DP since n <= 3L (take
w=0 for this branch). Otherwise each solution has a unique odd
cycle D and at most L pairs left. Call cycles of length at most L
short. All short closed walks are even in label parity.

## Which states must survive a cut?

Designate one state of each pair positive. Try a positive root s
and fix the first arc s to h, h distinct from s. For state i and
prefix parity p use the interval

    [1 + d(h,i,p XOR label(s,h)), n - d(i,s,1 XOR p)],

where d is shortest distance with the indicated parity. Ignore empty
intervals and add time zero for s. Let a(i), b(i) be the earliest
and latest endpoints over the intervals, omitting unreachable states.
Every visit on an odd walk of length at most n in this branch lies
between these times.

Use ordinary directed distances for R(i,j)=dist(i,j)+dist(j,i).
At time t, after t arcs, the frontier consists of states i with

    a(i) <= t < max { b(j) : R(i,j*) <= L }.

The empty maximum is minus infinity. For each root take the maximum
frontier size over times 0 through n-1 and first arcs, zero if none.
Use the L+1 smallest such roots, breaking ties by index. Their maximum
width is w. D must hit one of these pairs. Root it at the earliest
in this list that it hits, orient it positively there and prohibit
earlier pairs on D. This counts it once. In the bipartite case all
reachable states stay on the root's shore, so the maximum defining
the frontier is empty.

## The state test

Write B(v) for states i with R(i,v) <= 2L. Reject if any ball exceeds
24L+4 states. Indeed, given a solution, D and its mate reverse cover
all but at most 2L states. If g <= 4L then 2n <= 10L. Otherwise
two distinct members of one ball on D lie on a closed walk of
length at most 4L via the center. This walk is even. Exchange its
return paths with D at these members. One new walk is odd and has
length at least g, leaving at most n+4L-g=5L for the other. Thus
the members are within cyclic distance 5L on D. This gives at most
10L+1 members per orientation, as required.

In addition to current state, time, parity and weight, store:

* H, all visited states in B(s).
* U, initially {s}, updated on a step to j by intersecting with
  B(j) and adjoining j.
* T, initially empty, updated by adjoining j and intersecting with
  the new frontier. The root is always in H.

Allow closure only at s with odd parity and length at most n.
Reject an internal step if its pair occurs in H, U or T before
the step. No regular D is lost. A repeated identical state splits
an odd walk into two closed walks, one of length at most L. If that
short part wraps around the root, H detects the repeat. Otherwise
U keeps the state throughout that part. A visit to i followed by
i* is detected by T since R(i,i)=0 and the frontier contains i
from its first visit through the cut just before the second.
Thus every accepted cycle is regular.

More generally suppose a short regular cycle Q hits the pairs of
an earlier i and a new j on accepted D. Orient Q to contain j.
If it contains i, exchanging returns between D and Q leaves at
most n+L-g=2L for the even walk. Its portion of D either wraps
around s, putting i in H, or keeps i in U until j. If Q contains
i* instead, R(i,j*) <= L by mate reversal, so T retains i.
This proves that the union of the memories detects the first
projected hit of every short cycle. It suffices that the assertion
hold on accepted walks, since acceptance uses only the stored state.

## Positive support

Use the squared exterior lift of [Brand, Dell and Husfeldt](https://arxiv.org/abs/1804.09448)
as detailed in [longodd.md](longodd.md), now on **pairs**. Pair i
receives the commuting square-zero generator v_i tensor v_i for
v_i=(1,i,...,i^(L-1)) in rank L, using scalar arithmetic if L=0.
Let m_Q be the product of its generators times z to the red count
of Q. Initialize with the product of (1+m_Q) over short regular
cycles avoiding the root pair. On each internal step multiply by
(1-m_Q) for each short cycle meeting the new pair and avoiding
all remembered pairs. The first-hit lemma cancels exactly the
factors touching D. Intersecting residual cycles multiply to zero.
Extract degree n-|D| in both exterior factors on the first basis
indices, and the required residual red exponent. Each extension
contributes the positive squared Vandermonde on its remaining
pairs, with empty determinant one. Merged states add linearly.

Compute products by truncated exponentiation of signed cycle sums.
In the closed-walk DP for these sums multiply the generator of
each tail pair. This kills irregular walks. For initialization
start at the positive state of the least pair and prohibit smaller
pairs. For removal start at the positive state of the new pair.
This convention counts each unoriented Q once in both calculations,
even when D visits its negative state. The number of memory choices
and the cost of exterior arithmetic are each 2^O(L+w) poly(n).
Polynomial bit lengths follow as in the bipartite proof: at most
(2n)^O(n) walks, polynomial-bit minors, truncated denominators
dividing L!, and at most n+1 factors per walk.

For search delete edges greedily while preserving a positive test,
keeping M for labels and pairing even if its loops disappear.
The intervals, conflict sets and widths per root can only shrink
and the requested order statistic can only decrease as g rises.

## Two tests of the width

On a ring of n >= 5 pairs include all four edges between neighboring
pairs. Color just the edges across one boundary red. An odd walk
winds around the ring, so g=n and its direction is fixed by the
first arc. Each pair other than the root then has only one possible
time, giving w=0 (the final root alone has a later time, and no
internal state is its mate). More precisely the initial root itself
can only conflict with its mate, which is unreachable on these walks.
Without conditioning on the first arc, states on either side of
the root can occur in both directions, and the midpoint cut retains
both states of every nonroot, nonantipodal pair. There are 2^n
odd covers by choosing which endpoint of each pair goes clockwise.

For a contrasting family let n=2m+2, m >= 5. Use a ring of 2m
pairs indexed modulo 2m. Write i for the positive state and i*
for the negative. Add forward arcs i to i+1, with mate reverses
understood throughout. At gates i=0,m add both undirected edges
between like signs of pairs i and i+1. These give transitions
across the gate switching signs in either direction. At each gate
also allow the forward step i+2 to i+3 to be replaced by two
forward steps via its own extra pair. Color the switches at gate
zero red, and color step 2 to 3 and the first step of its detour
red. Everything else including M is blue.

An odd walk must use a transit between gates: locally each switch
changes sign and closed walks use an even number. Each transit
costs at least m-1. To leave a gate after arrival costs at least
one gate arc, since the arriving sign continues into the gate.
Thus g=2m, attained by the positive ring. Yet the following odd
walk has length 2m+2:

    0, 1*, 0*, (2m-1)*, ..., m*, m+1, ..., 2m-1, 0.

Its translate by m is odd too: it crosses the red transit twice
and switches once at gate zero. Every positive ring root occurs
on one of them. Rotate to that root and fix the resulting first
arc. For the m-1 interior indices of the traversed half, one
contiguous block visits the negatives and another the positives.
Rotation splits at most one block. A cut separates at least half
these pairs, each forcing its earlier state into the frontier.
Only two extra roots remain, so even the third smallest width
is linear. This lower bound concerns this memory scheme alone.

[mate.py](mate.py) checks the two families and compares small
instances against direct undirected matching enumeration. It also
tests a graph on eight vertices where omitting T admits a false
target of one red edge. These are finite checks, not a formal
proof. Neither parameter is controlled on general inputs.

