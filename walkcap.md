# Which matched pairs need a capacity constraint?

Fix a perfect matching $P$ in a loopless undirected graph on $2n$
vertices. A red-count query asks for a perfect matching with $k$ red
edges. We also allow a binary-encoded integer cost on each edge and
ask for the least cost at that count. Parallel edges keep their
identities.

The [pricing argument for hidden products](moveprice.md) isolated
choices from a small catalogue. Here we work directly with alternating
walks in general graphs. We can compare **events of repeated visits**
in polynomial time at the requested red count, before imposing any
disjointness conditions. These comparisons supply a smaller set of
capacities that suffice for exact optimization.

**Results.** We compute a set $H\subseteq P$ in deterministic
polynomial time, depending on $P$ and the target. For any $0\le b\le |H|$
we can minimize cost at the target subject to

$$
|H\setminus M|\le b
$$

in deterministic $2^{O(b)}\operatorname{poly}(\text{input})$ time,
with a witness. In particular $b=|H|$ is an unconditional algorithm.
The budget counts only changed edges of $H$. Other changes can be
arbitrarily numerous. No embedding, cycle list, or fractional
integrality assumption is used.

For a reference selected by ordinary weighted matching as in Section 4,
suppose every single alternating flip at that reference of nonzero
red gain has gain of magnitude at most $D$ and changes at most $L$
members of $H$. The unrestricted optimum then takes
$2^{O(DL)}\operatorname{poly}(\text{input})$ time. Only local
bounds at that reference are required. A further version allows
arbitrary finite abelian group labels.

The mate digraph also occurs in [double.md](double.md). There a
degree-two multiset is split on a restricted graph class to avoid a
single label. Here the target is prescribed, and an unsplit odd part
is allowed in the relaxation but must be excluded before decoding.

## 1. The relaxation

Let $p(v)$ be the mate of $v$, and $j(v)$ its matched edge.
For each edge $i=uv$ outside $P$ use both arcs

$$
u\to p(v),\qquad v\to p(u).
$$

The first adds edge $i$ and subtracts edge $j(v)$, and the second
subtracts $j(u)$ instead. Record the corresponding differences in
red indicator and cost on the arc. A visit to a matched edge means
one subtraction, counted with multiplicity.

Let $\mathcal W$ consist of all collections of nonempty directed
closed walks of total length at most $n$ and total red gain
$\delta=k-r(P)$. The empty collection is permitted at gain zero.
Repetitions of arcs, states and walks are initially unrestricted.
For $e\in P$ write $u_e$ for its visit count. The essential property is

$$
W\in\mathcal W,\quad u_e(W)\le1\ (e\in P)
\quad\Longleftrightarrow\quad
\text{a valid alternating-cycle packing of gain }\delta
$$

up to how the cycles are ordered, started and oriented. Indeed a
closed collection has equally many arrivals and departures per
state. Each visited matched pair is entered at just one of its
ends. The incoming replacement uses the other end, and the outgoing
replacement uses the arrival state. Thus each endpoint is covered
once. The unvisited pairs retain their matching edges. Conversely
the difference of $P$ and any target matching splits into disjoint
alternating cycles, each oriented by taking every other vertex.
These use at most $n$ steps total. Costs add exactly in both directions.

In particular, testing that a directed cycle is simple on the states
alone is insufficient. The two states of a matched pair can occur
in one simple directed cycle.

## 2. Comparing violations before enforcing them

For each matched edge let

$$
B_e=\{W\in\mathcal W:u_e(W)\ge2\}.
$$

Discard empty events, identify equal events, and take one
representative edge per inclusion-**maximal** remaining event.
This is $H$. Every violation lies in some maximal event. It follows
that testing only $u_e\le1$ for $e\in H$ tests every capacity.
We make no minimality claim among all possible covers by events.

Compare $B_e,B_f$ by looking for a collection with
$u_e\ge2,\ u_f\le1$. Keep the two counts saturated at two,
the length, total gain, current start and current endpoint. Start
at any vertex, follow arcs and allow a fresh start on each return.
There is no need to keep walking through a return without closing,
since a fresh start can use that same vertex. Accept only at closed
boundaries with the required gain. All states and transitions are
polynomial in number, since the absolute gain never exceeds $n$.
The same computation with one counter tests emptiness. If a cost
ceiling is given, keep minimum cost in a state and apply the ceiling
at acceptance. This yields the analogous set for just the affordable
collections. In that version also impose the ceiling at final acceptance.
The implementation uses no ceiling. For fixed $e$ it processes all
choices of $f$ in parallel by bitsets. Two sets record for which $f$
some prefix at the state visits $f$ zero times or at most once.
On visiting $j$, its new at-most-once bit comes from its old zero
bit and its new zero bit is cleared. All other bits persist. Take
unions at merges and keep reachability even when both sets are empty.

With $|H|$ small a direct subset DP suffices. Keep the subset of
representatives already visited, and forbid any second visit to
one of them. Retain the minimum cost in each state. At the boundary
the decoded update is a genuine matching by the event cover. In
particular a minimum over the relaxation with $H$ enforced has no
issue of cancellation between different matchings.

## 3. Dependence on the number actually changed

A direct truncated subset table could still cost $|H|^{O(b)}$.
We use weighted representative sets, following the linear-algebra
method of [Fomin, Lokshtanov, Panolan and Saurabh](https://arxiv.org/abs/1304.4626).
Here is the argument for this specific table.

Assign each marker a distinct field element $a$ and vector
$(1,a,\ldots,a^{b-1})$ over a prime field of size greater than $|H|$.
Any at most $b$ distinct vectors are independent. For each fixed
length, gain, start, endpoint and number $j\le b$ of used markers,
store paths in order of increasing cost, retaining only a basis of
the exterior products of their $j$ marker vectors. The basis is
greedy in that order and has size at most $\binom bj$. For $b=0$
simply forbid all markers.

For any discarded partial path its vector is spanned by those kept
at no larger cost. A possible continuation has distinct new markers
and uses at most $b-j$ of them. Wedging with their vectors leaves the
discarded path's product nonzero. At least one of the spanning products
also remains nonzero, giving a no-costlier prefix compatible with the
same continuation. Untracked visits do not need to be checked at a
splice. Any completed collection passing the tracked capacities
satisfies all of them by Section 2. This proves preservation by
induction through the layers. Standard elimination, summed over
layers and buckets, takes $2^{O(b)}$ times a polynomial. Keep the
actual partial walks for recovery.

## 4. Bracketing the target in general graphs

Write $c$ for the secondary cost. First minimize and maximize red
count, breaking ties by least cost. Reject outside the interval,
and return a matching at equality. Otherwise find a rational
$\lambda$ and two minimizers of $c-\lambda r$ bracketing $k$.

For completeness, for endpoints $A,B$ in increasing red count order
use $\lambda=(c(B)-c(A))/(r(B)-r(A))$. Minimize the tilted objective.
If the chord is supporting, stop. Otherwise the new minimizer is
strictly between the endpoint counts. Indeed the endpoints are on
the lower convex hull of attainable points $(r,c)$, so outside that
interval the hull lies on or above the extended chord. Retain the
bracket containing $k$ or return the new minimizer if exact. This
takes at most $n$ ordinary optimizations beyond the initial pair,
using integer scaling. A vertical extreme chosen at the start is
the cheapest point there.

At a supporting chord each difference cycle from $A$ to $B$
has zero tilted change, as each can be flipped alone and their
changes sum to zero. Apply them one by one to the first crossing.
If no exact answer appears, the last lower matching $P$ and the
next higher matching differ by a single flip and both minimize
the tilted objective. Thus $0<k-r(P)<D$ whenever $D$ bounds
the nonzero absolute gains of flips at $P$.

Suppose an exact solution exists. Take a cheapest one $Y$ closest
to $P$ in symmetric difference. Every cycle of their difference
has nonnegative tilted change from $P$. No nonempty subcollection
has total red change zero. Reverting it in $Y$ would preserve
feasibility, and would either lower cost or reduce distance at equal
cost. In particular **only nonzero-gain cycles matter**. Their signed
gaps have total of magnitude at most $D$. Append the negative of
the total and steer partial sums toward zero, starting positive.
All proper prefix sums including zero are distinct in $[1-D,D]$.
Thus there are at most $2D-1$ original cycles. In fact they have
only $O(\sqrt D)$ distinct gap values by
[the deviation lemma](moveprice.md#1-two-facts-about-deviations).

If each such flip at $P$ visits at most $L$ markers, it suffices to
take $b=\min(|H|,(2D-1)L)$. This proves the promised running time
without bounding how many competing cycles can have the same gain.
The algorithm does not need to recognize the local promises.
Without valid upper bounds a negative answer at a smaller budget
excludes only solutions within that budget. An always safe alternative
bound is the maximum number of $H$ edges absent from any perfect
matching, obtainable by one ordinary optimization.

## 5. Group sums

Replace red count by additive labels in a finite abelian group $G$.
Use group elements as gain states and keep the same violation tests
and compression. The polynomial factor now also depends polynomially
on $|G|$, assuming effective group arithmetic. Choose an ordinary
minimum-cost matching as $P$. For a cheapest prescribed-label solution
closest to $P$, exactly the same reversion proof forbids any nonempty
zero-sum sublist of changes. If $d$ is the Davenport constant of
$G$, there are at most $d-1$ such flips. One may use $d\le|G|$
by prefix sums, or $d=t+1$ in $\mathbb F_2^t$ by linear dependence.
Thus with at most $L$ markers per label-changing flip, the budget
$(d-1)L$ suffices. This version follows from the proof. The code
below implements integer red counts only.

## 6. Examples and limits

**No marker despite long walks.** In a bipartite assignment instance
take idle edges as $P$. Add a directed chain of binary diamonds
from a source to a sink, with one red return arc and all other edges
blue. Every nonempty closed walk makes at least one return.
For target one there is a single lap with one of exponentially many
paths. It repeats no assignment label, so $H$ is empty.

**Separation from forcing.** In [the planar annulus](annuluspin.md)
write $q$ for its odd circumference and take the expanded all-idle
reference, including the two even positions of each stretched edge.
At target $q$ again $H$ is empty. Indeed a closed mate walk stays on
one shore. Reverse the column-shore walks under mate identification
and contract the forced three-arc chains, rotating starts if necessary.
For each projected walk the number of forward steps minus backward
steps is a multiple of $q$. Summed over the walks these counts satisfy
$f+3b=q$. Hence $f-b$ is an odd multiple of $q$ in $[-q/3,q]$, so $b=0$
and $f=q$.
A vertical excursion cannot return without a lower horizontal step,
and there is no purely vertical circuit. Exactly one top lap remains.
In contrast forcing this count as an ordinary minimum takes
$\Omega(q)$ decisions.

**The bound can be linear.** Take $t$ disjoint assignment squares
with identity reference, one red edge on the alternative per square,
and target $2\le k\le t$. For each square one may take its two-step
walk twice and use $k-2$ other squares once. This violates exactly
the two capacities of that square, which are equivalent. Thus there
are $t$ maximal classes for this reference, and a solution visits
$k$ of them. These instances are easy by other means. There is no
general logarithmic budget proved here.

## Verification

Run [walkcap.py](walkcap.py) with Python 3.10 or later and NetworkX
3.x. It constructs the bracket and the event preorder, and implements
the cost DP with exterior compression for restricted budgets. The
tests compare against direct perfect matching enumeration with
signed integer costs, including parallel alternatives. The example
of two odd triangles explicitly admits a spurious relaxed walk and
checks its rejection. The test also imports [annuluspin.py](annuluspin.py)
to check the zero-marker case on a small expanded annulus. No
proof-assistant formalization is claimed.
