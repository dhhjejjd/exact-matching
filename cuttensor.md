# Thinning directed transfer cuts by a tensor rank argument

We can drop **all depth and undirected width bounds for acyclic
marker assignments** in the exact rank calculation of
[flowblade](flowblade.md). More generally, only one direction
of each cut needs a small boundary. Even the networks on the two
sides of a cut may have directed cycles.

## 1. Result for Exact Matching

Use the notation of [bladecore](bladecore.md). Given a red-blue
graph, reject nonexistence of a perfect matching first. With T
the set of red endpoints, let

    r = |T| - def(G-T),       def(H) = |H| - 2 nu(H).

Use the Gallai–Edmonds D components in G-T as sites, and the
A part together with T as supplies. Assign distinct neighboring
supplies to the markers of all sites by bipartite matching.
Make a digraph on supplies: for every marker assigned p, draw
arcs q to p for all its other supply neighbors q.

Given a supply order, at each prefix cut count the distinct
heads receiving arcs across the cut in each direction separately.
Let b be the maximum over cuts of the **smaller** of the two
counts. There is no bound on the larger count.

**Theorem.** A basis of the projected site bivectors can be found
in deterministic f(r,b) poly(input size) time. In particular at
most binom(r,2) sites need retain more than one exit. All attainable
red counts with matching witnesses are computable in deterministic
parameterized time with the same parameters.

A topological order gives b=0. Ordering the strongly connected
components topologically and taking any order within each bounds
b by the largest component size. A small supplied set of vertices
whose deletion leaves a DAG also suffices: put it first and
order the remainder topologically. These results allow arbitrary
site graphs, arbitrary exterior edges and unbounded depth.
The restrictions on b and r still matter for the running time.

The main step is a statement about span over a **function field**.
We preserve all rational polynomial identities of a small measured
transfer matrix. We do not claim that deleting the same arcs from
a colored matching instance would preserve its red coefficients.

## 2. A uniform tensor lemma

In a digraph each arc u to v has its own indeterminate a_vu.
Inject s coordinate unit vectors at distinct input vertices.
The column labels x_v, each of length s, satisfy

                x_v = injection_v + sum_u a_vu x_u.

These are rational functions since I-A has determinant with
constant term one. Work over a characteristic-zero base field
which can itself contain other indeterminates independent of A.

Take N indexed vertices t_i. Suppose the x_{t_i} have rank d
and every sublist of at most d is independent. Let y_i be vectors
over the base field, of rank e with the same uniformity condition.
Take coordinates on their e-dimensional span. Assume d,e positive.

**Lemma.** The tensors x_{t_i} tensor y_i span the product of
the two spans if

                  N > d-1 + (s + se)(e-1).                  (1)

For e=1 this is immediate. Otherwise suppose the tensors do
not span. Choose a bilinear form L over the function field
annihilating all the listed pairs but nonzero on the product
of their spans, extending arbitrarily in the first argument.
Write l_v = x_v^t L, a row of length e.

**Remove the zero rows.** Delete vertices with l_v identically
zero, including any inputs there. Recompute labels x'_v on
the induced network with the surviving injections. Then

                         (x'_v)^t L = l_v

at every surviving vertex. Indeed the old rows obey exactly
the reduced equations and that principal system is invertible.
At most d-1 listed vertices are deleted by uniformity. There
is no need for the recomputed x' to be uniform. Keep using
the original rational L, which may involve deleted variables.

**Differentiate.** On the surviving indices differentiate
the identities (x'_{t_i})^t L y_i=0 with respect to each
surviving arc variable. Put B=(I-A')^{-1} on this network.
The part differentiating x' gives the matrix

                  K[(u,v),i] = B[t_i,v] l_u y_i.             (2)

This follows by solving the differentiated linear equations.
The part differentiating L factors through its se entries,
since the y_i are fixed. Thus rank K is at most se. The L
appearing in this argument is allowed to move with the graph.

**Use shortest paths to bound the rank from below.** Substitute
z a for each arc variable a, with one new formal variable z.
This preserves rational identities and nonzero functions.
For each vertex v divide the entire row l_v by the smallest
power of z in its nonzero entries, allowing a negative power.
Call the normalized row m_v. Its value at zero exists and is
nonzero. Call i exceptional at v when m_v(0)y_i=0. There are
at most e-1 such indices per vertex by uniformity, valid
also after extension of the base field.

Discard from the rank test the indices exceptional at any
surviving input, at most s(e-1). For each remaining index i
there is an input-to-t_i path in the surviving network since
l_{t_i} is nonzero. The path can be taken of positive length:
a listed input would be exceptional at itself. Its first arc
gives a nonzero entry in (2). Indeed B[t_i,v] has order in z
equal to the directed distance from v to t_i when reachable,
and is zero when unreachable. This follows by expanding the
resolvent into walks, with no cancellation of the lowest terms.

Normalize each arc row of (2) so l_u is replaced by m_u.
In each remaining column divide by its minimum occurring
z power and set z=0. Every column is nonzero. A surviving
entry at (u,v),i requires that i be exceptional at **v**.
If v=t_i this follows from the original annihilation. Otherwise
take a next arc v to w on a shortest path to t_i. If i were
not exceptional at v, that arc's normalized entry would have
order dist(v,t_i)-1. The entry at (u,v) has order at least
dist(v,t_i), contradicting minimality. Notice that the row
scalings are independent of the column.

Each specialized row therefore has at most e-1 nonzero entries.
A row basis covers every nonzero column, and specialization
cannot increase rank, so at most se(e-1) columns remain.
Adding the discarded indices contradicts (1). This proves the
lemma also in the presence of directed cycles.

## 3. A bounded spanning list without computing tensor ranks

Suppose the second family is also given by transfer labels in
a separate network with t inputs and disjoint variables. Individual
side ranks are computable by vertex-disjoint paths with free
pairing and paths of length zero allowed. For completeness,
the generic rank from inputs to a list of distinct vertices is
at most any vertex separator size by solving the equations after
cutting at those vertices. Conversely specializing to disjoint
paths, setting all other arcs to zero, gives the corresponding
identity minor up to permutations. Repeated vertices can be
collapsed for a rank test. Use vertex splitting and integral flow.

On an arbitrary list of paired labels compute its two ranks d,e.
Zero on either side gives an empty output. For rank one on a
side discard its zero labels, then take an ordinary basis on
the other side. Otherwise build a common uniform sublist greedily.
For each new index test on each side whether appending it keeps
every subset up to the side rank independent. It suffices on
the first side to test against each subset of the accepted
indices of size min(d-1, number accepted), and similarly for e.

On crossing (1) retain just the accepted sublist and stop.
It already spans the entire product. If the list ends first,
retain the accepted indices and group each rejection by one
side and a witnessing subset of accepted indices on that side.
The corresponding labels lie in the span of that subset.
Recurse within each group. One rank falls and neither rises.
The branching and the number of retained labels per call are
bounded in s,t, as is the depth. This produces a spanning list
of size F(s,t) in deterministic parameterized time. The bound
can be large. Only ordinary side ranks were tested.

## 4. Closing a cut with feedback

Consider a transfer from s inputs to t measured vertices.
For a cut L,R suppose at most b vertices of L receive arcs
from R. Open this feedback by giving each such head an extra
unit injection with a separate scalar input. Add one output
in R per such head collecting the sum carried back by its
incoming arcs from R, retaining their variables in R. These
outputs may be realized by private sink vertices.

In this open system, the transfer matrix from the original
and extra inputs to the measured and extra outputs is a
constant term plus

                       sum_{u in L, v in R}
                              a_vu y_v x_u^t,                 (3)

summing over crossing arcs. Here x_u is the transfer from
inputs in L including the extra ones. The response y_v is
computed by reversing the R network and using its measured
and extra outputs as inputs. Pad by zeros as needed. These
two networks use disjoint variables, and their transfers
are independent of the forward crossing variables. If two
injections coincide at a vertex, a single coordinate for
the sum suffices. Both input counts are bounded by s+b,t+b.

Keep a spanning sublist of forward arcs by Section 3. Over
the field of the nonforward variables, the coefficients of
deleted tensors can be absorbed by the retained variables
using a triangular invertible linear change of variables.
Explicitly, write each discarded tensor as a combination
of retained ones and add the corresponding multiples of
its variable to their variables. Thus the open transfer has
exactly the same polynomial identities after deletion.
More strongly, the transfer entries are related by that
variable change, with unused variables on the smaller side.

Reconnect each extra output to its corresponding input.
Solving these linear feedback equations is a rational operation
on the open transfer. Its pivot is generically invertible since
there is no feedback from extra inputs to extra outputs when
forward variables vanish. Hence the same identity preservation
holds for the closed measured transfer.

Do this for each prefix cut, orienting it so the smaller head
count is on the feedback side. Afterward at most

                         B = b + F(s+b,t+b)

distinct heads are incident as heads across each cut, in
both directions together. Later deletions cannot increase
earlier counts. At each new step take fresh independent
variables on the surviving arcs. Transitivity preserves the
identities of the original measured transfer.

## 5. Marker queries and the matching algorithm

Normalize each assigned marker coefficient to one. All other
row coefficients with signs reversed are independent arc
variables. The unused r supplies are the inputs, so the
quotient coordinates are exactly a transfer of Section 2.
The basis routine in [flowblade, Sections 3 and 6](flowblade.md)
uses only polynomial identities on a bounded number of these
coordinates per test. More explicitly, a fundamental exit
relation uses at most r+1 physical edges, a polarized column
uses two such relations, and a rank minor uses at most
binom(r,2) columns. Thus the number of measured supplies is
bounded in r. Use the [triangle basis](trihom.md) inside
each site before testing marker identities.

Apply Section 4 **separately for each identity**. In the
implementation the tests are homogeneous sums of products of
maximal minors of the marker matrix. Each factor is the assigned
minor or replaces one assigned supply by one root. Dividing
by the nonzero assigned minor in each factor gives precisely
the measured coordinates up to fixed signs and constants.
One can first drop zero factors' terms and divide out nonzero
common factors, then measure just the remaining coordinates.
Reversing normalization on the thinned graph gives a sparse
marker matrix on which the same test is valid. No arbitrary
edge-weight coefficient extraction is being inferred from
this change of variables.

There is an explicit path decomposition of that matrix's
bipartite graph. Put each supply at its own position and
extend its interval to include all tails of arcs into it.
At any position at most 2B+1 supplies occur, by the cuts
immediately before and after. Include each marker wherever
its assigned supply occurs. All incidences are covered.
The [signed product calculation](flowblade.md#6-a-different-rank-oracle-using-separate-graph-widths)
now takes parameterized time in r,b. The original ordinary
matching tests and the final witness lifts use the original
graph. This proves the theorem.

The argument also works given a subcubic tree with the
supplies as leaves and the same bound b on its edge cuts.
Use all the tree cuts, then route each head along the paths
from its leaf to its tails. An internal bag has at most 3B
supplies, a leaf at most B+1. Include markers as before.
The code implements the ordering version.

## 6. Checks and limits

Run `python cuttensor.py` alongside [flowblade.py](flowblade.py)
and its dependencies. Call `width_basis` there with `cuts=True`
for an order by strongly connected components or with
`cuts=order` for a given list of supply names. The checks
include a cyclic tensor family with a feedback input, path
decomposition validity, joint coefficient spans before and
after thinning on small systems, and a basis test. They are
finite checks and do not formalize the proof.

The one-sided bound can be large in a strongly connected
network. Across an unrestricted cut the number of feedback
inputs can grow with the graph, so the tensor argument here
does not give a bound in r alone. Nor does it remove the
parameter cost of the final spectrum algorithm.
