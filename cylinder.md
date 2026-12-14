# A sharp edge-decision bound for the best opposite parity

A decision requires one edge or forbids one edge. After imposing
decisions we maximize red count over all remaining perfect matchings,
without a parity constraint. We ask how many decisions make this
maximum equal the original graph's best value of parity opposite
to its maximum. Infeasible restrictions do not count.

**Theorem.** For each m >= 1 there is a simple bipartite instance
with 2(2m+1)(m+1) vertices on which exactly m+1 decisions are needed.
Even with deletions allowed, t <= m decisions consistent with any
best opposite-parity matching can lower the maximum by at most 2t.
This bound is attained for every t.

Compare the rank-based forcing theorem of
[El Maalouly, Haslebacher, Taubner and Wulf](https://arxiv.org/pdf/2506.22619)
and the [one-sided search](bypass.md). Here the target is selected
by parity and the number of distinct weights above it can grow.
This only limits a single restricted optimization. It gives no
complexity lower bound for parity algorithms or Exact Matching.

## The cylinder

Write n=2m+1, w=m+1. Arrange nw labels in n cyclic columns of w
labels each. Make row and column copies of every label. Red edges
are identities. Blue edges go from each label to every label one
column clockwise or counterclockwise. A perfect matching is a
permutation. Loss from the all-red maximum is the number of blue
steps.

Any odd loss requires an odd nontrivial permutation cycle. Its signed
displacement is an odd multiple of n, so it takes at least n steps.
Equality is possible and requires one monotone lap with one label
per column and all unused labels fixed. Thus the desired loss is n.
By reflection and relabeling within columns we can take any such
optimum Y to use the clockwise steps on distinguished labels x_i,
with indices modulo n. If needed, a disjoint mandatory red edge
switches the numerical parity of the target without changing costs.

## Completing partial decisions

Fix t <= m decisions consistent with Y. Mark clockwise steps of
the lap and block spare labels (labels other than the x_i) as follows.

* A required lap step marks itself. A required identity blocks its
  spare label.
* A forbidden edge with a spare endpoint blocks every spare endpoint.
  Such an edge is blue since spare identities belong to Y.
* Any remaining forbidden edge leaves some x_i. Mark the clockwise
  step leaving x_i instead. This excludes that edge.

At most t steps are marked. Each column has m spare labels. Whenever
a step is marked, at most t-1 decisions can block spares, each blocking
at most one per column. Hence every column has a free spare if needed.

Split the marked steps into maximal consecutive runs. A run of length
s uses s+1 distinguished labels. Close it back along the same columns
in reverse order, using one free spare in each interior column.
For s=1 use the direct reverse edge. Distinct runs use disjoint
column intervals because there is an unmarked step between them.
Fix all remaining labels. The resulting permutation respects every
decision and loses twice the number of marked steps, at most 2t < n.
This also works with no marks.

Conversely require t consecutive lap steps, 1 <= t <= m+1.
Their permutation cycle needs at least min(t,n-t) further steps to
return, by distance on the column ring. For t <= m the reverse
construction is tight. For t=m+1 the lower bound is n in total,
attained by Y. This proves both claims.

## Why this does not settle the local P=2 question

In fact every minimum-red perfect matching A has an unbounded local
gain parameter on this family. Let P be the largest increase in red
count on a single A-alternating cycle. Then

    w <= 4P + 2.

There is an all-blue lap in every layer, so A is all blue. Regard
it as a permutation. Each permutation cycle of length h can be
replaced by identities in one flip, hence h <= P. If P >= n we
are done. Otherwise every cycle has zero winding.

We describe flips by a directed walk on rows. Moving from row u
to row v means using edge (u,A(v)) and then following the matching
back to v. A simple directed cycle of at least two rows is one flip.
In particular a step to the predecessor under A uses a red identity.

For each permutation cycle of length h > 2, the projected walk
changes direction, giving two distinct labels in the same column
with one intervening step vertex. Choose the longer of the two
paths between these labels along inverse A, of length at least h/2.
Group these paths by the common column of their endpoints. In each
group concatenate all paths cyclically using one blue step from each
end to the next start v, which is possible because A(v) is in an
adjacent column. This works also for a single path. Distinct paths
come from distinct permutation cycles, so the result is a simple
flip. Its gain is the sum of the path lengths, at most P. Hence
these longer permutation cycles use at most 2nP labels in total.

For each adjacent column pair containing r transpositions of A,
take the largest even number at most r. If positive, traverse one
inverse step in each selected transposition, alternating the starting
column. Link the paths cyclically as before since each end and next
start lie in the same column. The gain is at least r-1, so these
transpositions use at most 2n(P+1) labels over all column pairs.
Adding gives the bound. Thus this example cannot refute a constant
decision bound with P=2 at a specified minimum.

## Checks

Run [cylinder.py](cylinder.py) with Python 3. It checks all sets of
at most m decisions consistent with the canonical Y for m=1,2 and
uses an independent assignment DP for the consecutive-step optima.
It also checks 2,000 seeded decision sets at larger widths.
The general arguments above are human proofs without Lean formalization.
No priority claim is made.
