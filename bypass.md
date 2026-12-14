# One bounded end and large losses at the other

Let A,B be specified minimum and maximum perfect matchings of an
undirected graph with integer weights, of values a,b. Assume every
A-alternating cycle gains at most P, a positive integer. Losses at B
may be arbitrarily large.

Give edges nonnegative integer charges c such that every perfect
matching M satisfies

    c(M) <= b - w(M).

Here c(M) sums charges on M. In particular c vanishes on B. For a
single B-alternating cycle C, write F for the result of flipping it
from B. Define its cost in forced edges by

    q(C) = number of positively charged edges in F
           + 2 [b - w(F) - c(F)].

Let Q bound q(C) over all such cycles. Set

    L = lcm(1,...,P),    H = sum over i=1,...,P of (L-i).

**Theorem.** Deterministic exact weight decision and recovery take
N^O(1+H+(L-1)Q) time for input length N. The upper-end search forces
at most (L-1)Q edges. Neither the largest charge nor the number of
disjoint large-loss cycles occurs in this exponent.

This combines the LCM descent in the first proof of
[fermionoid's bounded-change note](https://github.com/fermionoid/deterministic-exact-matching/blob/f4415710f37af6d8bd70701f72655bafcb6008f6/research/bounded-change.md)
with the forcing theorem of
[El Maalouly, Haslebacher, Taubner and Wulf, Theorem 9](https://arxiv.org/pdf/2506.22619).
The step here is to account for arbitrarily large losses with a
bounded number of forced edges per cycle. When actual losses are
bounded, [quadratic margins](extrema.md) give better parameter
dependence. No priority claim is made.

## Finding and checking charges

One maximum matching computation checks the inequality by maximizing
w+c and comparing with b. A greedy construction starts with c=0.
For each edge e in a chosen order, maximize w+c subject to e, by
removing its ends and accounting for e. Skip infeasible edges.
Increase c(e) by the difference between b and this optimum. Matchings
containing e still satisfy the inequality, and others are unaffected.
Computing all differences against the original weights independently
can overcount the same loss. The order can affect Q.

The local bounds P,Q are promises. As a conservative certificate
one can maximize w-a and the expression defining q over all perfect
matchings by linear optimization (the count is a sum of indicators
on selected edges). This may severely overestimate the local bounds.

## Reducing to an upper-end search

Fix a target k in [a,b]. Suppose its residue modulo L occurs.
Among matchings of that residue choose Y of maximum weight, breaking
ties by minimum distance to B. At most L-1 cycles occur in their
symmetric difference. Otherwise the prefix sums of the first L losses
repeat modulo L, and restoring those intervening cycles to B improves
the weight or the tie-break. Losses are nonnegative by optimality.

Let S consist of the positively charged edges of Y. Write j=|S| and
r=b-w(Y)-c(Y). Summing the individual cycle bounds gives

    j + 2r <= (L-1)Q = t.

After forcing S, every completion has weight at most b-c(Y), so Y
lies at most r below the new optimum. Integrality puts its weight
among the top r+1 distinct values. The cited forcing theorem on the
remaining vertices shows that at most 2r additional forced edges
suffice to recover this weight by maximization. Thus enumerating
charged partial matchings of size j <= t and searching within
floor((t-j)/2) of their optima finds this weight for the correct
guess. Even a plain enumeration of *all* partial matchings of size
at most t and maximizing completions suffices, without knowing c.

## Descending to the target

Reject outside [a,b]. If k-a+L <= H, search directly from A by
forcing at most 2(k-a) edges as in the same endpoint theorem.
Otherwise look for any returned M of weight at least k and congruent
to k modulo L. If k is attainable, the upper-end proof guarantees
one. Release all pins.

From A to M the difference cycles have gains in [0,P]. If w(M)>k,
their total is at least k-a+L > H. Some positive i occurs at least
L/i times, since otherwise their total is at most H. Restore L/i
such cycles to A and repeat until k is reached. This takes at most
the number of cycles, including for binary-encoded weights. The code
instead uses subset sums of the same gains, whose total is at most
P times the number of vertices. For P=1 the maximum alone suffices.

## A sparse family with unbounded losses

Use the [one-sided obstruction](extrema.md) on n >= 3 indices.
In a bipartite row-column representation take blue identities on
x_i,y_i, red transpositions between x_i and y_i, and a directed
circuit through the x's with one red arc. A uses identities and B
uses all transpositions. A matching chooses any subset of the
transpositions or uses the entire circuit with y identities.
The latter choice excludes all transpositions because a nontrivial
permutation cycle visiting y_i must immediately return to x_i.

Charge each x identity 2 and one circuit arc 2n-1. These charges
exactly equal the losses on all matchings. Each transposition
reverted to identities gives one difference cycle at B. The circuit
choice differs from B on one cycle because following the circuit
choice then the inverse of B twice advances one x index. Hence
P=2 and Q=1 even though the largest loss is 2n-1. Arbitrarily many
disjoint blocks keep these bounds. For a single block the only
attainable odd weight is 1. Searching just the unpinned maximum
would miss it. Here H=1, L=2, and one pin always suffices.

## Reproduction and limits

Run [bypass.py](bypass.py) beside [integer.py](integer.py) with
NetworkX 3.x. Tests compare with direct enumeration on seeded general
graphs, reject a double charge, and exercise the sparse family.
The greedy rule is polynomial but need not give small Q. Neither
P nor Q is bounded here on arbitrary input, and L can grow rapidly.
This proof with finite tests has no Lean formalization.
