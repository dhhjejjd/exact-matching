# Exact matching with hidden gain classes

The partition in [factor.md](factor.md) need not be supplied.
The key is to test a proposed separation only on the pairs of
matchings used in a computation. A failed addition rules out a
candidate. Successful additions need no global certification.

## Promise and result

Let w count red edges on a graph of order 2r. Use a minimum A and
maximum B, with a = w(A). As in factor.md, assume a partition of
positive gain magnitudes 1 through r such that on every triangular
two-face of the perfect matching polytope with three distinct
heights, the three absolute differences belong to one class.
For each class i there is a common divisor s_i >= 1 of its gains.
At A and B each single alternating cycle flip in class i has
absolute gain at most D s_i.

**Theorem.** Given the bound D >= 1, the entire spectrum and one
matching per attained count can be computed in deterministic time
N^O(D²). Neither classes nor divisors are inputs. The bound need
only hold locally at the extrema used. Find extrema by ordinary
weighted matching if the promise holds for arbitrary extrema.
If it holds for particular supplied extrema, use those. An empty
graph of matchings is detected first.

Write b(M)=w(M)-a. Use the unscaled coordinates p_i=s_i X_i of
factor.md, so b is their sum. They are nonnegative and on each
difference cube are additive over its flips. In particular any
w-minimum on a face minimizes every p_i there. The algorithm does
not know these coordinates.

## Produce a pool

The profile of M lists the positive cycle gains from A to M, with
multiplicities. Their sum is b(M). For a mask S of magnitudes let
p_S(M) sum just the profile entries in S. Try all scales s from
1 to r and all nonempty subsets S of

    {s, 2s, ..., Ds} intersect [1,r].

For every nonconstant true class i this includes a mask consisting
of its magnitudes at A and B. Call that mask genuine. It satisfies
p_S(M)=p_i(M) for **every** M, since all flips in the profile can
be taken individually at A. It need not label arbitrary flips away
from the extrema correctly.

Produce a pool P containing A and at least one witness of each
attained value of each individual p_i. Here are explicit instructions
using the endpoint and interior searches in factor.md.

* Include all original w-minima and maxima obtained by trying up to
  640D² pins, one optimizer per feasible prescription per objective.
* For each (s,S), take the gains on the A versus B cycles belonging
  to S and divide them by s. Apply Section 3 of [integer.md](integer.md)
  to these positive integers at bound D. For the resulting modulus d,
  guess at most floor(2(d-1)D/d) broken retained cycles. Fix the A
  sides of the other retained cycles, try up to 2(d-1)D additional
  pins and minimize w on each feasible restriction.
* From each such minimum independently switch subsets of the fixed
  cycles, keeping a matching for each possible added sum by ordinary
  subset-sum DP. Additional pins were only for finding the minimum,
  and need not be preserved when switching.

For the genuine mask with its correct scale, these are exactly
the choices required to cover the normalized coordinate in the
endpoint and interior proofs of factor.md. In particular a fixed
cycle always contributes its original change even away from A:
the two exchanged edge sets are unchanged. No coordinate evaluation
on arbitrary flips is needed. Incorrect guesses add actual matchings.
Keep witnesses across different prescriptions even if weights agree.
The pool costs N^O(D²), including the at most r 2^D scale-mask pairs.

## Recombine without identifying the partition

Start with all distinct candidate masks. Upon a rejection remove
the indicated mask globally and restart from the original pool.

At a node take the union U of magnitudes in the current pool's
profiles. If no surviving S separates U into two nonempty parts,
return one pool witness per distinct b value. Otherwise choose
any separating S. For each M in the pool project onto S by taking
from A just those A versus M cycles with gain in S. Also project
onto the complement. Recurse on the two respective projected pools.
Each child is restricted to its side of S, in addition to inherited
restrictions. A projection simply takes a sublist of the profile.

For each pair X,Y of returned witnesses, one from each side,
take a maximum H on their difference cube by flipping every
positive-gain cycle from X toward Y.

1. If b(H) differs from b(X)+b(Y), reject the splitting mask S.
2. If the profile of H violates an inherited restriction, reject
   the ancestor mask imposing it.
3. Otherwise keep H, retaining only one witness per resulting b
   value at this node. The current split is no longer a restriction
   on this output.

**Why rejection is safe.** Suppose S is genuine. At X the sum of
coordinates other than p_S is zero. At Y the coordinate p_S is
zero. A minimum L on the pair cube minimizes all coordinates there,
so b(L)=0. On opposite corners the linear w sums agree, giving

    b(H)+b(L) = b(X)+b(Y).

Thus a failed sum excludes S. For a genuine ancestor, both X and Y
have the same forbidden coordinate sum zero (either its coordinate
or the sum of all others). This sum is nonnegative and additive
on the cube. It has equal opposite-corner sums, hence is zero
everywhere on the cube. An ancestor violation therefore excludes
that ancestor. No genuine mask is ever removed.

**Why the final run covers the spectrum.** For any node pool Q
the returned b values include

    sum_i p_i(M_i),     with an arbitrary M_i in Q for each i.

At a leaf all active magnitudes belong to one true class, since
otherwise a surviving genuine mask separates them. Empty profiles
give only zero. At an internal node project each chosen M_i both
ways. Its p_i is the sum of its two projections' p_i values, by
the sublist description. Induction supplies the two partial totals,
possibly with different witnesses. The tested addition supplies
their sum. This argument never assumes that a surviving trial mask
is globally correct. At the root the pool property covers all
coordinates of any requested matching. Every output is itself
a matching.

The active sets of siblings are disjoint and strictly smaller than
their parent's. There are at most r nonempty leaves, or one leaf in
the all-zero case. Each node merges at most (r+1)² pairs. Restarts
are bounded by the number of masks. The algorithm does not recognize
the promise. Without it a returned witness is still valid but some
attained values might be missing.

## Checks and limits

[blind.py](blind.py) implements recombination using [faces.py](faces.py).
For small graphs the test harness obtains a sparse pool by enumeration,
joining gains on all pairwise adjacent triples of distinct heights,
a safe coarsening of the triangular-face rule. Only the pool and trial
masks are passed to recombination. It checks actual output matchings,
compares against exhaustive support and checks that genuine masks
survive. The hidden product tests deliberately omit attainable totals
from the initial pool. The checks do not implement the large pin
enumeration, and are not a formalization.

A single class always suffices with D=r. The preceding argument
eliminates knowledge of a favorable partition, not the dependence
on D. It does not establish polynomial time for unrestricted graphs.
