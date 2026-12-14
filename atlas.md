# Extracting a periodic interval and a residual modulus

In a red-blue graph with a perfect matching, fix a minimum-red
matching A. Measure gains relative to A and let W be the maximum
gain. An A-flip is a single A-alternating cycle. All such gains
are nonnegative. A matching respects a list of disjoint A-flips
if on each listed cycle it uses one full alternating side.

The [Fourier certificate](smooth.md) starts from a supplied list
of overlapping flips. Here we instead search the entire residual
graph for modular changes. We use the progression lemma of
[integer.md](integer.md) and the polynomial matching-lattice
basis algorithm of [Silina, Theorem 1.1](https://arxiv.org/pdf/2511.03863v1#page=2).

## Output theorem

Let 1 <= H <= |A| and W >= 205 H^2. A deterministic polynomial
algorithm returns either an A-flip of gain greater than H or
the following data:

* At most 101H disjoint seed cycles from the difference of A and
  a maximum matching, plus at most H-1 disjoint repair cycles.
  All selected cycles are mutually vertex-disjoint and have gains
  between one and H.
* Integers e dividing d, 1 <= e <= d <= H, and a residue set R
  modulo d invariant under translation by e. After deleting the
  selected cycles' vertices every perfect matching on the remainder
  has gain divisible by e relative to the restricted A.
* An interval [l,u] and witnesses. Within this interval a gain
  is attained **by a respecting matching** exactly when its residue
  belongs to R. Outside the interval membership in R remains
  necessary for respecting matchings.

More precisely, let S be total seed gain and V the maximum gain
on the remainder. The interval has l <= S <= 101 H^2 and
u >= V. Before repairs the residual maximum is exactly W-S.
Set loss = W-S-V. Thus the interval covers at least

    [101 H^2, W - 101 H^2 - loss]

when nonempty. If e=1 all residues occur. If e>1 every A-flip
of gain not divisible by e intersects the selected vertices.
Neither conclusion assumes a list of short cycles.

For example suppose all A-flips have gain at most H. If after
every deletion of at most 102H disjoint positive A-flips the
remaining gains have gcd one and maximum at least K, then every
gain from 101 H^2 through K is attained under the width hypothesis.
Only the actual run needs to be checked for a positive certificate.

## A seed of divisible gains

Take a maximum matching B in the objective (always a perfect
matching). If A xor B has a gain above H, return that cycle.
Otherwise it supplies at least 205H positive gains at most H.
Take that many and start with d=1. Write r=floor(H/d).

While some q in [2,r] divides all but fewer than 102r of the
current scaled gains (physical gains divided by d), discard the
exceptions and replace d by qd. The new r is at most half the
old one. The sum of pre-update r values is at most twice the
difference between initial and final r by telescoping. At the
end at least H+204r items remain, and each modulus from 2 through
r has at least 102r nonmultiples in scaled units.

Use 100r scaled items to find a progression of r steps of size
p <= r in their subset sums, by the cited progression lemma.
Among unused items take at most p-1 giving every subset residue
modulo p. Indeed the current subset residues, initially just zero,
have a translation stabilizer consisting of multiples of some
divisor of p. While not full, an unused nonmultiple of that
divisor exists by the count above, and adding it strictly enlarges
the residue set.

If the progression starts at v, every integer from v+(p-1)r to
v+pr is now a subset sum: subtract a representative of the
required residue relative to v. This gives r consecutive steps.
Each further item, being at most r, extends that interval by its
size. Use at most H-r more items. We have used at most
100r+(r-1)+(H-r) <= 101H items. Scaling back, these seed gains
are all divisible by d and give

    b, b+d, ..., b+Hd

for some multiple b of d. Ordinary subset-sum tables find the
progression and witnesses since all physical gains sum to at most
|A|. One may also use any smaller seed with the stated properties.

## Repair in the remaining graph

Delete seed vertices. Begin with R={0} modulo d and T=0.
At each step let e be the least positive shift preserving R.
It divides d. Stop if e=1. Otherwise ask if any perfect matching
in the current remainder has gain not divisible by e.

For this query discard edges in no perfect matching by testing
forced edges. On each connected component use a lattice basis
consisting of perfect matchings. If all basis weights agree with
the reference weight in that component modulo e, every matching
there agrees: its integer coefficients in the basis sum to one
by the degree equation at a vertex. Otherwise take a disagreeing
basis matching and keep the reference elsewhere. Empty graphs
need no query.

A negative answer stops the process. A positive answer gives an
A-flip of gain g not divisible by e by taking the symmetric
difference with the restricted A and selecting one component.
This is a flip also in the original graph. Return it if g>H.
Otherwise record it as a repair, delete its vertices, add g to T
and replace R by the union of R and R+g modulo d. The stabilizer
test ensures strict growth. At most d-1 repairs occur, so
T <= (d-1)H. At termination R is precisely the subset residues
of the repairs, and all remaining gains are multiples of e.

## Why the interval survives

The seed and repairs realize every allowed gain in

    [b+T, b+Hd].

Indeed subtract any repair representative of that residue, of
weight between zero and T. The remainder is a progression term.
The interval still has width at least H.

Compute a maximum on the final remainder. Compare it with the
restricted A. If a difference cycle has gain above H return it.
Each difference cycle has gain divisible by e since it can be
flipped individually. Adding its gain as an independent option
preserves R and extends the upper end by that gain, since the
shift is at most H and the intervals overlap. Thus

    l = b+T,     u = b+Hd+V.

The reverse implication follows from seed divisibility, the
definition of R and residual divisibility. Also b+Hd <= S, giving
l <= S. The restriction of B after seed deletion is optimal,
since a better completion could be combined with B's seed sides.
The additional loss W-S-V therefore measures exactly the drop
from the repairs. If positive, some one of the at most d-1 repair
deletions drops the then-current residual maximum by at least
loss/(d-1). No uniform bound on this drop is assumed.

## What remains outside the certificate

Take four disjoint bipartite assignment modules. Each has blue
identities, a red directed four-cycle and a swap between one of
its labels and a fifth label. The swap gains one. The four
gain-four cycles as seed have d=H=4 and give four steps. The
residual modulus is four, but gain five is globally attainable
by a four-cycle and a swap in different modules. The swap breaks
a selected block. This example uses the direct seed test without
the large-width sufficient condition. Even at arbitrary width one
can append more pure gain-four modules with the same obstruction.

Run [atlas.py](atlas.py) with NetworkX 3.x. The bipartite
implementation contracts reference pairs to a directed graph.
Inside each strongly connected component take fixed paths from
and to a root. Test the returns through each vertex and through
each arc. If all vanish modulo e, each arc label is the difference
of the corresponding outward path labels, so all cycles vanish.
Otherwise extract a nonzero simple cycle. The general-graph
implementation substitutes enumeration for the cited basis
oracle. The code returns 'large' or 'short' as status flags on
the early exits. It checks 480 oracle queries, interval witnesses
and a broken-block regression. The theorem is by hand. It leaves
general Exact Matching unresolved.
