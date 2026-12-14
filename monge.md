# Blind isolation on a divisibility chain

Suppose the perfect matchings at the requested red count are, apart
from fixed edges, exactly the choices on vertex-disjoint alternating
cycles subject to that count. On each cycle call the difference in red
counts between the high and low sides its gain. Allow zero gains.
Assume the distinct positive gains satisfy

    g_1 | g_2 | ... | g_h.

**Claim.** A deterministic polynomial list of polynomially bounded
integer edge weights isolates a unique minimum target matching if
there is one. The list needs only the edge count m. Neither the
cycles, their order, nor the gains are supplied. This gives decision
and search under the promise, without the sign restrictions of
[carry.md](carry.md). This is a different probe, not a proof that
quadratic denominators always work.

The argument counts *all* tied winners in a mixed-radix version of
the package-merge method of [Larmore and Hirschberg](https://web.cs.unlv.edu/larmore/Research/larHir90.pdf).
It then applies the [two-digit isolation argument](cover.md).

## The first digit leaves at most 2^(h-1) winners for h positive

Give the edges integer costs. Require that each zero-gain cycle has
unequal side costs and that within each positive gain the differences
(high cost minus low cost) are distinct. The differences may be negative.
Zero-gain choices are now fixed at the minimum. If h=0 we are done.
Otherwise subtract the baseline red count and divide target and gains
by g_1, so g_1=1. Write K for the normalized target. We consider
only feasible K. Put q_i=g_(i+1)/g_i >= 2.

For each i sort the native differences of gain g_i increasingly.
If y_i switches of that gain go high, any optimum uses the first y_i.
Define

    z_i = floor((sum_{j<i} g_j y_j)/g_i).

In particular z_1=0. The lower levels must pay the residue K mod g_i
plus z_i units of g_i. Their minimum cost as a function of z_i is a
constant plus the sum of the first z_i entries of a strictly increasing
packet list. The feasible z_i for this lower problem run from zero to
the length of the list. Initially the list is empty.

Merge this list with the native list at i. Given z_(i+1), the total
number of entries needed is

    z_i + y_i = d_i + q_i z_(i+1),   d_i = floor(K/g_i) mod q_i.

The cheapest choice takes a prefix of this length. Pay the first d_i
entries as a constant, then sum successive blocks of q_i entries to
make the next packet list, discarding any incomplete tail. This proves
the cost and feasibility induction, since any prefix splits into
prefixes of the two input lists. A merged value occurs at most twice.
Consecutive full blocks have strictly increasing sums: equality would
force all 2q_i entries equal by sortedness. At the top take a prefix
of length floor(K/g_h), with no further packaging.

Now trace **backwards**. With the prefix length fixed there are at
most two optimal splits into packet and native counts. Only a tie
straddling the boundary can change the split. Each split determines
the next lower prefix length by the displayed equation at that lower
level. This accounts for all optimizers, even if an individual packet
has multiple realizations, since the cost recurrence minimizes over
counts and never commits to a particular tie resolution. At level one
there is only the native list. Hence there are at most

    2^(h-1) <= g_h <= m

optimal matchings, using normalized gains. The argument bounds
branching conditional on higher choices. It would be wrong to assume
two states per level unconditionally. For example with ratios
2,3,3,2,3 and native lists

    [-1,2], [-1,0,2], [-4,-1], [-2,0,1], [2,4], [-4,0,1]

at K=108 both (0,0,0,0,0,1) and (2,2,2,3,1,0) minimize with cost -4.
Their z_5 values are 0 and 2.

## Blind list and signed test

Handle m=0 directly. Take the first prime p above 4m^3. On edges
numbered j from zero try every a,b modulo p with integer weights

    (1+m(p-1)) (a^j mod p) + (b^j mod p),

using 0^0=1. The first digit needs to avoid at most m + binom(m,2)
equalities. Each compares disjoint sides or differences on disjoint
cycles, hence defines a nonzero polynomial modulo p with coefficients
in {0,1,-1} and degree below m. The root bound gives a good a.
For that a at most m winners remain. Apply the same argument to
their pair differences for b. The radix preserves all strict first
comparisons. This reasoning never requires recognizing a good digit.

Evaluate the skew adjacency Pfaffian marking red count and weight
by separate variables. At an isolating trial the lowest target term
has coefficient +1 or -1. Test for any nonzero target coefficient by
exact interpolation as in cover.md. The degrees and bit costs are
polynomial. For search, at the successful bidegree expand at a vertex
and recurse on a nonzero summand, adjusting both degrees. This does
not assume the promise survives deletion. A hit is unconditional.

The proof also allows a union of s such families for a given polynomial
bound s. Avoid the first equalities simultaneously and separate at most
sm winners, taking p above 4s^2 m^3 for s>=1. No such cover is proved
for arbitrary graphs.

[monge.py](monge.py) enumerates prefix counts independently, checks
conditional branching and packet costs, and directly expands signed
terms on a graph with a zero-gain switch. These are finite checks,
not a formalization or a scalable Pfaffian implementation.
